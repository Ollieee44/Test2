"""Run every (source, ligase) search concurrently, score, merge, and collect a
coverage log so it is obvious which searches succeeded."""

from __future__ import annotations

import logging
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.parse import quote, quote_plus

from .http import Http
from .ligases import Ligase
from .models import PATENT, Record, merge, score
from .sources import ALL, Config, europepmc, google_patents, pubmed

log = logging.getLogger("e3miner")


def _one(http, mod, lig, cfg):
    t0 = time.time()
    recs, err = [], ""
    try:
        for r in mod.search(http, lig, cfg):
            if not r.url:
                continue
            r.found_by = [mod.NAME]
            r.score = score(r, lig)
            recs.append(r)
    except Exception as e:  # keep partial results, report the failure
        err = f"{type(e).__name__}: {e}"[:300]
        log.warning("%s / %s failed: %s", mod.NAME, lig.key, err)
    return mod.NAME, lig.key, recs, err, round(time.time() - t0, 1)


def browse_links(lig: Ligase, cfg: Config) -> dict[str, str]:
    """Hand-off links that reproduce the searches in a browser."""
    return {
        "Europe PMC": "https://europepmc.org/search?query=" + quote(europepmc.build_query(lig, cfg)),
        "PubMed": "https://pubmed.ncbi.nlm.nih.gov/?term=" + quote_plus(pubmed.build_query(lig, cfg)),
        "Google Patents": google_patents.web_link(lig, cfg),
        "Google Scholar": "https://scholar.google.com/scholar?q=" + quote_plus(
            "(" + " OR ".join(f'"{t}"' for t in lig.terms) + ") (ligand OR binder OR PROTAC OR degrader)"),
        "RCSB PDB": f"https://www.rcsb.org/search?request=" + quote(
            '{"query":{"type":"terminal","service":"full_text","parameters":{"value":"'
            + lig.gene + ' ligand"}},"return_type":"entry"}'),
        "ChEMBL": f"https://www.ebi.ac.uk/chembl/g/#search_results/targets/query={quote(lig.gene)}",
    }


def _compounds(http, lig, cfg, source_names, progress, i, n):
    from . import compounds
    srcs = [s for s in ("chembl", "bindingdb", "pdb") if s in source_names]
    cs, errs = compounds.collect(http, lig, srcs, cfg.max_results * 8)
    if progress:
        progress(i, n, "compounds", lig.key, len(cs), "; ".join(errs))
    return cs, errs


def scan_patents(http, records, searched_e3, limit, progress=None, base_i=0, n_jobs=0):
    """Full-text warhead scan of the top-`limit` patent records (by score).

    A patent found by a ligase-name search can still carry an E3 recruiter
    warhead that is only visible in its description/examples (e.g. a STAT6
    degrader built on a VHL ligand). Keyword search over title/abstract/claims
    cannot see that; fetching the full text and running `warhead_scan` can. For
    each patent that names a recruiter warhead we record `extra['warhead_e3']`,
    note it in `role_reason`, and — when the warhead recruits one of the E3s
    being searched — mark the record a 'handle' (this E3's warhead used to
    degrade another protein) so it is surfaced as a recruiter, flagged for
    review, rather than left 'unclear'. Returns the number of patents tagged."""
    from . import patent_text, warhead_scan
    pats = sorted((r for r in records if r.kind == PATENT and r.patent_number),
                  key=lambda r: -r.score)[:max(0, limit)]
    # Always full-text scan SureChEMBL substructure-discovery hits, whatever their
    # keyword score: they were found precisely because they carry a warhead, so
    # the scan is what confirms it in the description/examples.
    chosen = {id(r) for r in pats}
    for r in records:
        if r.kind == PATENT and r.patent_number and r.extra.get("warhead_substructure_e3") \
                and id(r) not in chosen:
            pats.append(r)
            chosen.add(id(r))
    tagged = 0
    for j, r in enumerate(pats):
        try:
            text = patent_text.fetch_text(http, r.patent_number)
            e3s = warhead_scan.scan_patent(text).get("e3") or [] if text else []
        except Exception as e:
            log.debug("patent scan %s failed: %s", r.patent_number, e)
            e3s = []
        if e3s:
            tagged += 1
            r.extra["warhead_e3"] = e3s
            note = "carries " + "/".join(e3s) + " recruiter warhead (full-text scan)"
            if any(e in searched_e3 for e in e3s) and r.role in ("", "unclear", "list"):
                r.role = "handle"
                r.role_reason = note
            elif note not in (r.role_reason or ""):
                r.role_reason = (r.role_reason + "; " if r.role_reason else "") + note
        if progress:
            progress(base_i + j + 1, n_jobs, "patent-scan", r.patent_number,
                     len(e3s), "")
    return tagged


def run(ligases: list[Ligase], source_names: list[str], cfg: Config,
        cache_dir=None, workers: int = 8, progress=None, with_compounds=True):
    http = Http(cache_dir=cache_dir)
    mods = [ALL[s] for s in source_names]
    want_cmpd = with_compounds and any(s in source_names for s in ("chembl", "bindingdb", "pdb"))
    jobs, records, coverage, compounds, cmpd_errs = [], [], [], [], []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        n_jobs = len(ligases) * len(mods) + (len(ligases) if want_cmpd else 0)
        for lig in ligases:
            for m in mods:
                jobs.append(ex.submit(_one, http, m, lig, cfg))
        cjobs = [ex.submit(_compounds, http, lig, cfg, source_names, None, 0, 0)
                 for lig in ligases] if want_cmpd else []
        for i, f in enumerate(as_completed(jobs), 1):
            src, lk, recs, err, secs = f.result()
            records.extend(recs)
            coverage.append({"source": src, "ligase": lk, "hits": len(recs),
                             "error": err, "seconds": secs})
            if progress:
                progress(i, n_jobs, src, lk, len(recs), err)
        for j, f in enumerate(as_completed(cjobs), len(jobs) + 1):
            cs, errs = f.result()
            compounds.extend(cs)
            cmpd_errs += errs
            if progress:
                progress(j, n_jobs, "compounds", cs[0].ligase if cs else "?", len(cs),
                         "; ".join(errs))
    # Warhead-bearing degraders measured against ANOTHER target (ChEMBL
    # substructure search per E3 warhead): captures e.g. a VHL PROTAC tested
    # against STAT6, which the target-keyed pull never sees. Each has real
    # activity data; capped at 25 strongest per E3.
    if want_cmpd and "chembl" in source_names:
        from . import compounds as _cm
        have = {(c.ligase, c.inchikey) for c in compounds if c.inchikey}
        for lig in ligases:
            try:
                wc = _cm.from_chembl_warhead(http, lig, max_keep=25)
            except Exception as e:
                cmpd_errs.append(f"warhead-compounds/{lig.key}: {type(e).__name__}: {e}"[:200])
                continue
            for c in wc:
                if (c.ligase, c.inchikey) not in have:
                    have.add((c.ligase, c.inchikey))
                    compounds.append(c)
    # Curated recruiter-warhead reference anchors (VH032, pomalidomide, ...),
    # added for every searched E3. They are kept as distinct, clearly-tagged
    # reference rows (source="reference", class "recruiter warhead") even when the
    # same molecule is also measured, so the canonical warhead set is always one
    # click away via the Class / Recruiter filters. They need no network, so they
    # are present even for a run with no bioactivity source selected.
    if with_compounds:
        from . import warheads
        compounds += warheads.reference_compounds([l.key for l in ligases])
    # SureChEMBL warhead-substructure discovery: surface patents that disclose a
    # searched E3's recruiter warhead as a substructure but never name the ligase
    # in a searchable field (title/abstract/claims), which keyword search cannot
    # see. Added to the candidate set before merge so they flow through role
    # annotation, the full-text scan and SureChEMBL enrichment like any patent.
    if cfg.discover_warheads:
        from . import surechembl_discovery, warhead_seed
        # For novel E3s with no curated warhead (and to augment the curated ones),
        # derive provisional cores from this run's own confirmed direct binders so
        # the rulebook extends itself. Gated by cfg.seed_warheads.
        provisional = {}
        if getattr(cfg, "seed_warheads", True):
            for lig in ligases:
                try:
                    cores = warhead_seed.derive_cores(compounds, lig.key)
                except Exception as e:                  # noqa: BLE001
                    log.debug("warhead seeding failed for %s: %s", lig.key, e)
                    cores = []
                if cores:
                    provisional[lig.key.upper()] = cores
                    log.info("seeded %d provisional %s warhead core(s): %s",
                             len(cores), lig.key,
                             ", ".join(c["provenance"] for c in cores))
        try:
            disc = surechembl_discovery.discover(http, ligases, cfg,
                                                 provisional=provisional, progress=progress)
            records.extend(disc)
            log.info("SureChEMBL warhead-substructure discovery added %d patent(s)", len(disc))
            # Bridge: resolve each discovered patent's warhead-bearing extracted
            # structures to SMILES and add them to the compound tab, so a patent
            # keyword search missed contributes compounds, not just a document.
            if with_compounds and getattr(cfg, "bridge_compounds", True) and disc:
                try:
                    bridged = surechembl_discovery.compounds_from_discovery(http, disc)
                    have = {(c.ligase, c.inchikey) for c in compounds if c.inchikey}
                    added = 0
                    for c in bridged:
                        key = (c.ligase, c.inchikey)
                        if c.inchikey and key in have:
                            continue   # already present from ChEMBL / BindingDB / PDB
                        have.add(key)
                        compounds.append(c)
                        added += 1
                    log.info("compound-tab bridge added %d extracted structure(s)", added)
                except Exception as e:                  # noqa: BLE001
                    cmpd_errs.append(f"surechembl-bridge: {type(e).__name__}: {e}"[:200])
        except Exception as e:                          # noqa: BLE001
            log.warning("warhead-substructure discovery failed: %s", e)
    merged = merge(records)
    from . import role, surechembl
    role.annotate(merged, {l.key: l for l in ligases})
    if cfg.scan_patents:
        searched_e3 = {l.key.upper() for l in ligases}
        n = scan_patents(http, merged, searched_e3, cfg.scan_patents, progress=progress)
        log.info("patent full-text warhead scan tagged %d patent(s)", n)
    surechembl.enrich(merged)
    links = {l.key: browse_links(l, cfg) for l in ligases}
    return {"records": merged, "coverage": coverage, "links": links,
            "raw": len(records), "compounds": compounds, "compound_errors": cmpd_errs}


__all__ = ["run", "Record", "Config"]
