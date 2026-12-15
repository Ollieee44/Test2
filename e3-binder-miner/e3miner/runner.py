"""Run every (source, ligase) search concurrently, score, merge, and collect a
coverage log so it is obvious which searches succeeded."""

from __future__ import annotations

import logging
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.parse import quote, quote_plus

from .http import Http
from .ligases import Ligase
from .models import Record, merge, score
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
    srcs = [s for s in ("chembl", "bindingdb") if s in source_names]
    cs, errs = compounds.collect(http, lig, srcs, cfg.max_results * 8)
    if progress:
        progress(i, n, "compounds", lig.key, len(cs), "; ".join(errs))
    return cs, errs


def run(ligases: list[Ligase], source_names: list[str], cfg: Config,
        cache_dir=None, workers: int = 8, progress=None, with_compounds=True):
    http = Http(cache_dir=cache_dir)
    mods = [ALL[s] for s in source_names]
    want_cmpd = with_compounds and any(s in source_names for s in ("chembl", "bindingdb"))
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
    merged = merge(records)
    from . import role, surechembl
    role.annotate(merged, {l.key: l for l in ligases})
    surechembl.enrich(merged)
    links = {l.key: browse_links(l, cfg) for l in ligases}
    return {"records": merged, "coverage": coverage, "links": links,
            "raw": len(records), "compounds": compounds, "compound_errors": cmpd_errs}


__all__ = ["run", "Record", "Config"]
