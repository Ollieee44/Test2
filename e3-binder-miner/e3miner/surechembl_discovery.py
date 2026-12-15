"""SureChEMBL warhead-substructure discovery.

Keyword patent search sees only a patent's title, abstract, claims and CPC codes.
A patent that builds its degraders on a VHL or CRBN recruiter warhead but never
names the ligase in any of those fields -- e.g. WO2026215237A1, whose only
VHL / CRBN mentions sit in the description's ligand-definition boilerplate -- is
therefore invisible to a normal ligase-keyed search, however important the
warhead is.

SureChEMBL (EBI) extracts the chemical structures from patent full text *and*
images, so those warhead-bearing compounds ARE in its index even when the ligase
name is not searchable. This module turns that into a discovery source:

  1. substructure-search SureChEMBL for each searched E3's curated recruiter core
     (``warheads.WARHEAD_SUBSTRUCTURE``);
  2. map the matching compounds back to the patents that disclose them;
  3. emit the most recent of those patents as candidate ``PATENT`` records,
     already flagged as carrying that E3's warhead (structure-level evidence).

The runner's full-text warhead scan (``runner.scan_patents``) then fetches each
candidate, confirms the recruiter in the description/examples, and upgrades the
flag -- so a patent written "this way" is surfaced for manual verification rather
than silently missed.

API (surechembl.org REST, OpenAPI 3.1), as probed live:
  POST /api/search/structure
       body {struct, struct_search_type:"substructure", items_per_page, page}
       -> {chemical_ids:[int], total}
       ``total`` is capped at 10000; the returned ids span old and recent
       compounds, and SureChEMBL ids increase with indexing date, so the highest
       ids are the most-recently-disclosed compounds (i.e. the newest patents).
  GET  /api/search/documents_for_structures?chemicalIds=<id>&itemsPerPage=<n>
       -> {numFound, docs:[{ucid, pd:int YYYYMMDD, ttl_en:[str], pa:[assignee]}]}
       Only a SINGLE chemicalId per request is honoured reliably (passing several
       returns an empty result set), so compounds are resolved one at a time.
"""

from __future__ import annotations

import logging

from .models import PATENT, Record
from .warheads import WARHEAD_SUBSTRUCTURE

log = logging.getLogger("e3miner.surechembl_discovery")

API = "https://www.surechembl.org/api"

# How hard to dig, per unit of cfg.discover_warheads (the number of patents the
# user wants surfaced per E3). Kept modest: this is an opt-in, network-heavy path.
# Note: many of the very highest (newest) chemical ids are not yet linked to a
# published document, so we must resolve PAST the empty ones, skipping them, until
# enough patents accumulate -- not just take a fixed slice of the top ids.
_ID_PAGES = 3            # structure-search pages to union per core (items_per_page each)
_IDS_PER_PAGE = 1000     # compounds per structure-search page
_DOCS_PER_COMPOUND = 60  # patents to pull back per compound
_LOOKUP_BUDGET = 60      # max compound->documents lookups per warhead core
# A *provisional* (auto-derived) core matching this many or more compounds across
# all of SureChEMBL is too generic to carry signal -- e.g. a bare phenyl-thiazole
# derived from a heterogeneous binder cluster -- so it is dropped before it floods
# discovery with coincidental matches. Curated cores are trusted and NOT gated.
_PROVISIONAL_MAX_TOTAL = 3000
# How many matched chemical ids to remember per discovered patent (newest first),
# so the compound-tab bridge can resolve the patent's warhead-bearing structures.
_CIDS_PER_PATENT = 8
# Compound-tab bridge (compounds_from_discovery): cap the total extracted
# structures resolved to SMILES, and how many chemical ids to resolve per GET.
_BRIDGE_MAX_TOTAL = 150
_CHEM_BATCH = 50


def _cores_for(e3_upper: str) -> list[str]:
    for key, smis in WARHEAD_SUBSTRUCTURE.items():
        if key.upper() == e3_upper:
            return list(smis)
    return []


def _structure_search(http, smiles: str, pages: int):
    """Substructure-search SureChEMBL; return (chemical ids newest-first, total
    match count). ``total`` is how many compounds in all of SureChEMBL contain the
    query -- the specificity signal used to gate over-generic provisional cores."""
    ids: set[int] = set()
    total = 0
    for page in range(1, pages + 1):
        data = http.json(API + "/search/structure", method="POST", json_body={
            "struct": smiles, "struct_search_type": "substructure",
            "items_per_page": _IDS_PER_PAGE, "page": page})
        total = data.get("total") or total
        batch = data.get("chemical_ids") or []
        if not batch:
            break
        ids.update(int(i) for i in batch)
        if len(batch) < _IDS_PER_PAGE:
            break
    return sorted(ids, reverse=True), total     # most recently indexed compounds first


def _patents_for(http, chemical_id: int) -> list[dict]:
    data = http.json(API + "/search/documents_for_structures", params=[
        ("chemicalIds", str(chemical_id)), ("itemsPerPage", str(_DOCS_PER_COMPOUND))])
    return data.get("docs") or []


def _pn_from_ucid(ucid: str) -> str:
    """SureChEMBL UCID -> publication number, e.g. 'WO-2026215237-A1' ->
    'WO2026215237A1'."""
    return (ucid or "").replace("-", "")


def _entries_for(lig_key_upper: str, provisional):
    """Ordered (smiles, tier, provenance) search entries for an E3: curated cores
    first (trusted), then auto-derived provisional cores."""
    entries = [(smi, "curated", "") for smi in _cores_for(lig_key_upper)]
    for core in (provisional or {}).get(lig_key_upper, []):
        smi = core.get("smiles") if isinstance(core, dict) else core
        if smi:
            prov = core.get("provenance", "auto-derived") if isinstance(core, dict) else "auto-derived"
            entries.append((smi, "provisional", prov))
    return entries


def discover(http, ligases, cfg, provisional=None, progress=None, base_i=0,
             n_jobs=0) -> list[Record]:
    """Candidate PATENT records for patents that disclose a searched E3's
    recruiter warhead as a substructure, newest first.

    Driven by ``cfg.discover_warheads`` (0 = off): the number of patents to
    surface per E3. ``provisional`` is an optional ``{E3_UPPER: [core dicts]}``
    mapping of auto-derived cores (see ``warhead_seed.derive_cores``) searched in
    addition to the curated set -- the route for novel E3s that have no curated
    warhead yet. Each record is tagged ``extra['warhead_substructure_e3']``,
    ``extra['warhead_e3']`` and ``extra['warhead_core_tier']`` so the report flags
    it and the full-text scan picks it up regardless of keyword score."""
    limit = int(getattr(cfg, "discover_warheads", 0) or 0)
    if limit <= 0:
        return []

    out: list[Record] = []
    seen: set[str] = set()
    i = base_i
    # size the dig to how many patents the caller wants, with a floor
    lookup_budget = max(_LOOKUP_BUDGET, limit * 4)
    pool_target = max(limit * 6, 30)

    for lig in ligases:
        e3u = lig.key.upper()
        entries = _entries_for(e3u, provisional)
        if not entries:
            continue

        # Resolve each core's candidate ids (newest first). Gate provisional cores
        # by specificity: one matching a huge slice of chemical space carries no
        # signal and would flood the pool, so drop it. Curated cores are trusted.
        cursors = []        # [(tier, prov, ids, pointer, used)]
        for smi, tier, prov in entries:
            try:
                ids, total = _structure_search(http, smi, _ID_PAGES)
            except Exception as e:                      # noqa: BLE001
                log.debug("structure search %r failed: %s", smi, e)
                continue
            if tier == "provisional" and (total == 0 or total >= _PROVISIONAL_MAX_TOTAL):
                log.info("skipping over-generic provisional core (%d matches): %s", total, smi)
                continue
            if ids:
                cursors.append([tier, prov, ids, 0, 0])

        docs: dict[str, dict] = {}
        doc_tier: dict[str, str] = {}
        doc_prov: dict[str, str] = {}
        doc_cids: dict[str, list[int]] = {}    # ucid -> matched chemical ids, newest first
        # Round-robin across cores so a distinctive core gets a fair share of the
        # pool instead of the broadest core filling it first.
        progress_made = True
        while len(docs) < pool_target and progress_made:
            progress_made = False
            for cur in cursors:
                tier, prov, ids, ptr, used = cur
                if used >= lookup_budget or ptr >= len(ids):
                    continue
                if len(docs) >= pool_target:
                    break
                cid = ids[ptr]
                cur[3] = ptr + 1
                cur[4] = used + 1
                progress_made = True
                try:
                    found = _patents_for(http, cid)
                except Exception as e:                  # noqa: BLE001
                    log.debug("documents_for_structures %s failed: %s", cid, e)
                    found = []
                for d in found:
                    u = d.get("ucid") or ""
                    if not u:
                        continue
                    if u not in docs:
                        docs[u] = d
                        doc_tier[u] = tier
                        doc_prov[u] = prov
                    # remember which extracted structures matched this patent (ids
                    # arrive newest-first, so the full example compounds come before
                    # the bare warhead fragment) for the compound-tab bridge
                    bucket = doc_cids.setdefault(u, [])
                    if len(bucket) < _CIDS_PER_PATENT and cid not in bucket:
                        bucket.append(cid)
                i += 1
                if progress:
                    progress(i, n_jobs, "warhead-discovery", lig.key, len(docs), "")

        ranked = sorted(docs.values(), key=lambda d: -(d.get("pd") or 0))
        kept = 0
        for d in ranked:
            if kept >= limit:
                break
            pd = d.get("pd") or 0
            year = pd // 10000 if pd else 0
            if cfg.since and year and year < cfg.since:
                continue
            u = d.get("ucid") or ""
            pn = _pn_from_ucid(u)
            if not pn or pn in seen:
                continue
            seen.add(pn)
            title = (d.get("ttl_en") or [""])[0] or pn
            assignee = (d.get("pa") or [""])[0]
            tier = doc_tier.get(u, "curated")
            prov = doc_prov.get(u, "")
            if tier == "provisional":
                how = (f"a provisional, auto-derived {e3u} warhead core "
                       f"({prov})" if prov else f"a provisional {e3u} warhead core")
            else:
                how = f"the {e3u} recruiter-warhead"
            extra = {"discovery": "surechembl_warhead_substructure",
                     "warhead_substructure_e3": e3u,
                     "warhead_e3": [e3u],
                     "warhead_core_tier": tier}
            if prov:
                extra["warhead_core_provenance"] = prov
            cids = doc_cids.get(u, [])
            if cids:
                extra["surechembl_chemical_ids"] = cids[:_CIDS_PER_PATENT]
            out.append(Record(
                title=title, source="surechembl_structure", kind=PATENT,
                ligase=lig.key,
                url=f"https://www.surechembl.org/patent/{u}",
                date=str(year) if year else "",
                patent_number=pn, venue=assignee,
                snippet=(f"SureChEMBL extracted a compound matching {how} "
                         "substructure from this patent; the ligase is not "
                         "necessarily named in its title/abstract/claims. "
                         "Flagged for manual verification."),
                extra=extra,
                role="handle",
                role_reason=(f"carries {e3u} recruiter warhead "
                             + ("(SureChEMBL provisional auto-core — review)"
                                if tier == "provisional"
                                else "(SureChEMBL substructure match — review)")),
            ))
            kept += 1
    return out


def _resolve_chemicals(http, cids) -> dict[str, dict]:
    """Resolve SureChEMBL chemical ids to their extracted-structure records
    (SMILES + precomputed properties). Unlike documents_for_structures, the
    chemical endpoint honours several comma-separated ids per request."""
    out: dict[str, dict] = {}
    uniq = list(dict.fromkeys(str(int(c)) for c in cids))
    for b in range(0, len(uniq), _CHEM_BATCH):
        chunk = uniq[b:b + _CHEM_BATCH]
        try:
            data = http.json(API + "/chemical/id",
                             params=[("ids", ",".join(chunk))])
        except Exception as e:                          # noqa: BLE001
            log.debug("chemical/id resolve failed: %s", e)
            continue
        for row in (data or []):
            cid = str(row.get("chemical_id") or row.get("id") or "")
            if cid and row.get("smiles"):
                out[cid] = row
    return out


def compounds_from_discovery(http, records, max_total: int = _BRIDGE_MAX_TOTAL):
    """Bridge discovery into the compound tab.

    ``discover`` emits patent *records* (Tab 1) and, for each, remembers the
    SureChEMBL-extracted structures that matched a warhead core within it
    (``extra['surechembl_chemical_ids']``). Here those ids are resolved to SMILES
    and emitted as ``Compound`` objects so the actual warhead-bearing structures
    from a patent that keyword search missed -- e.g. the STAT6 degrader examples
    -- populate the compound view, not just the document view.

    These compounds have NO measured affinity: they are machine-extracted patent
    structures, not bioactivity records, so each is flagged ``no measured data`` /
    ``SureChEMBL-extracted`` and carries the recruiter warhead plus a link back to
    the patent it came from. Properties are computed from the SMILES (RDKit), with
    SureChEMBL's own values as fallback."""
    from .compounds import _finish, dedup          # local import: avoid a cycle

    want: list[tuple[str, object]] = []
    seen_cid: set[str] = set()
    for r in records:
        if getattr(r, "source", "") != "surechembl_structure":
            continue
        for cid in (getattr(r, "extra", None) or {}).get("surechembl_chemical_ids") or []:
            key = str(cid)
            if key in seen_cid:
                continue
            seen_cid.add(key)
            want.append((key, r))
            if len(want) >= max_total:
                break
        if len(want) >= max_total:
            break
    if not want:
        return []

    resolved = _resolve_chemicals(http, [c for c, _ in want])
    out = []
    for cid, r in want:
        row = resolved.get(cid)
        if not row or not row.get("smiles"):
            continue
        ex = getattr(r, "extra", None) or {}
        e3 = ex.get("warhead_substructure_e3") or r.ligase.upper()
        tier = ex.get("warhead_core_tier", "curated")
        fb = {"mw": row.get("mol_weight"), "logp": row.get("log_p"),
              "hbd": row.get("hbd"), "hba": row.get("hba"), "tpsa": row.get("psa"),
              "rotb": row.get("rtb"), "aromatic_rings": row.get("aromatic_rings"),
              "heavy_atoms": row.get("heavy_atoms"), "qed": row.get("qed_weighted"),
              "ro5_violations": row.get("num_ro5_violations"),
              "inchikey": row.get("inchi_key")}
        c = _finish(
            r.ligase, row["smiles"], "surechembl",
            f"https://www.surechembl.org/chemical/{cid}",
            r.url, (row.get("name") or "")[:120], "", "",
            None, None, "", fb,
            assay_code="", assay_desc=(f"SureChEMBL-extracted structure from patent "
                                       f"{r.patent_number or ''} (no measured activity)").strip())
        if not c.recruiter:
            c.recruiter = e3
        core = (f"carries provisional {e3} warhead core (review)"
                if tier == "provisional" else f"carries {e3} warhead")
        c.flags = list(c.flags) + ["no measured data", "SureChEMBL-extracted", core]
        out.append(c)
    return dedup(out)
