"""Layer-1b (optional): pull SureChEMBL's own extracted chemical structures.

SureChEMBL runs name-to-structure resolution (LeadMine) over every patent and
exposes the per-patent result at ``/api/patent/leadmine/{ucid}``. Each recognised
chemical NAME mention comes back already resolved to a SMILES and a SureChEMBL id.
For a degrader patent this hands us the named EXAMPLE compounds as ready-made
SMILES -- no OPSIN, no name reconstruction -- which the caller still mass-gates
against the patent's reported [M+H]+ before trusting.

This endpoint returned HTTP 500 for a period (see the note in ``patent_scan``),
which is why the deterministic text scan never depended on it; it is used here as
an EXTRA reconstruction source and degrades to nothing when unavailable.

It does NOT enumerate Markush / R-group tables: those come back without a resolved
SMILES (``smilesList`` empty), so table compounds still need the image layer.
"""

from __future__ import annotations

import logging
import re

log = logging.getLogger("e3miner.patent_leadmine")

_LEADMINE = "https://www.surechembl.org/api/patent/leadmine/{}"


def _norm_name(s: str) -> str:
    """A match key for a chemical name: lower-case, alphanumerics only, so spacing
    and punctuation OCR differences do not defeat a lookup."""
    return re.sub(r"[^a-z0-9]", "", (s or "").lower())


def fetch_structures(http, ucid: str) -> dict:
    """Return SureChEMBL's resolved structures for ``ucid`` (e.g.
    ``'WO-2025101942-A1'``)::

        {"available": bool, "reason": str,
         "by_name": {normalised_name: smiles},   # for EXAMPLE-name lookup
         "distinct": [smiles, ...], "count": n}   # every distinct resolved SMILES

    Best-effort: any transport/parse failure returns ``available=False`` with empty
    maps, so the caller's reconstruction proceeds unchanged."""
    try:
        d = http.json(_LEADMINE.format(ucid))
    except Exception as e:                                  # noqa: BLE001
        log.info("leadmine %s unavailable: %s", ucid, e)
        return {"available": False, "reason": f"{type(e).__name__}: {e}"[:160],
                "by_name": {}, "distinct": [], "count": 0}
    ents = d.get("entities", []) if isinstance(d, dict) else []
    by_name: dict[str, str] = {}
    distinct: dict[str, None] = {}
    for e in ents:
        if e.get("entityType") != "Mol":
            continue
        smi = e.get("resolvedForm")
        if not smi or smi == "None":
            continue
        name = e.get("entityText") or e.get("possiblyCorrectedText") or ""
        key = _norm_name(name)
        if key:
            by_name.setdefault(key, smi)
        distinct.setdefault(smi, None)
    return {"available": True, "reason": "",
            "by_name": by_name, "distinct": list(distinct), "count": len(distinct)}


def smiles_for_name(struct: dict, name: str, min_prefix: int = 40) -> str | None:
    """Resolve a compound ``name`` to a LeadMine SMILES from a ``fetch_structures``
    result, tolerating the different points at which the reconstructor and LeadMine
    truncate a long name: an exact normalised match first, else a prefix match in
    either direction once the shared prefix is at least ``min_prefix`` chars."""
    by = struct.get("by_name") or {}
    k = _norm_name(name)
    if not k:
        return None
    if k in by:
        return by[k]
    for kk, smi in by.items():
        if len(kk) >= min_prefix and len(k) >= min_prefix and \
                (k.startswith(kk) or kk.startswith(k)):
            return smi
    return None
