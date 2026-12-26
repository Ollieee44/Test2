"""Link a reconstructed structure to measured bioactivity in ChEMBL.

A structure recovered from a patent is a *claim*; ChEMBL turns it into *evidence*.
Given a molecule's InChIKey, this looks it up in EMBL-EBI's ChEMBL database and
returns its ChEMBL id, any approval/clinical phase, a compact summary of the
measured potencies on record (IC50 / Ki / Kd / EC50 / DC50 ...), and the targets
those measurements were made against.

Only the InChIKey is sent -- never the patent, the example, or anything about the
user -- so enrichment leaks nothing about what is being mined. It is opt-in
(``--chembl``) and best-effort: any network or parse failure yields ``{}`` and the
pipeline carries on with the structure alone. Results are cached by the shared
:class:`~e3miner.http.Http` layer, and molecules are de-duplicated by InChIKey, so
a batch asks ChEMBL once per distinct structure.
"""

from __future__ import annotations

import logging
import statistics

log = logging.getLogger("e3miner.chembl")

_BASE = "https://www.ebi.ac.uk/chembl/api/data"
_WEB = "https://www.ebi.ac.uk/chembl/compound_report_card"

# potency metrics we summarise, most-informative-for-a-degrader first
_POTENCY = ["DC50", "Ki", "Kd", "IC50", "EC50", "AC50", "GI50", "Potency"]
# unit -> factor to nanomolar
_TO_NM = {"nM": 1.0, "uM": 1e3, "\u00b5M": 1e3, "\u03bcM": 1e3, "mM": 1e6,
          "M": 1e9, "pM": 1e-3}


def _to_nm(value, unit):
    try:
        f = _TO_NM.get((unit or "").strip())
        return float(value) * f if f is not None else None
    except (TypeError, ValueError):
        return None


def _fmt_nm(nm: float) -> str:
    """Human nanomolar/micromolar string."""
    if nm >= 1e6:
        return f"{nm/1e6:.1f} mM"
    if nm >= 1e3:
        return f"{nm/1e3:.2f} \u00b5M"
    if nm >= 1:
        return f"{nm:.0f} nM"
    return f"{nm*1e3:.0f} pM"


def molecule_by_inchikey(http, inchikey: str) -> dict | None:
    """The ChEMBL molecule record for an InChIKey, or None if not found."""
    if not inchikey:
        return None
    try:
        return http.json(f"{_BASE}/molecule/{inchikey}.json")
    except Exception as e:                           # noqa: BLE001
        msg = str(e)
        if "404" not in msg:
            log.debug("ChEMBL molecule lookup failed for %s: %s", inchikey, msg)
        return None


def _activities(http, chembl_id: str) -> list[dict]:
    try:
        d = http.json(f"{_BASE}/activity.json",
                      params={"molecule_chembl_id": chembl_id,
                              "limit": 1000, "pchembl_value__isnull": "false"})
        acts = d.get("activities", [])
        if acts:
            return acts
        # some potent entries carry a value but no pChEMBL; fall back to all
        d = http.json(f"{_BASE}/activity.json",
                      params={"molecule_chembl_id": chembl_id, "limit": 1000})
        return d.get("activities", [])
    except Exception as e:                           # noqa: BLE001
        log.debug("ChEMBL activity lookup failed for %s: %s", chembl_id, e)
        return []


def _target_name(http, target_chembl_id: str) -> str:
    try:
        d = http.json(f"{_BASE}/target/{target_chembl_id}.json")
        return d.get("pref_name") or target_chembl_id
    except Exception:                                # noqa: BLE001
        return target_chembl_id


def summarise_activities(acts: list[dict]) -> dict:
    """Reduce a molecule's activities to one potency line + target set."""
    by_type: dict[str, list[float]] = {}
    targets: dict[str, int] = {}
    for a in acts:
        t = (a.get("standard_type") or "").strip()
        nm = _to_nm(a.get("standard_value"), a.get("standard_units"))
        if t and nm is not None and nm > 0:
            by_type.setdefault(t, []).append(nm)
        tgt = a.get("target_chembl_id")
        if tgt:
            targets[tgt] = targets.get(tgt, 0) + 1
    chosen = next((t for t in _POTENCY if t in by_type), None)
    if chosen is None and by_type:
        chosen = max(by_type, key=lambda k: len(by_type[k]))
    summary = ""
    best = {}
    if chosen:
        vals = sorted(by_type[chosen])
        med = statistics.median(vals)
        summary = f"{chosen} median {_fmt_nm(med)} (n={len(vals)})"
        best = {"type": chosen, "median_nM": round(med, 3),
                "best_nM": round(vals[0], 3), "n": len(vals)}
    return {"n_activities": len(acts), "activity_summary": summary,
            "best": best, "target_ids": sorted(targets, key=lambda k: -targets[k])}


def enrich_inchikey(http, inchikey: str, with_targets: bool = True) -> dict:
    """Full ChEMBL enrichment for one InChIKey: ``{}`` when not found."""
    mol = molecule_by_inchikey(http, inchikey)
    if not mol:
        return {}
    cid = mol.get("molecule_chembl_id") or ""
    out = {"chembl_id": cid,
           "chembl_url": f"{_WEB}/{cid}/" if cid else "",
           "pref_name": mol.get("pref_name") or "",
           "max_phase": mol.get("max_phase")}
    if cid:
        summ = summarise_activities(_activities(http, cid))
        out.update({k: summ[k] for k in ("n_activities", "activity_summary", "best")})
        ids = summ["target_ids"][:3] if with_targets else []
        out["targets"] = [_target_name(http, t) for t in ids]
    return out


def _flatten(enr: dict) -> dict:
    """Export-friendly flat fields from an enrichment dict."""
    if not enr:
        return {"chembl_id": "", "chembl_activity": "", "chembl_targets": "",
                "chembl_url": "", "chembl_max_phase": ""}
    return {"chembl_id": enr.get("chembl_id", ""),
            "chembl_activity": enr.get("activity_summary", ""),
            "chembl_targets": ", ".join(enr.get("targets", []) or []),
            "chembl_url": enr.get("chembl_url", ""),
            "chembl_max_phase": ("" if enr.get("max_phase") in (None, "")
                                 else str(enr.get("max_phase")))}


def enrich_rows(http, rows: list[dict], progress=None) -> int:
    """Enrich reconstruction result rows in place by their InChIKey (deduped).
    Adds chembl_id / chembl_activity / chembl_targets / chembl_url /
    chembl_max_phase to each row. Returns how many distinct molecules matched."""
    cache: dict[str, dict] = {}
    matched = 0
    keys = []
    for r in rows:
        ik = (r.get("inchikey") or "").strip()
        if ik and ik not in cache:
            keys.append(ik)
            cache[ik] = None                         # placeholder (reserve order)
    for i, ik in enumerate(keys):
        try:
            enr = enrich_inchikey(http, ik)
        except Exception as e:                       # noqa: BLE001
            log.debug("enrich failed for %s: %s", ik, e)
            enr = {}
        cache[ik] = enr
        if enr:
            matched += 1
        if progress:
            progress(i + 1, len(keys), "chembl", ik, 1 if enr else 0, "")
    for r in rows:
        r.update(_flatten(cache.get((r.get("inchikey") or "").strip()) or {}))
    return matched
