"""Compound-level extraction: individual binders (SMILES) with measured
affinities and computed properties, de-duplicated across sources so you can
triage by structure and developability, not just read documents.

Sources with per-compound structures:
  ChEMBL     measured activities (Ki/Kd/IC50/EC50) with canonical SMILES
  BindingDB  measured affinities with SMILES
  PDB        bound small-molecule ligands (SMILES from the chemical component)
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import logging

from . import chem
from .ligases import Ligase
from .sources import uniprot_accessions
from .sources.chembl import targets_for

log = logging.getLogger("e3miner.compounds")
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"


@dataclass
class Compound:
    ligase: str
    smiles: str
    source: str                 # chembl / bindingdb / pdb
    source_url: str             # link to the compound / entry
    doc_url: str = ""           # link to the paper / patent it came from
    name: str = ""
    chembl_id: str = ""
    affinity_type: str = ""     # Ki / Kd / IC50 / EC50
    affinity_nM: float | None = None
    pchembl: float | None = None
    assay: str = ""             # binding / functional / cell-based / ADME ...
    assay_desc: str = ""        # free-text assay description
    cls: str = ""               # ligand / binder, PROTAC / bifunctional, fragment, glue?
    cls_notes: list[str] = field(default_factory=list)
    recruiter: str = ""         # E3 recruiter warhead contained (VHL / CRBN / ...), if any
    target: str = ""            # protein the activity was measured against (POI, when not the E3 itself)
    max_phase: str = ""         # clinical phase, if any (ChEMBL)
    props: dict = field(default_factory=dict)
    flags: list[str] = field(default_factory=list)
    inchikey: str = ""

    def to_dict(self):
        d = asdict(self)
        d.update(self.props)
        d.pop("props")
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "Compound":
        """Rebuild from a to_dict() mapping: flattened property keys are
        re-nested into props so the round-trip is lossless."""
        fields = cls.__dataclass_fields__
        kw = {k: v for k, v in d.items() if k in fields and k != "props"}
        kw["props"] = {k: v for k, v in d.items() if k not in fields}
        return cls(**kw)


# ChEMBL assay_type codes -> human labels
ASSAY_LABEL = {"B": "binding", "F": "functional", "A": "ADME", "T": "toxicity",
               "P": "physicochemical", "U": "unassigned"}


def _num(x):
    try:
        return float(str(x).lstrip("<>~= "))
    except (TypeError, ValueError):
        return None


def _nM(val, units):
    v = _num(val)
    if v is None:
        return None
    u = (units or "nM").lower()
    return {"nm": 1, "um": 1e3, "µm": 1e3, "mm": 1e6, "m": 1e9, "pm": 1e-3}.get(u, 1) * v


def _finish(ligase, smiles, source, source_url, doc_url, name, chembl_id,
            atype, aff_nM, pchembl, max_phase, fallback, assay_code="", assay_desc=""):
    p = chem.from_smiles(smiles, fallback)
    assay = ASSAY_LABEL.get(assay_code, "") if assay_code else ""
    cls, notes = chem.classify_compound(p, smiles, assay_code, name)
    return Compound(
        ligase=ligase, smiles=smiles, source=source, source_url=source_url,
        doc_url=doc_url, name=name or "", chembl_id=chembl_id or "",
        affinity_type=atype or "", affinity_nM=aff_nM, pchembl=pchembl,
        assay=assay, assay_desc=(assay_desc or "")[:200], cls=cls, cls_notes=notes,
        recruiter=chem.recruiter_e3(smiles),
        max_phase=str(max_phase) if max_phase not in (None, "") else "",
        props=p.as_dict(), flags=p.flags, inchikey=p.inchikey or (fallback or {}).get("inchikey", ""),
    )


def from_chembl(http, lig: Ligase, max_compounds: int):
    tids = {}
    for g in [lig.gene, *lig.extra_genes]:
        for t in targets_for(http, g):
            tids[t["target_chembl_id"]] = t.get("pref_name", "")
    tlist = list(tids)
    seen = {}
    for b in range(0, len(tlist), 20):
        batch = tlist[b:b + 20]
        url, params, pages = f"{CHEMBL}/activity.json", {
            "target_chembl_id__in": ",".join(batch),
            "standard_type__in": "Ki,Kd,IC50,EC50,Potency",
            "limit": 1000, "only": "molecule_chembl_id,canonical_smiles,standard_type,"
            "standard_value,standard_units,pchembl_value,document_chembl_id,"
            "assay_type,assay_description"}, 0
        while url and pages < 25 and len(seen) < max_compounds:
            try:
                d = http.json(url, params=params)
            except Exception as e:   # ChEMBL 500s on deep offset paging; keep partial
                log.warning("chembl compound paging stopped: %s", e)
                break
            pages += 1
            for a in d.get("activities", []):
                sm = a.get("canonical_smiles")
                mid = a.get("molecule_chembl_id")
                if not sm or not mid:
                    continue
                aff = _nM(a.get("standard_value"), a.get("standard_units"))
                pc = _num(a.get("pchembl_value"))
                # keep the strongest measurement per molecule
                prev = seen.get(mid)
                if prev and (pc is None or (prev[1] is not None and prev[1] >= pc)):
                    continue
                seen[mid] = (a, pc, sm)
            nxt = (d.get("page_meta") or {}).get("next")
            url, params = (("https://www.ebi.ac.uk" + nxt) if nxt else None), None
    # fetch names / phases / fallback properties in bulk
    ids = list(seen)
    meta = {}
    for i in range(0, len(ids), 50):
        chunk = ids[i:i + 50]
        d = http.json(f"{CHEMBL}/molecule.json", params={
            "molecule_chembl_id__in": ",".join(chunk), "limit": 50,
            "only": "molecule_chembl_id,pref_name,max_phase,molecule_properties,"
                    "molecule_structures"})
        for m in d.get("molecules", []):
            meta[m["molecule_chembl_id"]] = m
    for mid, (a, pc, sm) in seen.items():
        m = meta.get(mid, {})
        mp = m.get("molecule_properties") or {}
        fb = {"mw": mp.get("full_mwt"), "logp": mp.get("alogp"), "hbd": mp.get("hbd"),
              "hba": mp.get("hba"), "tpsa": mp.get("psa"), "rotb": mp.get("rtb"),
              "aromatic_rings": mp.get("aromatic_rings"), "heavy_atoms": mp.get("heavy_atoms"),
              "qed": mp.get("qed_weighted"), "ro5_violations": mp.get("num_ro5_violations")}
        did = a.get("document_chembl_id")
        doc_url = f"https://www.ebi.ac.uk/chembl/document_report_card/{did}/" if did else ""
        yield _finish(lig.key, sm, "chembl",
                      f"https://www.ebi.ac.uk/chembl/compound_report_card/{mid}/",
                      doc_url, m.get("pref_name"), mid, a.get("standard_type"),
                      _nM(a.get("standard_value"), a.get("standard_units")), pc,
                      m.get("max_phase"), fb,
                      assay_code=a.get("assay_type", ""), assay_desc=a.get("assay_description", ""))


def from_bindingdb(http, lig: Ligase, max_compounds: int):
    accs = [a for g in [lig.gene, *lig.extra_genes] for a in uniprot_accessions(http, g)]
    if not accs:
        return
    data = http.json("https://bindingdb.org/rest/getLigandsByUniprots",
                     params={"uniprot": ",".join(accs), "cutoff": 100000,
                             "response": "application/json"})
    body = next(iter(data.values()), {}) if isinstance(data, dict) else {}
    best = {}
    for r in body.get("affinities") or []:
        sm = (r.get("smile") or "").split(" ")[0]  # strip trailing |r| flags
        if not sm:
            continue
        aff = _nM(r.get("affinity"), "nM")
        key = sm
        if key in best and aff is not None and best[key][1] is not None and best[key][1] <= aff:
            continue
        best[key] = (r, aff, sm)
    for i, (r, aff, sm) in enumerate(best.values()):
        if i >= max_compounds:
            break
        pmid, doi = r.get("pmid"), r.get("doi")
        doc = (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid
               else (f"https://doi.org/{doi}" if doi else ""))
        mono = r.get("monomerid")
        url = (f"https://www.bindingdb.org/bind/chemsearch/marvin/MolStructure.jsp?monomerid={mono}"
               if mono else doc)
        yield _finish(lig.key, sm, "bindingdb", url, doc, "", "",
                      r.get("affinity_type"), aff, None, "", None,
                      assay_code="B", assay_desc="BindingDB measured affinity")


def _lig_target_re(lig: Ligase):
    import re
    terms = [t for t in (lig.gene, lig.key, *lig.terms, *lig.extra_genes) if len(t) >= 3]
    alt = "|".join(re.escape(t) for t in sorted(set(terms), key=len, reverse=True))
    return re.compile(r"(?<![A-Za-z0-9])(?:" + alt + r")(?![A-Za-z0-9])", re.I)


def from_chembl_warhead(http, lig: Ligase, max_keep: int = 25, max_candidates: int = 400):
    """Molecules in ChEMBL that *carry* this E3's recruiter warhead but were
    measured against some *other* target — i.e. degraders using the E3 as a
    handle, which the target-keyed pull never surfaces. Every hit has real
    activity data (binding / functional / ADME); returns the strongest-measured
    `max_keep`, each tagged with the E3 it recruits and the target (POI) it was
    tested against."""
    from .warheads import WARHEAD_SUBSTRUCTURE
    frags = WARHEAD_SUBSTRUCTURE.get(lig.key)
    if not frags:
        for k, v in WARHEAD_SUBSTRUCTURE.items():   # case-insensitive key match
            if k.lower() == lig.key.lower():
                frags = v
                break
    if not frags:
        return []
    # 1) candidate molecules containing the warhead substructure
    cand, seen = [], set()
    for frag in frags:
        try:
            d = http.json(f"{CHEMBL}/substructure/{frag}.json",
                          params={"limit": 1000, "only": "molecule_chembl_id"})
        except Exception as e:
            log.warning("warhead substructure search failed (%s): %s", lig.key, e)
            continue
        for m in d.get("molecules", []):
            mid = m.get("molecule_chembl_id")
            if mid and mid not in seen:
                seen.add(mid); cand.append(mid)
            if len(cand) >= max_candidates:
                break
        if len(cand) >= max_candidates:
            break
    if not cand:
        return []
    # 2) cross-target activities (exclude the E3 itself; keep binding/functional/ADME)
    lig_re = _lig_target_re(lig)
    best = {}
    for b in range(0, len(cand), 40):
        batch = cand[b:b + 40]
        try:
            d = http.json(f"{CHEMBL}/activity.json", params={
                "molecule_chembl_id__in": ",".join(batch), "assay_type__in": "B,F,A",
                "limit": 1000, "only": "molecule_chembl_id,target_pref_name,standard_type,"
                "standard_value,standard_units,pchembl_value,assay_type,assay_description,"
                "document_chembl_id"})
        except Exception as e:
            log.warning("warhead activity fetch stopped (%s): %s", lig.key, e)
            break
        for a in d.get("activities", []):
            tgt = a.get("target_pref_name") or ""
            if not tgt or tgt == "Unchecked" or lig_re.search(tgt):
                continue   # drop no-target and same-target (already in the normal pull)
            mid = a.get("molecule_chembl_id")
            pc = _num(a.get("pchembl_value"))
            prev = best.get(mid)
            if prev and (pc is None or (prev[1] is not None and prev[1] >= pc)):
                continue
            best[mid] = (a, pc, tgt)
    if not best:
        return []
    # 3) strongest-measured first, keep max_keep
    ranked = sorted(best.items(), key=lambda kv: (kv[1][1] is None, -(kv[1][1] or 0)))[:max_keep]
    ids = [mid for mid, _ in ranked]
    # 4) structures + properties
    meta = {}
    for i in range(0, len(ids), 50):
        chunk = ids[i:i + 50]
        d = http.json(f"{CHEMBL}/molecule.json", params={
            "molecule_chembl_id__in": ",".join(chunk), "limit": 50,
            "only": "molecule_chembl_id,pref_name,max_phase,molecule_properties,molecule_structures"})
        for m in d.get("molecules", []):
            meta[m["molecule_chembl_id"]] = m
    out = []
    for mid, (a, pc, tgt) in ranked:
        m = meta.get(mid, {})
        sm = (m.get("molecule_structures") or {}).get("canonical_smiles")
        if not sm:
            continue
        mp = m.get("molecule_properties") or {}
        fb = {"mw": mp.get("full_mwt"), "logp": mp.get("alogp"), "hbd": mp.get("hbd"),
              "hba": mp.get("hba"), "tpsa": mp.get("psa"), "rotb": mp.get("rtb"),
              "aromatic_rings": mp.get("aromatic_rings"), "heavy_atoms": mp.get("heavy_atoms"),
              "qed": mp.get("qed_weighted"), "ro5_violations": mp.get("num_ro5_violations")}
        did = a.get("document_chembl_id")
        doc_url = f"https://www.ebi.ac.uk/chembl/document_report_card/{did}/" if did else ""
        c = _finish(lig.key, sm, "chembl-warhead",
                    f"https://www.ebi.ac.uk/chembl/compound_report_card/{mid}/",
                    doc_url, m.get("pref_name"), mid, a.get("standard_type"),
                    _nM(a.get("standard_value"), a.get("standard_units")), pc,
                    m.get("max_phase"), fb,
                    assay_code=a.get("assay_type", ""), assay_desc=a.get("assay_description", ""))
        c.target = tgt
        if not c.recruiter:
            c.recruiter = lig.key
        out.append(c)
    return out


def collect(http, lig: Ligase, sources: list[str], max_compounds: int = 4000):
    out, err = [], []
    if "chembl" in sources:
        try:
            out += list(from_chembl(http, lig, max_compounds))
        except Exception as e:
            err.append(f"chembl-compounds/{lig.key}: {type(e).__name__}: {e}"[:200])
    if "bindingdb" in sources:
        try:
            out += list(from_bindingdb(http, lig, max_compounds))
        except Exception as e:
            err.append(f"bindingdb-compounds/{lig.key}: {type(e).__name__}: {e}"[:200])
    return dedup(out), err


def dedup(cs: list[Compound]) -> list[Compound]:
    """One row per (ligase, InChIKey|SMILES); keep the strongest affinity and
    merge the source links."""
    by = {}
    for c in cs:
        k = (c.ligase, c.inchikey or c.smiles)
        cur = by.get(k)
        if cur is None:
            by[k] = c
            continue
        # prefer the record with a (stronger) affinity
        better = (c.affinity_nM is not None and
                  (cur.affinity_nM is None or c.affinity_nM < cur.affinity_nM))
        keep, drop = (c, cur) if better else (cur, c)
        if drop.source not in keep.source:
            keep.source = keep.source + "+" + drop.source
        if not keep.doc_url and drop.doc_url:
            keep.doc_url = drop.doc_url
        by[k] = keep
    res = list(by.values())
    res.sort(key=lambda c: (c.affinity_nM is None, c.affinity_nM if c.affinity_nM is not None else 0))
    return res
