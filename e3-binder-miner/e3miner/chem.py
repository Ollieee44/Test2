"""Molecular properties and triage flags for a SMILES string.

RDKit is used when installed (then every compound is scored uniformly from its
structure); without it, properties supplied by the source (e.g. ChEMBL's own
computed `molecule_properties`) are used and anything missing is left blank.
Install with `pip install rdkit`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
    HAVE_RDKIT = True
except Exception:  # pragma: no cover - exercised only where rdkit is absent
    HAVE_RDKIT = False

# Property field names, in display order, with human labels and units.
PROPERTIES = [
    ("mw", "MW", "Da"), ("logp", "cLogP", ""), ("hbd", "HBD", ""),
    ("hba", "HBA", ""), ("tpsa", "TPSA", "Å²"), ("rotb", "RotB", ""),
    ("aromatic_rings", "ArRings", ""), ("heavy_atoms", "HeavyAt", ""),
    ("fsp3", "Fsp3", ""), ("qed", "QED", ""), ("ro5_violations", "Ro5 viol.", ""),
]
PROP_KEYS = [p[0] for p in PROPERTIES]


@dataclass
class Props:
    mw: float | None = None
    logp: float | None = None
    hbd: int | None = None
    hba: int | None = None
    tpsa: float | None = None
    rotb: int | None = None
    aromatic_rings: int | None = None
    heavy_atoms: int | None = None
    fsp3: float | None = None
    qed: float | None = None
    ro5_violations: int | None = None
    inchikey: str = ""
    flags: list[str] = field(default_factory=list)

    def as_dict(self):
        d = {k: getattr(self, k) for k in PROP_KEYS}
        d["inchikey"] = self.inchikey
        d["flags"] = self.flags
        return d


def _round(x, n=1):
    return round(x, n) if x is not None else None


def triage(p: Props) -> list[str]:
    """Rule-of-5 / Veber / fragment (rule-of-3) / PROTAC-like flags.

    These are coarse developability buckets, not pass/fail verdicts. Degrader
    warheads and molecular glues often sit 'beyond rule of 5' by design.
    """
    f = []
    mw, logp, hbd, hba = p.mw, p.logp, p.hbd, p.hba
    rotb, tpsa = p.rotb, p.tpsa
    if None not in (mw, logp, hbd, hba):
        ro5 = (mw <= 500) + (logp <= 5) + (hbd <= 5) + (hba <= 10)
        if ro5 == 4:
            f.append("Lipinski Ro5")
        if mw > 500 and mw <= 1000:
            f.append("bRo5")           # beyond rule of 5 (degrader / glue space)
        if mw > 1000:
            f.append("large/PROTAC-like")
        if mw <= 300 and logp <= 3 and hbd <= 3 and hba <= 3 and (rotb is None or rotb <= 3):
            f.append("fragment (Ro3)")
    if None not in (rotb, tpsa) and rotb <= 10 and tpsa <= 140:
        f.append("Veber")
    if p.qed is not None and p.qed >= 0.67:
        f.append("high QED")
    return f


# SMARCA/IMiD etc. are handled by name; these are structural SMARTS for the two
# dominant E3 handles, to recognise a molecule that *contains* a known recruiter
# warhead (i.e. it is a PROTAC/conjugate built on that handle, not a fresh ligand).
# Each entry: (display name, E3 ligase key the warhead recruits, SMARTS). Only
# the two structurally distinctive, dominant handles are matched by substructure
# (adding fragile SMARTS for IAP/MDM2 risks false positives); other recruiters
# are tracked by the curated reference set and by name in role.py.
_HANDLE_DEFS = [
    ("cereblon (IMiD)", "CRBN", "O=C1CCC(N2Cc3ccccc3C2=O)C(=O)N1"),
    ("cereblon (glutarimide)", "CRBN", "O=C1CCC(N)C(=O)N1"),
    ("VHL (hydroxyproline)", "VHL", "OC1CC(C(=O)N)N(C(=O))C1"),
]
_HANDLE_SMARTS = None


def _handle_smarts():
    global _HANDLE_SMARTS
    if _HANDLE_SMARTS is None and HAVE_RDKIT:
        _HANDLE_SMARTS = []
        for name, e3, smt in _HANDLE_DEFS:
            m = Chem.MolFromSmarts(smt)
            if m is not None:
                _HANDLE_SMARTS.append((name, e3, m))
    return _HANDLE_SMARTS or []


def contained_handle(smiles: str) -> str:
    """Name of a known E3 recruiter warhead contained in the molecule, if any."""
    if not (HAVE_RDKIT and smiles):
        return ""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ""
    for name, e3, pat in _handle_smarts():
        if m.HasSubstructMatch(pat):
            return name
    return ""


def recruiter_e3(smiles: str) -> str:
    """E3 ligase key of a recruiter warhead contained in the molecule, e.g.
    'VHL' or 'CRBN', or '' if none is recognised. This is what lets a molecule
    whose primary target is something else still be surfaced as E3-relevant
    chemistry (it carries, say, a VHL warhead)."""
    if not (HAVE_RDKIT and smiles):
        return ""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ""
    for name, e3, pat in _handle_smarts():
        if m.HasSubstructMatch(pat):
            return e3
    return ""


def classify_compound(p: Props, smiles: str = "", assay_type: str = "", name: str = "") -> tuple[str, list[str]]:
    """Coarse modality class for a measured binder, plus notes.

    Returns (cls, notes) where cls is one of:
      'PROTAC / bifunctional'  large, flexible, two-headed degrader
      'molecular glue?'        small, rigid-ish, from a degradation/functional readout
      'fragment'               rule-of-3 fragment
      'ligand / binder'        a conventional E3 ligand / small-molecule binder
      'unknown'                not enough data
    """
    notes = []
    handle = contained_handle(smiles)
    if handle:
        notes.append(f"contains {handle} warhead")
    mw, rotb, hba = p.mw, p.rotb, p.hba
    if mw is None:
        return "unknown", notes
    # PROTAC / bifunctional: big and flexible, usually two binding heads + linker
    if mw >= 700 and (rotb is None or rotb >= 9 or (hba is not None and hba >= 8)):
        return "PROTAC / bifunctional", notes
    if mw >= 900:
        return "PROTAC / bifunctional", notes
    if "fragment (Ro3)" in (p.flags or []) or (mw <= 300 and (rotb is None or rotb <= 3)):
        return "fragment", notes
    # small molecule scored only in a functional/degradation assay → possible glue
    if assay_type == "F" and mw <= 600:
        notes.append("functional/degradation assay")
        return "molecular glue?", notes
    return "ligand / binder", notes


def from_smiles(smiles: str, fallback: dict | None = None) -> Props:
    """Compute properties from a SMILES. `fallback` supplies source-provided
    values (e.g. ChEMBL molecule_properties) used when RDKit is unavailable."""
    p = Props()
    if HAVE_RDKIT and smiles:
        m = Chem.MolFromSmiles(smiles)
        if m is not None:
            p.mw = _round(Descriptors.MolWt(m))
            p.logp = _round(Crippen.MolLogP(m), 2)
            p.hbd = rdMolDescriptors.CalcNumHBD(m)
            p.hba = rdMolDescriptors.CalcNumHBA(m)
            p.tpsa = _round(rdMolDescriptors.CalcTPSA(m))
            p.rotb = rdMolDescriptors.CalcNumRotatableBonds(m)
            p.aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(m)
            p.heavy_atoms = m.GetNumHeavyAtoms()
            p.fsp3 = _round(rdMolDescriptors.CalcFractionCSP3(m), 2)
            try:
                p.qed = _round(QED.qed(m), 2)
            except Exception:
                pass
            p.ro5_violations = sum([p.mw > 500, p.logp > 5, p.hbd > 5, p.hba > 10])
            try:
                p.inchikey = Chem.MolToInchiKey(m)
            except Exception:
                p.inchikey = ""
            p.flags = triage(p)
            return p
    # No RDKit (or unparseable SMILES): take whatever the source gave us.
    fb = fallback or {}
    for k in PROP_KEYS:
        v = fb.get(k)
        if v not in (None, ""):
            setattr(p, k, float(v) if k in ("mw", "logp", "tpsa", "fsp3", "qed") else int(float(v)))
    p.inchikey = fb.get("inchikey", "")
    p.flags = triage(p)
    return p
