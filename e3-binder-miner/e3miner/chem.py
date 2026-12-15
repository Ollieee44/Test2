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
