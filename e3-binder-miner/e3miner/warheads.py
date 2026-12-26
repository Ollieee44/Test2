"""A small curated set of canonical E3-recruiter warheads (the recruiting
ligands used to build PROTACs and related degraders), with authoritative SMILES
taken from ChEMBL. These are injected into the compound table as *reference*
anchors (source = "reference") whenever their E3 ligase is among the ones being
searched, so you always have the known recruiter chemistry — and its computed
properties, e.g. HBD — to compare fresh hits against, even before any new
warhead has propagated into ChEMBL/BindingDB.

They are curated reference structures, not measured hits: affinity is left
blank on purpose. SMILES were validated with RDKit before being committed.
"""

from __future__ import annotations

from . import chem
from .compounds import Compound

# (name, [catalogue keys it recruits], ChEMBL id, canonical SMILES, note)
WARHEADS = [
    ("VH032", ["VHL"], "CHEMBL3344081",
     "CC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C",
     "prototypical VHL ligand (hydroxyproline), basis of most VHL PROTACs"),
    ("VH298", ["VHL"], "CHEMBL5571297",
     "Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](NC(=O)CC2(C#N)CC2)C(C)(C)C)cc1",
     "high-affinity VHL ligand / probe"),
    ("thalidomide", ["CRBN"], "CHEMBL468",
     "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",
     "parent IMiD / cereblon (CRBN) recruiter (phthalimide-glutarimide)"),
    ("lenalidomide", ["CRBN"], "CHEMBL848",
     "Nc1cccc2c1CN(C1CCC(=O)NC1=O)C2=O",
     "IMiD cereblon (CRBN) recruiter (4-amino isoindolinone)"),
    ("pomalidomide", ["CRBN"], "CHEMBL43452",
     "Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O",
     "IMiD cereblon (CRBN) recruiter, common PROTAC handle"),
    ("LCL161", ["cIAP1", "XIAP"], "CHEMBL2431768",
     "CN[C@@H](C)C(=O)N[C@H](C(=O)N1CCC[C@H]1c1nc(C(=O)c2ccc(F)cc2)cs1)C1CCCCC1",
     "SMAC-mimetic IAP antagonist (cIAP1/XIAP), basis of SNIPER degraders"),
    ("nutlin-3", ["MDM2"], "CHEMBL191334",
     "COc1ccc(C2=N[C@@H](c3ccc(Cl)cc3)[C@@H](c3ccc(Cl)cc3)N2C(=O)N2CCNC(=O)C2)c(OC(C)C)c1",
     "cis-imidazoline MDM2 antagonist (p53-MDM2), used as an MDM2 recruiter"),
    ("milademetan", ["MDM2"], "CHEMBL4292264",
     "CC1(C)CCC2(CC1)N[C@@H](C(=O)N[C@@H]1CC[C@@H](C(N)=O)OC1)[C@H](c1ccnc(Cl)c1F)[C@]21C(=O)Nc2cc(Cl)ccc21",
     "clinical spiro-oxindole MDM2 inhibitor"),
]

REF_CLASS = "recruiter warhead"

# Substructure queries (SMILES) used to pull, from ChEMBL, molecules that *carry*
# a given E3's recruiter warhead — including degraders measured against some other
# target, which the normal target-keyed pull never sees. Keyed by catalogue key.
WARHEAD_SUBSTRUCTURE = {
    # VHL cores, most-specific/novel first so the discovery resolver captures them
    # before the broad classic core fills its pool:
    #
    #  * NEW-GENERATION direct VHL engagers -- a C2-(hetero)aryl 4-hydroxy-
    #    pyrrolidine (1 HBD: the ring hydroxyl only), NOT the classic C2-carbox-
    #    amide hydroxyproline (2 HBD). The chemotype is really "2-aromatic-4-
    #    hydroxy-N-acyl-pyrrolidine", which is a SMARTS, not one SMILES (see the
    #    generalized tier in chem.py that DETECTS it); the search backends take
    #    only SMILES substructures, so we enumerate the heteroaryls actually used
    #    in this series (thiazole, isoxazole, thiophene, oxazole, pyridine). Each
    #    matches just its isomer, so the set is deliberately low-noise.
    #  * CLASSIC VH032 methyl-thiazole-benzyl cap, AND the broader hydroxyproline-
    #    2-carboxamide core so VHL PROTACs with a different cap are still pulled.
    "VHL": ["OC1CNC(c2cscn2)C1",            # new-gen: 2-thiazolyl-4-hydroxypyrrolidine
            "OC1CNC(c2ccon2)C1",            # new-gen: 2-isoxazolyl
            "OC1CNC(c2cccs2)C1",            # new-gen: 2-thienyl
            "OC1CNC(c2ocnc2)C1",            # new-gen: 2-oxazolyl
            "OC1CNC(c2ccncc2)C1",           # new-gen: 2-pyridyl
            "OC1CC(C(=O)NCc2ccc(-c3scnc3C)cc2)NC1",
            "OC1CC(C(=O)N)NC1"],
    # cereblon IMiD cores: phthalimide-glutarimide (thalidomide/pomalidomide) and
    # isoindolinone-glutarimide (lenalidomide)
    "CRBN": ["O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",
             "O=C1CCC(N2Cc3ccccc3C2=O)C(=O)N1"],
    # IAP (cIAP1/XIAP) SMAC-mimetic: the N-methylalanyl -> amide -> pyrrolidine-2-
    # carboxamide AVPI mimic shared by LCL161/birinapant/SNIPER recruiters.
    "IAP": ["CNC(C)C(=O)NC(C(=O)N1CCCC1)C1CCCCC1"],
    # MDM2: the nutlin cis-diaryl-imidazoline. (The idasanutlin/milademetan
    # pyrrolidine spiro-oxindole can't be expressed as one SMILES substructure --
    # it needs the "spiro quaternary C" SMARTS -- so it is covered by the detection
    # handle in chem.py, not this ChEMBL-search SMILES set.)
    "MDM2": ["C1=NC(c2ccccc2)C(c2ccccc2)N1"],
}


def _ci_match(key: str, wanted: set[str]) -> str:
    """Return the caller's spelling of a ligase key that matches `key`
    case-insensitively, or '' if none is being searched."""
    kl = key.lower()
    for w in wanted:
        if w.lower() == kl:
            return w
    return ""


def reference_compounds(ligase_keys: list[str]) -> list[Compound]:
    """Curated recruiter warheads for any of the ligases being searched."""
    wanted = set(ligase_keys)
    out = []
    for name, e3s, cid, smiles, note in WARHEADS:
        for e3 in e3s:
            lig = _ci_match(e3, wanted)
            if not lig:
                continue
            p = chem.from_smiles(smiles, None)
            out.append(Compound(
                ligase=lig, smiles=smiles, source="reference",
                source_url=f"https://www.ebi.ac.uk/chembl/compound_report_card/{cid}/" if cid else "",
                doc_url="", name=name, chembl_id=cid or "",
                affinity_type="", affinity_nM=None, pchembl=None,
                assay="", assay_desc="curated reference recruiter (not a measurement)",
                cls=REF_CLASS, cls_notes=[note], recruiter=e3,
                max_phase="", props=p.as_dict(), flags=p.flags, inchikey=p.inchikey,
            ))
    return out
