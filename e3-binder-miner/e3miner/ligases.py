"""Catalogue of E3 ubiquitin ligases (and substrate receptors) of interest for
ligand / binder / degrader discovery.

Each entry gives:
  gene      HGNC gene symbol (used for structured sources: PDB, ChEMBL,
            BindingDB, UniProt)
  terms     free-text terms used in literature / patent / news queries.
            Ambiguous short names (e.g. "CHIP", "ITCH") are written in a
            disambiguated form so that searches stay precise.
  family    a coarse grouping, used only for reporting

Add your own ligases with --ligase NAME --term "synonym" on the command line,
or by extending this dict.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Ligase:
    key: str
    gene: str
    terms: tuple[str, ...]
    family: str = ""
    note: str = ""
    extra_genes: tuple[str, ...] = field(default_factory=tuple)


def _L(key, gene, terms, family, note="", extra_genes=()):
    return Ligase(key, gene, tuple(terms), family, note, tuple(extra_genes))


LIGASES: dict[str, Ligase] = {
    l.key: l
    for l in [
        # --- Clinically validated / "classic" degrader handles -----------
        _L("CRBN", "CRBN", ["cereblon", "CRBN"], "CRL4 substrate receptor"),
        _L("VHL", "VHL", ["VHL", "von Hippel-Lindau", "pVHL"], "CRL2 substrate receptor"),
        _L("MDM2", "MDM2", ["MDM2", "HDM2"], "RING"),
        _L("cIAP1", "BIRC2", ["cIAP1", "BIRC2", "cIAP"], "RING (IAP)", extra_genes=("BIRC3",)),
        _L("XIAP", "XIAP", ["XIAP", "BIRC4"], "RING (IAP)"),
        # --- TRIM family -----------------------------------------------
        _L("TRIM21", "TRIM21", ["TRIM21", "Ro52"], "RING (TRIM)"),
        _L("TRIM24", "TRIM24", ["TRIM24"], "RING (TRIM)"),
        _L("TRIM25", "TRIM25", ["TRIM25"], "RING (TRIM)"),
        _L("TRIM33", "TRIM33", ["TRIM33"], "RING (TRIM)"),
        _L("TRIM58", "TRIM58", ["TRIM58"], "RING (TRIM)"),
        _L("TRIM7", "TRIM7", ["TRIM7"], "RING (TRIM)"),
        # --- HECT family -----------------------------------------------
        _L("NEDD4", "NEDD4", ["NEDD4", "NEDD4-1"], "HECT"),
        _L("NEDD4L", "NEDD4L", ["NEDD4L", "NEDD4-2"], "HECT"),
        _L("WWP1", "WWP1", ["WWP1"], "HECT"),
        _L("WWP2", "WWP2", ["WWP2"], "HECT"),
        _L("ITCH", "ITCH", ["ITCH E3", "ITCH ubiquitin", "AIP4"], "HECT"),
        _L("SMURF1", "SMURF1", ["SMURF1"], "HECT"),
        _L("SMURF2", "SMURF2", ["SMURF2"], "HECT"),
        _L("HUWE1", "HUWE1", ["HUWE1", "MULE"], "HECT"),
        _L("UBE3A", "UBE3A", ["UBE3A", "E6AP", "E6-AP"], "HECT"),
        # --- CRL4 DCAFs -------------------------------------------------
        _L("DCAF15", "DCAF15", ["DCAF15"], "CRL4 substrate receptor"),
        _L("DCAF16", "DCAF16", ["DCAF16"], "CRL4 substrate receptor"),
        _L("DCAF11", "DCAF11", ["DCAF11"], "CRL4 substrate receptor"),
        _L("DCAF1", "DCAF1", ["DCAF1", "VPRBP"], "CRL4 substrate receptor"),
        _L("DCAF2", "DTL", ["DCAF2", "DTL", "CDT2"], "CRL4 substrate receptor"),
        _L("AMBRA1", "AMBRA1", ["AMBRA1", "DCAF3"], "CRL4 substrate receptor"),
        _L("DDB2", "DDB2", ["DDB2"], "CRL4 substrate receptor"),
        # --- CRL3 BTB / Kelch -------------------------------------------
        _L("KEAP1", "KEAP1", ["KEAP1"], "CRL3 substrate receptor"),
        _L("KLHDC2", "KLHDC2", ["KLHDC2"], "CRL2 substrate receptor (C-degron)"),
        _L("KLHDC3", "KLHDC3", ["KLHDC3"], "CRL2 substrate receptor (C-degron)"),
        _L("KLHDC10", "KLHDC10", ["KLHDC10"], "CRL2 substrate receptor (C-degron)"),
        _L("KLHL20", "KLHL20", ["KLHL20"], "CRL3 substrate receptor"),
        _L("SPOP", "SPOP", ["SPOP"], "CRL3 substrate receptor"),
        _L("KBTBD4", "KBTBD4", ["KBTBD4"], "CRL3 substrate receptor"),
        _L("FEM1B", "FEM1B", ["FEM1B"], "CRL2 substrate receptor"),
        _L("FEM1C", "FEM1C", ["FEM1C"], "CRL2 substrate receptor"),
        # --- CRL1 F-box -------------------------------------------------
        _L("BTRC", "BTRC", ["beta-TrCP", "β-TrCP", "BTRC", "FBXW1A"], "SCF F-box", extra_genes=("FBXW11",)),
        _L("FBXW7", "FBXW7", ["FBXW7", "FBW7"], "SCF F-box"),
        _L("SKP2", "SKP2", ["SKP2"], "SCF F-box"),
        _L("FBXO22", "FBXO22", ["FBXO22"], "SCF F-box"),
        _L("FBXO42", "FBXO42", ["FBXO42"], "SCF F-box"),
        # --- Other RING / U-box ------------------------------------------
        _L("RNF4", "RNF4", ["RNF4"], "RING"),
        _L("RNF114", "RNF114", ["RNF114"], "RING"),
        _L("RNF126", "RNF126", ["RNF126"], "RING"),
        _L("RNF43", "RNF43", ["RNF43"], "RING (transmembrane)"),
        _L("ZNRF3", "ZNRF3", ["ZNRF3"], "RING (transmembrane)"),
        _L("CHIP", "STUB1", ["STUB1", "CHIP E3", "CHIP ubiquitin", "carboxyl terminus of Hsc70-interacting protein"], "U-box"),
        _L("Parkin", "PRKN", ["Parkin E3", "PRKN", "PARK2", "Parkin activator"], "RBR"),
        _L("HOIP", "RNF31", ["HOIP", "RNF31", "LUBAC"], "RBR"),
        _L("ARIH1", "ARIH1", ["ARIH1", "HHARI"], "RBR"),
        _L("MARCHF5", "MARCHF5", ["MARCHF5", "MARCH5"], "RING (MARCH)"),
        _L("RNF5", "RNF5", ["RNF5"], "RING"),
        _L("UBR", "UBR1", ["UBR1", "UBR2", "UBR box", "N-degron"], "N-recognin", extra_genes=("UBR2", "UBR5")),
        _L("GID4", "GID4", ["GID4"], "CTLH substrate receptor"),
        _L("CBL", "CBL", ["c-Cbl", "CBL-B", "Cbl-b"], "RING", extra_genes=("CBLB",)),
        _L("MDM4", "MDM4", ["MDMX", "MDM4", "HDMX"], "RING"),
        _L("TRAF6", "TRAF6", ["TRAF6"], "RING"),
        _L("RNF168", "RNF168", ["RNF168"], "RING"),
        _L("APC/C", "ANAPC2", ["APC/C", "anaphase-promoting complex", "CDC20", "CDH1 APC"], "RING (APC/C)"),
    ]
}


# Context terms that indicate a binder / ligand / degrader paper rather than a
# purely biological one.  Grouped so that sources with a short query budget can
# use the core group only.
BINDER_TERMS_CORE = [
    "ligand", "ligands", "binder", "binders", "inhibitor", "inhibitors",
    "PROTAC", "PROTACs", "degrader", "degraders", "molecular glue",
    "small molecule", "small-molecule", "recruiter", "handle",
]
BINDER_TERMS_EXTENDED = BINDER_TERMS_CORE + [
    "covalent", "fragment", "fragment-based", "chemical probe", "hit",
    "co-crystal", "crystal structure", "DEL", "DNA-encoded library",
    "targeted protein degradation", "TPD", "bifunctional", "heterobifunctional",
    "chimera", "macrocycle", "peptide", "stapled peptide", "agonist",
    "activator", "binding affinity",
]


def resolve(names: list[str] | None) -> list[Ligase]:
    """Resolve user-supplied names (case-insensitive key, gene or term) to Ligase
    objects. Unknown names become ad-hoc ligases searched by that name."""
    if not names or names == ["all"]:
        return list(LIGASES.values())
    out: list[Ligase] = []
    index = {}
    for l in LIGASES.values():
        for n in (l.key, l.gene, *l.terms, *l.extra_genes):
            index.setdefault(n.lower(), l)
    for n in names:
        l = index.get(n.lower())
        if l is None:
            l = Ligase(n, n.upper(), (n,), "custom")
        if l not in out:
            out.append(l)
    return out
