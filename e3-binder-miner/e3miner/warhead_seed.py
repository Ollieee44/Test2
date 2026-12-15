"""Self-extending warhead cores: derive *provisional* recruiter substructures
for an E3 ligase from the miner's own confirmed direct binders.

The curated ``warheads.WARHEAD_SUBSTRUCTURE`` set only covers mature handles
(VHL, CRBN). For an emerging or novel E3 there is no hand-written rulebook, and
the substructure-discovery source therefore has nothing to search with -- a
chicken-and-egg problem, since you cannot search for a warhead you have not yet
catalogued.

But the miner already pulls, per E3, the *direct* binders of the ligase itself
from ChEMBL / BindingDB / PDB (the target-role compounds: measured against the
ligase, not used as a handle against some other protein). The shared chemotype
of those binders IS, in effect, the ligase's emerging warhead. So we:

  * take the strongest confirmed direct binders of the E3;
  * reduce each to its Bemis-Murcko scaffold (the ring systems + linkers, minus
    peripheral substituents) and keep scaffolds shared by >= min_support binders;
  * treat any PDB co-crystal ligand's scaffold as authoritative on its own (a
    solved structure is ground truth that the compound binds the ligase).

These are PROVISIONAL cores -- clearly tagged ``auto-murcko`` / ``pdb-cocrystal``
and used only to seed discovery for manual review, never asserted as curated
truth. They let the rulebook extend itself: the first time a novel E3 gets a few
published ligands (or one co-crystal), the miner learns a core and can go find
the patents built on it.

Note what this deliberately does NOT try to do: covalent recruiters (defined by
an electrophile + a bespoke scaffold) and molecular glues (no transferable
warhead at all) are not well served by scaffold substructure search; those need
the target/activity path, not this one.
"""

from __future__ import annotations

import logging

log = logging.getLogger("e3miner.warhead_seed")

# A core needs at least this much ring system to be a useful, low-noise
# substructure query: a lone benzene (1 ring) matches far too much.
_MIN_RINGS = 2
_MIN_HEAVY = 10


def _rings_heavy(mol) -> tuple[int, int]:
    return mol.GetRingInfo().NumRings(), mol.GetNumHeavyAtoms()


def _murcko(smiles: str):
    """(canonical Murcko-scaffold SMILES, ring count, heavy-atom count) for a
    single molecule, or None. Used for a lone PDB co-crystal ligand: its ring-
    and-linker framework. (For a *series* of measured binders we take the MCS
    instead, which also keeps shared decorations like a key hydroxyl.)"""
    try:
        from rdkit import Chem
        from rdkit.Chem.Scaffolds import MurckoScaffold
    except Exception:                                   # noqa: BLE001
        return None
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return None
    try:
        scaf = MurckoScaffold.GetScaffoldForMol(mol)
    except Exception:                                   # noqa: BLE001
        return None
    if scaf is None or scaf.GetNumAtoms() == 0:
        return None
    rings, heavy = _rings_heavy(scaf)
    if rings < 1:
        return None
    return Chem.MolToSmiles(scaf), rings, heavy


def _cluster(mols, cutoff: float = 0.45) -> list[list[int]]:
    """Butina-cluster molecules by Morgan-fingerprint Tanimoto distance so each
    cluster is one chemotype. Congeners (e.g. VH032 / VH298) land together; a
    diverse binder set splits into separate clusters instead of collapsing to a
    meaningless common core. Returns clusters as lists of indices into ``mols``,
    largest first."""
    try:
        from rdkit.Chem import AllChem, DataStructs
        from rdkit.ML.Cluster import Butina
    except Exception:                                   # noqa: BLE001
        return [[i] for i in range(len(mols))]
    fps = [AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048) for m in mols]
    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend(1.0 - s for s in sims)
    clusters = Butina.ClusterData(dists, len(fps), cutoff, isDistData=True)
    return sorted((list(c) for c in clusters), key=len, reverse=True)


def _mcs_core(mols):
    """Maximum common substructure across a congeneric cluster, returned as a
    concrete SMILES (extracted from one exemplar so it can be used as a
    substructure query -- the raw MCS is SMARTS, which the search backends do not
    take). Preserves shared exocyclic decorations (e.g. the VHL 4-hydroxyl) that a
    Murcko framework would strip. Returns (smiles, rings, heavy) or None.

    Rings are matched whole (completeRingsOnly) so the fragment is always a valid,
    kekulisable SMILES; a too-small or ring-less common core is rejected."""
    try:
        from rdkit import Chem
        from rdkit.Chem import rdFMCS
    except Exception:                                   # noqa: BLE001
        return None
    mols = [m for m in mols if m is not None]
    if len(mols) < 2:
        return None
    try:
        res = rdFMCS.FindMCS(mols, timeout=10, ringMatchesRingOnly=True,
                             completeRingsOnly=True,
                             atomCompare=rdFMCS.AtomCompare.CompareElements,
                             bondCompare=rdFMCS.BondCompare.CompareOrder)
    except Exception:                                   # noqa: BLE001
        return None
    if res is None or res.canceled or not res.smartsString or res.numAtoms < _MIN_HEAVY:
        return None
    patt = Chem.MolFromSmarts(res.smartsString)
    if patt is None:
        return None
    exemplar = mols[0]
    match = exemplar.GetSubstructMatch(patt)
    if not match:
        return None
    try:
        smi = Chem.MolFragmentToSmiles(exemplar, atomsToUse=list(match))
    except Exception:                                   # noqa: BLE001
        return None
    frag = Chem.MolFromSmiles(smi)
    if frag is None:
        return None
    frag_rings, frag_heavy = _rings_heavy(frag)
    # When the series is so tight that the MCS is nearly the whole ligand, the
    # core would only re-find the series' own patents -- reduce it to its Bemis-
    # Murcko ring framework (the recurring ring system a degrader would keep,
    # dropping the variable exit-vector arm). But when the MCS is already a proper
    # sub-core, keep it as-is: that preserves ACYCLIC recognition pharmacophores
    # (e.g. KLHDC2's C-terminal diglycine-degron mimic) that a ring-only framework
    # would discard. "Nearly whole" = the MCS covers most of the exemplar.
    exemplar_heavy = exemplar.GetNumHeavyAtoms() or 1
    if frag_heavy >= 0.8 * exemplar_heavy or frag_heavy > 30:
        reduced = _murcko(Chem.MolToSmiles(frag))
        if reduced and reduced[1] >= _MIN_RINGS and reduced[2] >= _MIN_HEAVY:
            return reduced
    if frag_rings < _MIN_RINGS or frag_heavy < _MIN_HEAVY:
        return None
    return Chem.MolToSmiles(frag), frag_rings, frag_heavy


def _is_direct_binder(c, lig_key: str) -> bool:
    """A compound measured against the ligase ITSELF (a ligand/binder of it), not
    one carrying the ligase's warhead to degrade another protein."""
    return (getattr(c, "ligase", "") == lig_key
            and getattr(c, "smiles", "")
            and getattr(c, "source", "") in ("chembl", "bindingdb", "pdb")
            and not getattr(c, "target", ""))          # target set => handle/POI pull


def derive_cores(compounds, lig_key: str, *, min_pchembl: float = 6.0,
                 min_support: int = 2, max_cores: int = 6) -> list[dict]:
    """Provisional warhead cores for ``lig_key``, derived from its confirmed
    direct binders in ``compounds``. Returns dicts with keys ``smiles`` (the
    scaffold substructure to search), ``support`` (how many binders share it),
    ``provenance`` ('pdb-cocrystal' | 'auto-murcko') and ``exemplar``.

    Two routes:
      * cluster the potent measured binders (pChEMBL >= ``min_pchembl`` when
        known) by chemotype and take the MCS of each cluster of >= ``min_support``
        members -- one consensus core per chemotype, provenance 'auto-mcs';
      * each PDB co-crystal ligand's Murcko framework on its own (ground-truth
        binding), provenance 'pdb-cocrystal'.
    Ranked PDB-first, then by support. Deduplicated by core SMILES."""
    try:
        from rdkit import Chem
    except Exception:                                   # noqa: BLE001
        return []
    measured, pdb = [], []
    for c in compounds:
        if not _is_direct_binder(c, lig_key):
            continue
        if c.source == "pdb":
            pdb.append(c)
        else:
            pc = getattr(c, "pchembl", None)
            if pc is not None and pc < min_pchembl:
                continue                                # too weak to seed from
            measured.append(c)

    cores: list[dict] = []
    seen: set[str] = set()

    # ground-truth co-crystals first, each as its own framework
    for c in pdb:
        m = _murcko(c.smiles)
        if not m:
            continue
        smi, rings, heavy = m
        if rings < _MIN_RINGS or heavy < _MIN_HEAVY or smi in seen:
            continue
        seen.add(smi)
        cores.append({"smiles": smi, "support": 1, "provenance": "pdb-cocrystal",
                      "exemplar": c.chembl_id or c.name or "PDB"})

    # one consensus core per chemotype cluster of the measured series
    mols = [Chem.MolFromSmiles(c.smiles) for c in measured]
    keep = [k for k in range(len(mols)) if mols[k] is not None]
    if len(keep) >= min_support:
        mols_ok = [mols[k] for k in keep]
        comps_ok = [measured[k] for k in keep]
        for cl in _cluster(mols_ok):
            if len(cl) < min_support:
                continue                                # singletons are not a series
            m = _mcs_core([mols_ok[j] for j in cl])
            if not m or m[0] in seen:
                continue
            smi = m[0]
            seen.add(smi)
            cores.append({"smiles": smi, "support": len(cl), "provenance": "auto-mcs",
                          "exemplar": comps_ok[cl[0]].chembl_id or comps_ok[cl[0]].name or ""})

    cores.sort(key=lambda d: (d["provenance"] != "pdb-cocrystal", -d["support"]))
    if cores:
        log.info("derived %d provisional warhead core(s) for %s", len(cores), lig_key)
    return cores[:max_cores]
