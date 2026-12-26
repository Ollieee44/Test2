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


# Structural SMARTS for the dominant E3 handles, to recognise a molecule that
# *contains* a known recruiter warhead (i.e. it is a PROTAC/conjugate built on
# that handle, not a fresh ligand). Detectors are TIERED by how much they assume:
#   canonical    the handle exactly as first published (VH032, thalidomide, ...)
#   generalized  the minimal conserved E3-contact pharmacophore, so later-
#                generation analogues of the same warhead still match.
# This tiering is deliberate: keying only on the canonical ligand silently misses
# novel-but-real warheads. The classic VHL ligand is a 4-hydroxyproline-2-
# *carboxamide* (2 H-bond donors), but newer VHL engagers replace the C2
# carboxamide with a C2 heteroaryl and keep only the hydroxyl (1 HBD) — the
# generalized "N-acyl-4-hydroxypyrrolidine" core catches both. Its ring carbons are
# [CX4] (not [CH]) so a 4-substituted carbinol (e.g. the 4-hydroxy-4-methyl
# pyrrolidine of some recent VHL ligands) still matches. The C2 substituent is
# constrained to an AROMATIC carbon (the newer C2-heteroaryl warheads) or a
# carboxAMIDE carbon (the classic C2-carboxamide) -- never a bare carboxylic
# acid / ester / ketone. That one constraint is what keeps the pattern from
# flagging an ordinary 4-hydroxyproline *residue*: a collagen-type Hyp peptide or
# a capped Hyp building block has an N-acyl 4-hydroxyproline too, but its C2 is a
# peptide/ester carboxyl, so it no longer matches. Likewise newer cereblon
# binders attach through the glutarimide *nitrogen* rather than C3.
# Each entry: (display name, E3 ligase key recruited, SMARTS, tier).
_HANDLE_DEFS = [
    ("VHL (hydroxyproline-2-carboxamide)", "VHL",
     "[OX2H]C1C[CH](N(C1)C=O)C(=O)N", "canonical"),
    ("VHL (4-hydroxypyrrolidine core)", "VHL",
     "[OX2H][CX4]1C[CX4]([$([c]),$([CX3](=[OX1])[NX3])])N([CX3]=[OX1])C1", "generalized"),
    ("cereblon (phthalimide-glutarimide)", "CRBN",
     "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1", "canonical"),
    ("cereblon (isoindolinone-glutarimide)", "CRBN",
     "O=C1CCC(N2Cc3ccccc3C2=O)C(=O)N1", "canonical"),
    ("cereblon (N-linked glutarimide)", "CRBN",
     "O=C1CCCC(=O)N1[!#1]", "generalized"),
    ("cereblon (C3-substituted glutarimide)", "CRBN",
     "O=C1CCC([!#1])C(=O)N1", "generalized"),
    # Newer CRBN binders replace the glutarimide with an N-aryl DIHYDROURACIL
    # (tetrahydropyrimidine-2,4-dione) -- a more metabolically stable imide that
    # keeps the cereblon-contact N-H donor. N1 carries the aryl/alkyl tether, the
    # C5-C6 edge is saturated (vs unsaturated uracil). Seen on recent STAT6
    # degrader examples.
    ("cereblon (aryl-dihydrouracil)", "CRBN",
     "[#6]N1C(=O)NC(=O)CC1", "generalized"),
    # --- IAP (cIAP1 / XIAP) SMAC-mimetics -------------------------------------
    # The conserved IAP-binding pharmacophore is the AVPI N-terminus mimic: an
    # N-methyl-alanine capping an amide onto a proline/pyrrolidine-2-carboxamide
    # (LCL161, birinapant monomer, SNIPER recruiters). Keyed on that dipeptide
    # mimic, which does not occur in the CRBN/VHL/MDM2 cores.
    ("IAP SMAC-mimetic (N-methylalanyl-pyrrolidine)", "IAP",
     "[CH3][NX3;H1][CX4;H1]([CH3])C(=O)[NX3;H1][CX4;H1]C(=O)[NX3]1[CH2][CH2][CH2][CX4;H1]1",
     "generalized"),
    # --- MDM2 (p53-MDM2) antagonists ------------------------------------------
    # Two established recruiter chemotypes. (1) The cis-4,5-diaryl-2-imidazoline
    # (nutlin / RG7112), N1 acylated as the exit vector. (2) The pyrrolidine
    # spiro-oxindole (idasanutlin/RG7388, milademetan): the oxindole C3 is a spiro
    # quaternary centre (R2) -- which a plain, non-spiro oxindole is not.
    ("MDM2 (cis-4,5-diaryl-2-imidazoline)", "MDM2",
     "[c]C1=N[CX4;H1]([c])[CX4;H1]([c])N1[CX3]=[OX1]", "canonical"),
    ("MDM2 (pyrrolidine spiro-oxindole)", "MDM2",
     "[CX4;R2]1C(=O)Nc2ccccc21", "generalized"),
]
_HANDLE_SMARTS = None


def _handle_smarts():
    global _HANDLE_SMARTS
    if _HANDLE_SMARTS is None and HAVE_RDKIT:
        _HANDLE_SMARTS = []
        for name, e3, smt, tier in _HANDLE_DEFS:
            m = Chem.MolFromSmarts(smt)
            if m is not None:
                _HANDLE_SMARTS.append((name, e3, m, tier))
    return _HANDLE_SMARTS or []


def recruiter_detail(smiles: str) -> tuple[str, str, str]:
    """(E3 key, tier, handle name) of the recruiter warhead contained in the
    molecule, or ('', '', '') if none is recognised. The tier ('canonical' /
    'generalized') lets callers treat a generalized-only match as a flag for
    manual confirmation rather than a certainty."""
    if not (HAVE_RDKIT and smiles):
        return ("", "", "")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ("", "", "")
    for name, e3, pat, tier in _handle_smarts():
        if m.HasSubstructMatch(pat):
            return (e3, tier, name)
    return ("", "", "")


def _first_handle_match(m):
    """(handle name, E3, tier, matched-atom tuple) of the first recognised
    recruiter warhead in an RDKit mol, or None."""
    for name, e3, pat, tier in _handle_smarts():
        hit = m.GetSubstructMatch(pat)
        if hit:
            return name, e3, tier, pat, hit
    return None


def _linker_length(rest, dummy_idx):
    """Acyclic bond count from a fragment's attachment point (a dummy atom left by
    the warhead cut) to the nearest ring atom of that fragment -- i.e. how long the
    linker is before the target-ligand scaffold begins. None if the fragment has no
    ring or no attachment dummy."""
    ri = rest.GetRingInfo()
    ring_atoms = {a for ring in ri.AtomRings() for a in ring}
    if not ring_atoms or dummy_idx is None:
        return None
    best = None
    for ra in ring_atoms:
        try:
            path = Chem.GetShortestPath(rest, dummy_idx, ra)
        except Exception:  # noqa: BLE001
            continue
        if not path:
            continue
        # count bonds between the dummy and the first ring atom reached, excluding
        # the ring atom itself and the dummy marker
        acyclic = [a for a in path if a not in ring_atoms and a != dummy_idx]
        length = len(acyclic) + 1  # bonds = intermediate atoms + the bond into the ring
        if best is None or length < best:
            best = length
    return best


def decompose(smiles: str) -> dict:
    """Split a degrader into its E3 **warhead** and the **rest** (linker +
    target-ligand), cutting the single acyclic bond that detaches the recognised
    recruiter warhead while leaving it chemically intact.

    Returns ``{}`` when no recruiter warhead is found or the molecule is a bare
    warhead (nothing to split). Otherwise:
      warhead        SMILES of the warhead fragment (``*`` marks the cut point)
      rest           SMILES of the linker + target-ligand fragment
      warhead_e3     E3 ligase the warhead recruits (VHL / CRBN ...)
      warhead_tier   canonical / generalized (how much the match assumes)
      linker_length  acyclic bonds from the cut to the rest's first ring, or None
      n_rest_atoms   heavy atoms on the rest (target-side) fragment

    This is a 2-way split (warhead vs. everything else), not a perfect 3-way
    warhead/linker/target parse: isolating the target ligand from the linker needs
    a second recognised binding head, which we don't assume. The linker length is
    measured from the warhead to where the target scaffold's ring system starts.
    """
    if not (HAVE_RDKIT and smiles):
        return {}
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return {}
    found = _first_handle_match(m)
    if not found:
        return {}
    name, e3, tier, pat, hit = found
    W = set(hit)
    # candidate cut bonds: single, acyclic, exactly one endpoint inside the warhead
    cands = [b.GetIdx() for b in m.GetBonds()
             if b.GetBondType() == Chem.BondType.SINGLE and not b.IsInRing()
             and ((b.GetBeginAtomIdx() in W) ^ (b.GetEndAtomIdx() in W))]
    best = None
    for bidx in cands:
        try:
            fr = Chem.FragmentOnBonds(m, [bidx], addDummies=True)
            frags = Chem.GetMolFrags(fr, asMols=True, sanitizeFrags=True)
        except Exception:  # noqa: BLE001
            continue
        if len(frags) != 2:
            continue
        wh = [f for f in frags if f.HasSubstructMatch(pat)]
        rest = [f for f in frags if not f.HasSubstructMatch(pat)]
        if len(wh) != 1 or len(rest) != 1:
            continue                      # cut must leave the warhead whole and alone
        rsize = sum(1 for a in rest[0].GetAtoms() if a.GetAtomicNum() > 0)
        if best is None or rsize > best[0]:
            best = (rsize, wh[0], rest[0])
    if best is None:
        return {}                         # warhead present but no clean linker cut
    rsize, wh_mol, rest_mol = best
    dummy = next((a.GetIdx() for a in rest_mol.GetAtoms() if a.GetAtomicNum() == 0), None)
    return {"warhead": Chem.MolToSmiles(wh_mol), "rest": Chem.MolToSmiles(rest_mol),
            "warhead_e3": e3, "warhead_tier": tier,
            "linker_length": _linker_length(rest_mol, dummy), "n_rest_atoms": rsize}


# ---- three-region map: E3 warhead / linker / POI ligand (for highlighting) ----

def _component(mol, seed, blocked_bonds):
    """Atom indices reachable from ``seed`` without crossing any bond in
    ``blocked_bonds`` (a set of bond indices)."""
    seen = set(seed)
    stack = list(seed)
    while stack:
        a = stack.pop()
        for b in mol.GetAtomWithIdx(a).GetBonds():
            if b.GetIdx() in blocked_bonds:
                continue
            o = b.GetOtherAtomIdx(a)
            if o not in seen:
                seen.add(o)
                stack.append(o)
    return seen


def _components_of(mol, atoms):
    """Connected components of the induced subgraph on ``atoms`` (as a set of sets)."""
    remaining = set(atoms)
    comps = []
    while remaining:
        seed = next(iter(remaining))
        stack, comp = [seed], set()
        while stack:
            a = stack.pop()
            if a in comp or a not in remaining:
                continue
            comp.add(a)
            for nb in mol.GetAtomWithIdx(a).GetNeighbors():
                if nb.GetIdx() in remaining and nb.GetIdx() not in comp:
                    stack.append(nb.GetIdx())
        remaining -= comp
        comps.append(comp)
    return comps


def _ring_systems(mol):
    """List of fused-ring atom-index sets (rings sharing an atom are merged)."""
    systems = []
    for ring in mol.GetRingInfo().AtomRings():
        s = set(ring)
        hit = [x for x in systems if x & s]
        if hit:
            hit[0] |= s
            for extra in hit[1:]:
                hit[0] |= extra
                systems.remove(extra)
        else:
            systems.append(s)
    return systems


def _fragment_mol(mol, atoms):
    """A sanitised RDKit mol for a subset of ``mol``'s atoms, built by deleting the
    rest so real bond orders survive (open valences cap with implicit H). This
    round-trips fused heteroaromatics that an aromatic fragment SMILES cannot --
    MolFragmentToSmiles can emit a ring that no longer kekulises once a cut strips
    an exocyclic substituent. Returns None if even this cannot be sanitised."""
    keep = set(atoms)
    # kekulize first (explicit single/double bonds, aromatic flags cleared) so that
    # stripping an exocyclic substituent off an aromatic ring leaves unambiguous
    # bond orders -- otherwise a fused heteroaromatic (e.g. a pyrazolopyridine whose
    # N-H placement depended on the cut atom) fails to re-kekulize.
    kek = Chem.Mol(mol)
    try:
        Chem.Kekulize(kek, clearAromaticFlags=True)
    except Exception:                                   # noqa: BLE001
        pass
    rw = Chem.RWMol(kek)
    for idx in sorted((a.GetIdx() for a in kek.GetAtoms() if a.GetIdx() not in keep),
                      reverse=True):
        rw.RemoveAtom(idx)
    sub = rw.GetMol()
    try:
        sub.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(sub)
    except Exception:                                   # noqa: BLE001
        return None
    return sub


def _region_props(mol, atoms):
    """MW / cLogP / HBD / HBA / TPSA / heavy-atom count + fragment SMILES for a
    subset of atoms (open valences are capped with implicit H)."""
    if not atoms:
        return {}
    sub = _fragment_mol(mol, atoms)
    frag = Chem.MolToSmiles(sub) if sub is not None else ""
    p = from_smiles(frag) if frag else Props()
    return {"smiles": frag, "mw": p.mw, "logp": p.logp, "hbd": p.hbd,
            "hba": p.hba, "tpsa": p.tpsa, "heavy": len(atoms)}


def _aromatic_ring_systems(mol, atoms):
    """Fused-ring systems within ``atoms`` whose every atom is aromatic."""
    return [s for s in _ring_systems(mol)
            if s <= atoms and all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in s)]


def _shortest_path(mol, a, b):
    """Atoms on the shortest path a..b. RDKit raises if a == b, so handle it."""
    if a == b:
        return (a,)
    return Chem.GetShortestPath(mol, a, b)


def _split_linker_poi(mol, rest_atoms, a_rest, warhead_cut):
    """Within the linker+POI remainder, isolate the POI ligand as the terminal
    aromatic pharmacophore FARTHEST from the warhead, and the linker as the bridge
    back to it. Anchoring on the farthest aromatic *cluster* (not the single largest
    ring system) keeps the POI whole whether its rings are fused into one system or
    merely linked -- so a sulfoximine-aniline-pyrimidine-azole head stays together
    instead of collapsing to its one biggest ring. Returns (linker_atoms, poi_atoms).
    """
    arom = _aromatic_ring_systems(mol, rest_atoms)
    if not arom:
        return set(rest_atoms), set()               # nothing aromatic to call a ligand
    arom_all = set().union(*arom)
    aliph_ring = set().union(*[s for s in _ring_systems(mol)
                               if s <= rest_atoms]) - arom_all

    def _mindist(aset):
        best = 10 ** 9
        for x in aset:
            p = _shortest_path(mol, a_rest, x)
            if p:
                best = min(best, len(p) - 1)
        return best

    # POI anchor: the aromatic system whose nearest atom is farthest from the
    # warhead attachment -- the molecular terminus opposite the warhead.
    anchor = max(arom, key=_mindist)
    # grow the pharmacophore: add any aromatic system reachable from the cluster
    # through a short (<=2 non-ring-atom) bridge that does not cross an aliphatic
    # spacer ring, so a multi-ring POI head is pulled in whole.
    cluster = set(anchor)
    pool = [s for s in arom if s is not anchor]
    grew = True
    while grew:
        grew = False
        for s in list(pool):
            ok = False
            for ca in cluster:
                for sa in s:
                    p = _shortest_path(mol, ca, sa)
                    mids = p[1:-1] if p else None
                    if mids is not None and len(mids) <= 2 \
                            and not any(x in aliph_ring or x in cluster for x in mids):
                        ok = True
                        break
                if ok:
                    break
            if ok:
                cluster |= set(s)
                pool.remove(s)
                grew = True
    # exit bond: the LAST bond on the path from the anchor toward the warhead that
    # leaves the aromatic cluster -- i.e. where the path quits the pharmacophore for
    # good. (The cluster can be non-contiguous, e.g. two aromatic rings bridged by an
    # aniline N-H, so the path dips out and back in; only the final exit is the real
    # linker attachment.) Cutting it sends the whole acyclic connector -- the
    # methylene(s) joining the ring to the spacer -- to the linker, while terminal
    # decorations on the ring (sulfoximine, F, methyl) and the inter-ring bridges
    # stay in the POI because the flood from the cluster still reaches them.
    exit_bond = None
    path = _shortest_path(mol, next(iter(anchor)), a_rest)
    for i in range(len(path) - 1):
        if path[i] in cluster and path[i + 1] not in cluster:
            bd = mol.GetBondBetweenAtoms(path[i], path[i + 1])
            if bd is not None:
                exit_bond = bd.GetIdx()              # keep the last such transition
    if exit_bond is None:
        return set(), set(rest_atoms)                # warhead sits on the POI, no linker
    poi = _component(mol, cluster, {warhead_cut, exit_bond}) & rest_atoms
    return (rest_atoms - poi), poi


def _grow_warhead_cap(mol, warhead, a_rest, poi_atoms):
    """Extend the warhead across its conserved acyl CAP (the VHL tert-leucine amide:
    N-acyl, alpha carbon, gem-dialkyl / tert carbon, amino-acyl) so the linker starts
    at the real spacer rather than inside the ligand. Walking out from the first
    linker atom, absorb cap-like atoms -- carbonyls, amide N's, quaternary/gem-dialkyl
    carbons, terminal methyls and small terminal rings -- and stop at a thioether or
    ether oxygen, a ring that leads on to the POI, or a plain methylene chain, each of
    which marks the start of the linker. A plain CH2 and the VHL-ligand acetyl look
    alike until you see whether the branch continues to the POI, so the stop rules key
    on exactly that: terminal cap vs continuing spacer."""
    grown = set(warhead)
    poi = set(poi_atoms)
    stack = [a_rest]
    guard = 0
    while stack and guard < 200:
        guard += 1
        a = stack.pop()
        if a in grown or a in poi:
            continue
        atom = mol.GetAtomWithIdx(a)
        z = atom.GetAtomicNum()

        def _heavy(x):
            return [nb for nb in mol.GetAtomWithIdx(x).GetNeighbors() if nb.GetAtomicNum() > 1]

        if z in (8, 16, 15):
            # a junction thioether / ether that attaches the spacer to the ligand: the
            # heteroatom is the ligand's attachment atom, so take it into the warhead
            # but go no further -- the spacer carbon on its far side stays linker.
            grown.add(a)
            continue
        if atom.IsInRing():
            sysset = next((s for s in _ring_systems(mol) if a in s), {a})
            if sysset & poi:
                continue
            ext = {nb.GetIdx() for r in sysset
                   for nb in mol.GetAtomWithIdx(r).GetNeighbors() if nb.GetIdx() not in sysset}
            ring_bonds = {b.GetIdx() for r in sysset for b in mol.GetAtomWithIdx(r).GetBonds()
                          if b.GetOtherAtomIdx(r) in ext}
            # an external branch is "onward" only if it really reaches the POI; a
            # terminal decoration (a nitrile, methyl, halogen) does not, however many
            # heavy atoms it has -- so the old len(heavy)>1 test wrongly read a nitrile
            # as a continuing spacer.
            onward = [x for x in ext if x not in grown and (_component(mol, {x}, ring_bonds) & poi)]
            allarom = all(mol.GetAtomWithIdx(r).GetIsAromatic() for r in sysset)
            # a small terminal cap ring (cyclopropyl, the acyl cap's ring) just caps;
            # a small all-aromatic ring with a SINGLE onward branch is the VHL ligand's
            # P1 benzyl -- keep it (and its decorations) in the warhead and let the
            # linker start at that one onward attachment (an aryl ether, say). An
            # aliphatic ring that leads onward is a genuine spacer -> stays linker.
            cap_ring = len(sysset) <= 6 and not onward
            p1_ring = allarom and len(sysset) <= 10 and len(onward) == 1
            if not (cap_ring or p1_ring):
                continue
            grown |= sysset
            for x in ext:                                    # terminal decorations only
                if x not in grown and x not in onward:
                    grown |= (_component(mol, {x}, ring_bonds) - poi)
            continue
        nbrs = _heavy(a)
        has_dbl_o = any(b.GetBondTypeAsDouble() == 2 and
                        mol.GetAtomWithIdx(b.GetOtherAtomIdx(a)).GetAtomicNum() == 8
                        for b in atom.GetBonds())
        n_methyl = sum(1 for nb in nbrs if nb.GetAtomicNum() == 6 and len(_heavy(nb.GetIdx())) == 1)
        # the VHL ligand's benzylamine tether: a methylene (or methine) between the
        # already-absorbed 2-carboxamide and the P1 aromatic. Absorb it so the growth
        # reaches that ring -- the ring rule above then keeps the P1 aryl in the
        # warhead and starts the linker at its aryl ether -- instead of stopping at a
        # plain -CH2- the way an un-branched benzyl would. (An alpha-methyl benzyl is
        # already caught as "branched"; a plain benzyl is not, which is the gap.)
        benzylic = (z == 6 and any(nb.GetIdx() in grown for nb in atom.GetNeighbors())
                    and any(nb.GetIsAromatic() for nb in atom.GetNeighbors()))
        # cap-like: amide N, carbonyl C, a terminal atom, or a branched/gem-dialkyl C.
        # a plain chain carbon (two heavy neighbours, not branched) is spacer -> stop.
        is_cap = (z == 7 or has_dbl_o or len(nbrs) == 1
                  or (z == 6 and (len(nbrs) >= 3 or n_methyl >= 2)) or benzylic)
        if not is_cap:
            continue
        grown.add(a)
        stack.extend(nb.GetIdx() for nb in atom.GetNeighbors())
    return grown


def _grow_imide_aryl(mol, warhead, a_rest, poi_atoms):
    """Newer 'aryl/phenyl-glutarimide' cereblon binders put an aromatic ring directly
    on the imide where classic phthalimides carry a fused benzo (e.g. CFT8634). Absorb
    that single ring plus its terminal decorations into the warhead so the cereblon
    ligand is whole and the linker starts at the ring's onward bond.

    Fires only when the first linker atom IS an aromatic ring atom bonded to the imide
    core (optionally across one bridging N/O) AND that ring has exactly one onward
    branch toward the POI -- so a fused-benzo phthalimide (whose exit atom is not such
    an aryl) and a central linker ring are both left untouched, and the warhead never
    grows into the linker."""
    grown = set(warhead)
    poi = set(poi_atoms)
    atom = mol.GetAtomWithIdx(a_rest)
    start, bridge = a_rest, []
    if not atom.GetIsAromatic():
        heavy = [nb for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1]
        cand = [nb.GetIdx() for nb in atom.GetNeighbors()
                if nb.GetIsAromatic() and nb.GetIdx() not in grown]
        if len(heavy) <= 2 and len(cand) == 1:        # a lone NH / O bridge to the aryl
            bridge, start = [a_rest], cand[0]
        else:
            return grown
    sysset = next((s for s in _ring_systems(mol) if start in s), None)
    if (sysset is None or (sysset & poi) or len(sysset) > 10
            or not all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in sysset)):
        return grown
    ext = {nb.GetIdx() for r in sysset
           for nb in mol.GetAtomWithIdx(r).GetNeighbors() if nb.GetIdx() not in sysset}
    ring_bonds = {b.GetIdx() for r in sysset for b in mol.GetAtomWithIdx(r).GetBonds()
                  if b.GetOtherAtomIdx(r) in ext}
    onward = [x for x in ext if x not in grown and x not in bridge
              and (_component(mol, {x}, ring_bonds) & poi)]
    if len(onward) != 1:                              # not a terminal binder aryl
        return grown
    grown |= set(bridge) | sysset
    for x in ext:                                     # terminal decorations only
        if x not in grown and x not in onward:
            grown |= (_component(mol, {x}, ring_bonds) - poi)
    return grown


def decompose_regions(smiles: str) -> dict:
    """Partition a degrader's atoms into three regions for highlighting and
    per-region profiling: the **E3 warhead** (confident, from the recruiter SMARTS),
    the **linker** (the bridge, spacer rings included), and the **POI ligand** (the
    target-binding scaffold at the far end).

    Returns ``{}`` when no recruiter warhead is found. Otherwise a dict with a
    ``warhead`` region always present and ``linker`` / ``poi`` present when they
    exist, each carrying 0-indexed ``atoms`` (into ``Chem.MolFromSmiles(smiles)``),
    a fragment ``smiles`` and MW/cLogP/HBD/HBA/TPSA/heavy. The warhead split is
    reliable; the linker↔POI boundary is a heuristic (the POI is taken to be the
    largest ring system in the remainder, the linker everything between it and the
    warhead), so treat those two as indicative rather than exact.
    """
    if not (HAVE_RDKIT and smiles):
        return {}
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return {}
    found = _first_handle_match(m)
    if not found:
        return {}
    name, e3, tier, pat, hit = found
    W = set(hit)
    n = m.GetNumAtoms()
    allatoms = set(range(n))
    # complete any ring the warhead only partially covers, so the warhead is a
    # whole chemical unit and its boundary to the linker is a real acyclic bond
    # (not a ring bond, which no bridge search would ever cut).
    rings = [set(r) for r in m.GetRingInfo().AtomRings()]
    changed = True
    while changed:
        changed = False
        for rs in rings:
            if (rs & W) and not (rs <= W):
                W |= rs
                changed = True
    # warhead↔linker cut: the bridge bond (single, acyclic, one end in the warhead
    # core) whose removal peels off the largest remainder -- the warhead's distal
    # attachment to the linker.
    best = None
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        if not ((b.GetBeginAtomIdx() in W) ^ (b.GetEndAtomIdx() in W)):
            continue
        wside = _component(m, W, {b.GetIdx()})
        rest = allatoms - wside
        if not rest:
            continue                                    # not a bridge
        a_rest = b.GetEndAtomIdx() if b.GetBeginAtomIdx() in wside else b.GetBeginAtomIdx()
        if best is None or len(rest) > len(best[1]):
            best = (wside, rest, a_rest, b.GetIdx())
    if best is None:
        warhead_atoms = _component(m, W, set())         # whole molecule is the warhead
        out = {"warhead": {**_region_props(m, warhead_atoms), "atoms": sorted(warhead_atoms),
                           "e3": e3, "tier": tier}}
        return out
    warhead_atoms, rest_atoms, a_rest, cut = best
    # split the remainder into linker (the bridge back to the warhead) and POI (the
    # terminal aromatic ligand farthest from the warhead).
    linker_atoms, poi_atoms = _split_linker_poi(m, rest_atoms, a_rest, cut)
    # VHL ligands carry a conserved N-acyl tert-leucine cap between the hydroxyproline
    # ring and the linker attachment; extend the warhead across it so the linker begins
    # at the spacer, not mid-ligand. CRBN imides are self-contained, so anything past
    # them is linker and no cap growth is applied.
    if e3 == "VHL":
        warhead_atoms = _grow_warhead_cap(m, warhead_atoms, a_rest, poi_atoms)
        linker_atoms = allatoms - warhead_atoms - poi_atoms
    elif e3 == "CRBN":
        # newer phenyl/aryl-glutarimide cereblon binders carry the pocket aryl as a
        # separate ring on the imide (not a fused benzo); take it into the warhead so
        # the linker starts past it. Self-contained phthalimides are unchanged.
        grown = _grow_imide_aryl(m, warhead_atoms, a_rest, poi_atoms)
        if grown != warhead_atoms:
            warhead_atoms = grown
            linker_atoms = allatoms - warhead_atoms - poi_atoms
    # the linker must be the single connected spacer between warhead and POI; a stray
    # island (e.g. a nitrile/cyclopropane cap left behind by the cap growth) is merged
    # back into the region it actually hangs off -- the warhead unless it only touches
    # the POI -- so no region is a disconnected mixture.
    if linker_atoms:
        for comp in _components_of(m, linker_atoms):
            touches_w = any(nb.GetIdx() in warhead_atoms
                            for a in comp for nb in m.GetAtomWithIdx(a).GetNeighbors())
            touches_p = any(nb.GetIdx() in poi_atoms
                            for a in comp for nb in m.GetAtomWithIdx(a).GetNeighbors())
            if touches_w and touches_p:
                continue                                # the real spacer
            if touches_w:
                warhead_atoms |= comp
            elif touches_p:
                poi_atoms |= comp
        linker_atoms = allatoms - warhead_atoms - poi_atoms
    out = {"warhead": {**_region_props(m, warhead_atoms), "atoms": sorted(warhead_atoms),
                       "e3": e3, "tier": tier}}
    if linker_atoms:
        lk = {**_region_props(m, linker_atoms), "atoms": sorted(linker_atoms)}
        lk["length"] = sum(1 for a in linker_atoms if not m.GetAtomWithIdx(a).IsInRing())
        out["linker"] = lk
    if poi_atoms:
        out["poi"] = {**_region_props(m, poi_atoms), "atoms": sorted(poi_atoms)}
    return out


def warhead_region(smiles: str) -> dict:
    """The confident **E3 warhead** region alone -- ``{"warhead": {...}}`` with its
    atoms, fragment SMILES, MW/cLogP/HBD/HBA/TPSA and the E3 key/tier -- or ``{}`` if
    no recruiter is found. This is the broadly reliable part of the decomposition:
    validated across unrelated degrader classes (VHL and CRBN), the highlighted
    warhead always contains the recruiter pharmacophore and never bleeds into the
    target ligand (worst case it is slightly under-inclusive). Prefer it over
    :func:`decompose_regions` wherever only the E3 portion must be trusted; the
    linker↔POI split there is a heuristic that does not generalise across patents."""
    reg = decompose_regions(smiles)
    return {"warhead": reg["warhead"]} if reg.get("warhead") else {}


def contained_handle(smiles: str) -> str:
    """Name of a known E3 recruiter warhead contained in the molecule, if any."""
    return recruiter_detail(smiles)[2]


_VHL_STEREO_TEMPLATES = None


def _vhl_stereo_templates():
    """Stereo-defined fragments for the conserved VHL ligand, matched as
    substructures to graft their configuration. '*' stands for any substituent, so
    one template covers the carboxamide and the 2-aryl (generalized) variants."""
    global _VHL_STEREO_TEMPLATES
    if _VHL_STEREO_TEMPLATES is None:
        _VHL_STEREO_TEMPLATES = []
        if HAVE_RDKIT:
            for s in ("O[C@@H]1C[C@@H](*)N(*)C1",       # (2S,4R)-4-hydroxyproline core
                      "O=C(*)[C@@H](N*)[CX4](*)(*)*"):   # (S)-tert-leucine alpha carbon
                                                          # (quaternary C: tert-butyl
                                                          # or a thioether-modified cap)
                t = Chem.MolFromSmarts(s)               # SMARTS: '*' matches any atom
                if t is not None:
                    _VHL_STEREO_TEMPLATES.append(t)
    return _VHL_STEREO_TEMPLATES


def _graft_template(mol, templ) -> bool:
    """Write ``templ``'s tetrahedral configuration onto the atoms of ``mol`` it
    matches, correcting each centre for the permutation between the template's
    neighbour order and the molecule's. Centres the molecule already defines are
    left untouched, so stereo recovered from a clean name is never overwritten."""
    match = mol.GetSubstructMatch(templ)
    if not match:
        return False
    cw, ccw = Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW
    did = False
    for tatom in templ.GetAtoms():
        ct = tatom.GetChiralTag()
        if ct not in (cw, ccw):
            continue
        matom = mol.GetAtomWithIdx(match[tatom.GetIdx()])
        if matom.GetChiralTag() in (cw, ccw):
            continue
        mapped = [match[n.GetIdx()] for n in tatom.GetNeighbors()]
        actual = [n.GetIdx() for n in matom.GetNeighbors()]
        if sorted(mapped) != sorted(actual):       # same neighbour set or skip
            continue
        perm = [actual.index(x) for x in mapped]
        inv = sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm))
                  if perm[i] > perm[j])
        tag = ct
        if inv % 2:
            tag = ccw if ct == cw else cw
        matom.SetChiralTag(tag)
        did = True
    return did


def graft_vhl_stereo(smiles: str) -> str:
    """Return ``smiles`` with the conserved VHL-ligand stereochemistry written onto
    the warhead -- (2S,4R)-4-hydroxyproline + (S)-tert-leucine, the configuration of
    VH032 and every VHL recruiter in this class. Reconstructions from OCR'd names are
    usually flat because the stereodescriptors are mangled, but the E3-ligand geometry
    is conserved and known, so it is grafted here rather than guessed. Target-side
    (POI / linker) centres are left exactly as the source gave them, never invented.
    Returns the input unchanged if RDKit is absent, the SMILES will not parse, the
    recruiter is not VHL, or no template matches."""
    if not (HAVE_RDKIT and smiles) or recruiter_e3(smiles) != "VHL":
        return smiles
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return smiles
    changed = False
    for t in _vhl_stereo_templates():
        changed = _graft_template(m, t) or changed
    if not changed:
        return smiles
    try:
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        return Chem.MolToSmiles(m)
    except Exception:                               # noqa: BLE001
        return smiles


def recruiter_e3(smiles: str) -> str:
    """E3 ligase key of a recruiter warhead contained in the molecule, e.g.
    'VHL' or 'CRBN', or '' if none is recognised. This is what lets a molecule
    whose primary target is something else still be surfaced as E3-relevant
    chemistry (it carries, say, a VHL warhead)."""
    return recruiter_detail(smiles)[0]


# ---- ionization state (the axis CNS MPO needs but RDKit descriptors don't give) ----
# A carboxylic acid / tetrazole / acyl-sulfonamide is anionic at pH 7.4; a basic
# aliphatic amine is cationic. Ionization dominates passive BBB permeability and is
# exactly what the 4-axis partial CNS MPO below cannot see, so it is reported
# alongside the score rather than folded into it.
_ACID_SMARTS = ["[CX3](=O)[OX2H1]", "[CX3](=O)[OX1-]",          # carboxylic acid / carboxylate
                "c1[nH]nnn1", "c1n[nH]nn1",                      # tetrazole
                "[SX4](=O)(=O)[NH1][CX3]=O"]                     # acyl sulfonamide
_BASE_SMARTS = ["[NX3;H2,H1,H0;!$(NC=O);!$(N=*);!$(N-C=[!#6;!#1]);"
                "!$(Nc);!$(NS(=O)=O);!$([N+]);!$(N-[OX1,OX2])]"]  # ionizable aliphatic amine
_ION_PATS = None


def _ion_pats():
    global _ION_PATS
    if _ION_PATS is None and HAVE_RDKIT:
        _ION_PATS = ([Chem.MolFromSmarts(s) for s in _ACID_SMARTS],
                     [Chem.MolFromSmarts(s) for s in _BASE_SMARTS])
    return _ION_PATS


def ionization(smiles: str) -> str:
    """Predominant ionization at physiological pH from substructure:
    'acid' (anionic), 'base' (cationic), 'zwitterion', 'neutral', or '' if
    unknown / no RDKit. Coarse — it detects the presence of an ionizable group,
    not a measured pKa."""
    pats = _ion_pats()
    if not pats or not smiles:
        return ""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ""
    acids, bases = pats
    has_acid = any(a is not None and m.HasSubstructMatch(a) for a in acids)
    has_base = any(b is not None and m.HasSubstructMatch(b) for b in bases)
    if has_acid and has_base:
        return "zwitterion"
    if has_acid:
        return "acid"
    if has_base:
        return "base"
    return "neutral"


def _ramp(x, good, bad):
    """CNS MPO desirability ramp: 1.0 at the 'good' edge, 0.0 past 'bad', linear
    between. Direction is inferred from which edge is larger."""
    if x is None:
        return None
    if good < bad:                                      # lower is better
        return 1.0 if x <= good else (0.0 if x >= bad else (bad - x) / (bad - good))
    return 1.0 if x >= good else (0.0 if x <= bad else (x - bad) / (good - bad))


def _tpsa_hump(t):
    if t is None:
        return None
    if t <= 20 or t >= 120:
        return 0.0
    if 40 <= t <= 90:
        return 1.0
    return (t - 20) / 20.0 if t < 40 else (120 - t) / 30.0


def cns_mpo(p: Props):
    """Partial Pfizer CNS MPO (Wager et al., ACS Chem Neurosci 2016), 0-4.

    Only 4 of the 6 axes are computable from structure here -- MW, cLogP, TPSA and
    HBD. The other two (cLogD7.4 and most-basic pKa) need a pKa model we don't
    have, so this is a 0-4 partial, NOT the usual 0-6 score; read it together with
    the reported ionization state (an acid or basic amine is where the missing
    axes bite). >=3.0 of 4 is encouraging."""
    axes = [_ramp(p.mw, 360, 500), _ramp(p.logp, 3, 5),
            _tpsa_hump(p.tpsa), _ramp(p.hbd, 0.5, 3.5)]
    vals = [v for v in axes if v is not None]
    return round(sum(vals), 2) if vals else None


def cns_verdict(score, ion: str) -> str:
    """One-word CNS-penetration potential from the partial MPO and ionization.
    An anionic (acid/zwitterion) molecule is downgraded regardless of score: a
    carboxylate at pH 7.4 is a core passive-permeability / efflux liability that
    the 4 computable axes flatter."""
    if score is None:
        return ""
    if ion in ("acid", "zwitterion"):
        return "unlikely (anionic)"
    if score >= 3.5:
        return "promising"
    if score >= 3.0:
        return "borderline"
    return "unlikely"


def oral_verdict(p: Props) -> str:
    """Coarse oral-absorption potential from Lipinski Ro5 + Veber. Degrader-sized
    matter (MW > ~700) is called out as beyond-Ro5 rather than scored, since it
    plays by different (often still orally dosed) rules."""
    mw, logp, hbd, hba, rotb, tpsa = p.mw, p.logp, p.hbd, p.hba, p.rotb, p.tpsa
    if mw is None or logp is None or hbd is None or hba is None:
        return ""
    if mw > 700:
        return "beyond-Ro5 (degrader space)"
    ro5v = (mw > 500) + (logp > 5) + (hbd > 5) + (hba > 10)
    veber = (rotb is None or rotb <= 10) and (tpsa is None or tpsa <= 140)
    if ro5v <= 1 and veber:
        return "oral-friendly"
    if ro5v <= 2:
        return "oral-borderline"
    return "oral-unlikely"


def developability(p: Props, smiles: str = "") -> dict:
    """Bundle the CNS / oral / ionization assessment for one compound."""
    ion = ionization(smiles)
    score = cns_mpo(p)
    return {"ionization": ion, "cns_mpo": score,
            "cns": cns_verdict(score, ion), "oral": oral_verdict(p)}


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
