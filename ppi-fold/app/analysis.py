"""Interface analysis for a two-chain protein complex.

Everything here works from a structure file (PDB / mmCIF) plus, optionally, a
predicted aligned error (PAE) matrix. pLDDT is read from the B-factor column,
which is where Boltz, Chai-1, ColabFold and AlphaFold all write it.

Metrics
-------
* Contacts / interface residues (heavy-atom distance cutoff)
* Hydrogen bonds (donor/acceptor heavy-atom distance heuristic, no angles)
* Salt bridges (Asp/Glu carboxylate O to Lys/Arg N)
* Steric clashes (inter-chain heavy atoms closer than 2.2 A)
* Buried surface area (Shrake-Rupley, computed only around the interface)
* pDockQ   - Bryant et al., Nat Commun 2022
* pDockQ2  - Zhu et al., Bioinformatics 2023
* ipSAE    - Dunbrack, bioRxiv 2025
* LIS      - Kim et al., bioRxiv 2024 (local interaction score)
* mean / min inter-chain PAE
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import gemmi
import numpy as np

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "SE": 1.90}
PROBE = 1.4

DONORS = {
    "*": {"N"},
    "ARG": {"NE", "NH1", "NH2"}, "ASN": {"ND2"}, "GLN": {"NE2"},
    "HIS": {"ND1", "NE2"}, "LYS": {"NZ"}, "SER": {"OG"}, "THR": {"OG1"},
    "TYR": {"OH"}, "TRP": {"NE1"}, "CYS": {"SG"},
}
ACCEPTORS = {
    "*": {"O", "OXT"},
    "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}, "ASN": {"OD1"},
    "GLN": {"OE1"}, "HIS": {"ND1", "NE2"}, "SER": {"OG"}, "THR": {"OG1"},
    "TYR": {"OH"}, "MET": {"SD"},
}
ANIONIC = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}
CATIONIC = {"LYS": {"NZ"}, "ARG": {"NE", "NH1", "NH2"}}

CONTACT_CUTOFF = 5.0   # heavy atom, for "contacts" and interface residues
DOCKQ_CUTOFF = 8.0     # CB-CB, as used by pDockQ / pDockQ2
HBOND_CUTOFF = 3.5
SALT_CUTOFF = 4.0
CLASH_CUTOFF = 2.2


def _is_donor(resname: str, atom: str) -> bool:
    if atom == "N" and resname == "PRO":
        return False
    return atom in DONORS["*"] or atom in DONORS.get(resname, ())


def _is_acceptor(resname: str, atom: str) -> bool:
    return atom in ACCEPTORS["*"] or atom in ACCEPTORS.get(resname, ())


@dataclass
class Residue:
    chain: str
    index: int            # 0-based position within the chain
    seqid: str            # author numbering incl. insertion code
    resname: str
    one: str
    plddt: float
    cb: np.ndarray        # CB (CA for Gly)
    atom_names: list = field(default_factory=list)
    atom_elems: list = field(default_factory=list)
    atom_xyz: np.ndarray | None = None

    def label(self) -> str:
        return f"{self.resname}{self.seqid}"


@dataclass
class Chain:
    name: str
    residues: list

    @property
    def sequence(self) -> str:
        return "".join(r.one for r in self.residues)


def load_structure(path: str) -> gemmi.Structure:
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_hydrogens()
    st.remove_ligands_and_waters()
    st.remove_empty_chains()
    return st


def polymer_chains(st: gemmi.Structure) -> list[str]:
    """Names of chains in the first model that contain amino-acid residues."""
    out = []
    for ch in st[0]:
        if any(gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()
               for r in ch):
            out.append(ch.name)
    return out


def extract_chain(st: gemmi.Structure, name: str, plddt_scale: float) -> Chain:
    model = st[0]
    ch = model.find_chain(name)
    if ch is None:
        raise ValueError(f"chain {name!r} not found in structure")
    residues = []
    for i, r in enumerate(ch):
        info = gemmi.find_tabulated_residue(r.name)
        if not (info and info.is_amino_acid()):
            continue
        atoms = [a for a in r if a.element.name != "H"]
        if not atoms:
            continue
        names = [a.name for a in atoms]
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms], dtype=float)
        cb_atom = "CA" if r.name == "GLY" else "CB"
        if cb_atom in names:
            cb = xyz[names.index(cb_atom)]
        elif "CA" in names:
            cb = xyz[names.index("CA")]
        else:
            cb = xyz.mean(axis=0)
        ca_b = [a.b_iso for a in atoms if a.name == "CA"]
        b = ca_b[0] if ca_b else float(np.mean([a.b_iso for a in atoms]))
        seqid = f"{r.seqid.num}{r.seqid.icode.strip()}"
        residues.append(Residue(
            chain=name, index=len(residues), seqid=seqid, resname=r.name,
            one=THREE_TO_ONE.get(r.name, "X"), plddt=float(b) * plddt_scale, cb=cb,
            atom_names=names, atom_elems=[a.element.name.upper() for a in atoms], atom_xyz=xyz,
        ))
    if not residues:
        raise ValueError(f"chain {name!r} has no amino-acid residues")
    return Chain(name, residues)


def _plddt_scale(st: gemmi.Structure, chains: list[str]) -> float:
    """B-factors may hold pLDDT as 0-1 (Chai, some Boltz) or 0-100."""
    vals = [a.b_iso for ch in st[0] if ch.name in chains for r in ch for a in r]
    if not vals:
        return 1.0
    return 100.0 if max(vals) <= 1.0 + 1e-6 else 1.0


def _flatten(chain: Chain):
    xyz = np.concatenate([r.atom_xyz for r in chain.residues])
    res_idx = np.concatenate([np.full(len(r.atom_names), k) for k, r in enumerate(chain.residues)])
    names = [n for r in chain.residues for n in r.atom_names]
    elems = [e for r in chain.residues for e in r.atom_elems]
    return xyz, res_idx, names, elems


# --------------------------------------------------------------------------- SASA
def _sphere(n: int = 96) -> np.ndarray:
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    theta = np.pi * (1 + 5 ** 0.5) * k
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


_SPHERE = _sphere()


def _sasa(query_xyz, query_r, env_xyz, env_r, self_index=None) -> np.ndarray:
    """SASA of each query atom given environment atoms (query atoms are part of env).

    self_index[k] is the position of query atom k inside env (to exclude itself).
    """
    out = np.zeros(len(query_xyz))
    if len(query_xyz) == 0:
        return out
    rq = query_r + PROBE
    re = env_r + PROBE
    max_re = re.max()
    for k in range(len(query_xyz)):
        c = query_xyz[k]
        d2 = np.sum((env_xyz - c) ** 2, axis=1)
        near = d2 < (rq[k] + max_re) ** 2
        if self_index is not None:
            near[self_index[k]] = False
        nb = env_xyz[near]
        nr = re[near]
        pts = c + _SPHERE * rq[k]
        if len(nb):
            dd = np.sum((pts[:, None, :] - nb[None, :, :]) ** 2, axis=2)
            exposed = np.all(dd >= nr[None, :] ** 2, axis=1)
            frac = exposed.mean()
        else:
            frac = 1.0
        out[k] = frac * 4 * math.pi * rq[k] ** 2
    return out


def buried_surface(a: Chain, b: Chain, ax, bx, a_el, b_el):
    """Per-atom buried SASA for both chains, computed only near the interface."""
    ra = np.array([VDW.get(e, 1.8) for e in a_el])
    rb = np.array([VDW.get(e, 1.8) for e in b_el])
    reach = 2 * (1.9 + PROBE) + 0.5

    def near_other(x, y):
        mask = np.zeros(len(x), bool)
        # chunk to keep memory bounded
        for s in range(0, len(x), 2048):
            d2 = np.sum((x[s:s + 2048, None, :] - y[None, :, :]) ** 2, axis=2)
            mask[s:s + 2048] = (d2 < reach ** 2).any(axis=1)
        return mask

    # Pre-filter with bounding boxes to avoid giant distance matrices
    lo = np.maximum(ax.min(0), bx.min(0)) - reach
    hi = np.minimum(ax.max(0), bx.max(0)) + reach
    a_box = np.all((ax >= lo) & (ax <= hi), axis=1)
    b_box = np.all((bx >= lo) & (bx <= hi), axis=1)
    qa = np.zeros(len(ax), bool)
    qb = np.zeros(len(bx), bool)
    if a_box.any() and b_box.any():
        qa[a_box] = near_other(ax[a_box], bx[b_box])
        qb[b_box] = near_other(bx[b_box], ax[a_box])

    both = np.concatenate([ax, bx])
    both_r = np.concatenate([ra, rb])
    ia = np.where(qa)[0]
    ib = np.where(qb)[0]
    a_free = _sasa(ax[ia], ra[ia], ax, ra, ia)
    a_cplx = _sasa(ax[ia], ra[ia], both, both_r, ia)
    b_free = _sasa(bx[ib], rb[ib], bx, rb, ib)
    b_cplx = _sasa(bx[ib], rb[ib], both, both_r, ib + len(ax))
    bsa_a = np.zeros(len(ax))
    bsa_b = np.zeros(len(bx))
    bsa_a[ia] = np.clip(a_free - a_cplx, 0, None)
    bsa_b[ib] = np.clip(b_free - b_cplx, 0, None)
    return bsa_a, bsa_b


# --------------------------------------------------------------------------- scores
def pdockq(plddt_if: np.ndarray, n_contacts: int) -> float:
    if n_contacts == 0 or len(plddt_if) == 0:
        return 0.0
    x = float(np.mean(plddt_if)) * math.log10(n_contacts)
    return 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018


def pdockq2(pairs, pae, plddt_a, plddt_b, off_b) -> dict:
    """pairs: list of (i, j) CB-CB contacts within 8 A (i in A, j in B)."""
    if pae is None or not pairs:
        return {"A": None, "B": None}
    d0 = 8.5
    out = {}
    for side in ("A", "B"):
        if side == "A":
            idx = sorted({i for i, _ in pairs})
            vals = [pae[i, off_b + j] for i, j in pairs]
            pl = plddt_a[idx]
        else:
            idx = sorted({j for _, j in pairs})
            vals = [pae[off_b + j, i] for i, j in pairs]
            pl = plddt_b[idx]
        vals = np.asarray(vals)
        x = float(np.mean(1 / (1 + (vals / d0) ** 2))) * float(np.mean(pl))
        out[side] = 1.31 / (1 + math.exp(-0.075 * (x - 84.733))) + 0.005
    return out


def _d0(n: float) -> float:
    n = max(n, 27.0)
    return max(1.0, 1.24 * (n - 15) ** (1 / 3) - 1.8)


def ipsae(pae: np.ndarray, na: int, nb: int, cutoff: float = 10.0) -> dict:
    def directional(block):
        best = 0.0
        best_i = None
        for i in range(block.shape[0]):
            row = block[i]
            valid = row < cutoff
            n = int(valid.sum())
            if n == 0:
                continue
            d0 = _d0(n)
            s = float(np.mean(1 / (1 + (row[valid] / d0) ** 2)))
            if s > best:
                best, best_i = s, i
        return best, best_i

    ab, ia = directional(pae[:na, na:na + nb])
    ba, ib = directional(pae[na:na + nb, :na])
    return {"A_to_B": ab, "B_to_A": ba, "ipsae": max(ab, ba)}


def lis(pae: np.ndarray, na: int, nb: int, cutoff: float = 12.0) -> float:
    vals = []
    for block in (pae[:na, na:na + nb], pae[na:na + nb, :na]):
        sel = block[block <= cutoff]
        vals.append(float(np.mean((cutoff - sel) / cutoff)) if sel.size else 0.0)
    return float(np.mean(vals))


# --------------------------------------------------------------------------- main
def analyse(structure_path: str, chain_a: str | None = None, chain_b: str | None = None,
            pae: np.ndarray | None = None, scores: dict | None = None,
            bfactor_is_plddt: bool = True) -> dict:
    st = load_structure(structure_path)
    chains = polymer_chains(st)
    if chain_a is None or chain_b is None:
        if len(chains) < 2:
            raise ValueError(f"need two protein chains, found {chains}")
        chain_a, chain_b = chain_a or chains[0], chain_b or [c for c in chains if c != (chain_a or chains[0])][0]
    if chain_a == chain_b:
        raise ValueError("chain A and chain B must be different chains")
    scale = _plddt_scale(st, [chain_a, chain_b])
    A = extract_chain(st, chain_a, scale)
    B = extract_chain(st, chain_b, scale)
    na, nb = len(A.residues), len(B.residues)
    warnings = []

    # PAE must be residue-indexed over A followed by B. If the matrix covers all
    # polymer chains in file order, slice out the A/B blocks.
    pae_ab = None
    if pae is not None:
        pae = np.asarray(pae, dtype=float)
        sizes = {c: len(extract_chain(st, c, scale).residues) for c in chains}
        offsets, o = {}, 0
        for c in chains:
            offsets[c] = o
            o += sizes[c]
        if pae.shape == (o, o):
            ia = np.arange(offsets[chain_a], offsets[chain_a] + na)
            ib = np.arange(offsets[chain_b], offsets[chain_b] + nb)
            idx = np.concatenate([ia, ib])
            pae_ab = pae[np.ix_(idx, idx)]
        else:
            warnings.append(f"PAE matrix is {pae.shape[0]}x{pae.shape[1]} but the structure has {o} "
                            "protein residues; PAE-based scores skipped.")

    ax, a_res, a_names, a_el = _flatten(A)
    bx, b_res, b_names, b_el = _flatten(B)
    a_cb = np.array([r.cb for r in A.residues])
    b_cb = np.array([r.cb for r in B.residues])
    cbd = np.sqrt(np.sum((a_cb[:, None, :] - b_cb[None, :, :]) ** 2, axis=2))

    # ---- atom-level contacts (only for residue pairs whose CBs are within 20 A)
    cand = np.argwhere(cbd < 20.0)
    a_starts = np.cumsum([0] + [len(r.atom_names) for r in A.residues])
    b_starts = np.cumsum([0] + [len(r.atom_names) for r in B.residues])
    contacts, hbonds, salts, clashes = [], [], [], []
    for i, j in cand:
        ra, rb = A.residues[i], B.residues[j]
        d = np.sqrt(np.sum((ra.atom_xyz[:, None, :] - rb.atom_xyz[None, :, :]) ** 2, axis=2))
        dmin = float(d.min())
        if dmin > CONTACT_CUTOFF:
            continue
        contacts.append({"a": int(i), "b": int(j), "min_dist": round(dmin, 2)})
        for p, q in np.argwhere(d <= HBOND_CUTOFF):
            an, bn = ra.atom_names[p], rb.atom_names[q]
            if (_is_donor(ra.resname, an) and _is_acceptor(rb.resname, bn)) or \
               (_is_acceptor(ra.resname, an) and _is_donor(rb.resname, bn)):
                hbonds.append({"a": int(i), "b": int(j), "atom_a": an, "atom_b": bn,
                               "dist": round(float(d[p, q]), 2)})
        best_salt = None
        for p, q in np.argwhere(d <= SALT_CUTOFF):
            an, bn = ra.atom_names[p], rb.atom_names[q]
            if (an in ANIONIC.get(ra.resname, ()) and bn in CATIONIC.get(rb.resname, ())) or \
               (an in CATIONIC.get(ra.resname, ()) and bn in ANIONIC.get(rb.resname, ())):
                if best_salt is None or d[p, q] < best_salt["dist"]:
                    best_salt = {"a": int(i), "b": int(j), "atom_a": an, "atom_b": bn,
                                 "dist": round(float(d[p, q]), 2)}
        if best_salt:
            salts.append(best_salt)
        for p, q in np.argwhere(d < CLASH_CUTOFF):
            clashes.append({"a": int(i), "b": int(j), "atom_a": ra.atom_names[p],
                            "atom_b": rb.atom_names[q], "dist": round(float(d[p, q]), 2)})

    # ---- buried surface area
    bsa_a_atom, bsa_b_atom = buried_surface(A, B, ax, bx, a_el, b_el)
    bsa_a = np.bincount(a_res, weights=bsa_a_atom, minlength=na)
    bsa_b = np.bincount(b_res, weights=bsa_b_atom, minlength=nb)

    plddt_a = np.array([r.plddt for r in A.residues])
    plddt_b = np.array([r.plddt for r in B.residues])
    if not bfactor_is_plddt:
        warnings.append("B-factors are treated as crystallographic B-factors, not pLDDT: "
                        "pLDDT-based scores (pDockQ, pDockQ2, interface pLDDT) are not reported.")

    # ---- pDockQ family (8 A CB-CB)
    dock_pairs = [tuple(map(int, p)) for p in np.argwhere(cbd <= DOCKQ_CUTOFF)]
    if_a = sorted({i for i, _ in dock_pairs})
    if_b = sorted({j for _, j in dock_pairs})
    plddt_if = np.concatenate([plddt_a[if_a], plddt_b[if_b]]) if dock_pairs else np.array([])

    metrics = {
        "n_residues_a": na, "n_residues_b": nb,
        "n_contacts": len(contacts),
        "n_interface_residues_a": len({c["a"] for c in contacts}),
        "n_interface_residues_b": len({c["b"] for c in contacts}),
        "n_hbonds": len(hbonds), "n_salt_bridges": len(salts), "n_clashes": len(clashes),
        "bsa_total": round(float(bsa_a.sum() + bsa_b.sum()), 1),
        "n_dockq_contacts": len(dock_pairs),
    }
    if bfactor_is_plddt:
        metrics.update({
            "plddt_a": round(float(plddt_a.mean()), 2), "plddt_b": round(float(plddt_b.mean()), 2),
            "interface_plddt": round(float(plddt_if.mean()), 2) if plddt_if.size else None,
            "pdockq": round(pdockq(plddt_if, len(dock_pairs)), 4),
        })
    if pae_ab is not None:
        inter = np.concatenate([pae_ab[:na, na:].ravel(), pae_ab[na:, :na].ravel()])
        metrics["ipae_mean"] = round(float(inter.mean()), 2)
        metrics["ipae_min"] = round(float(inter.min()), 2)
        if dock_pairs:
            metrics["ipae_interface"] = round(float(np.mean(
                [(pae_ab[i, na + j] + pae_ab[na + j, i]) / 2 for i, j in dock_pairs])), 2)
        if bfactor_is_plddt:
            pd2 = pdockq2(dock_pairs, pae_ab, plddt_a, plddt_b, na)
            metrics["pdockq2_a"] = round(pd2["A"], 4) if pd2["A"] is not None else None
            metrics["pdockq2_b"] = round(pd2["B"], 4) if pd2["B"] is not None else None
        ips = ipsae(pae_ab, na, nb)
        metrics["ipsae"] = round(ips["ipsae"], 4)
        metrics["ipsae_a_to_b"] = round(ips["A_to_B"], 4)
        metrics["ipsae_b_to_a"] = round(ips["B_to_A"], 4)
        metrics["lis"] = round(lis(pae_ab, na, nb), 4)
    if scores:
        for k in ("iptm", "ptm", "confidence_score", "ranking_score", "aggregate_score",
                  "complex_plddt", "complex_iplddt", "complex_ipde"):
            if scores.get(k) is not None:
                metrics[k] = round(float(scores[k]), 4)
        if scores.get("has_inter_chain_clashes") is not None:
            metrics["has_inter_chain_clashes"] = bool(scores["has_inter_chain_clashes"])

    def residue_table(chain: Chain, bsa, partner_key, other: Chain):
        rows = []
        for k, r in enumerate(chain.residues):
            partners = sorted({c[partner_key[1]] for c in contacts if c[partner_key[0]] == k})
            if not partners and bsa[k] < 1.0:
                continue
            types = set()
            if any(h[partner_key[0]] == k for h in hbonds):
                types.add("H-bond")
            if any(s[partner_key[0]] == k for s in salts):
                types.add("salt bridge")
            rows.append({
                "index": k, "seqid": r.seqid, "resname": r.resname, "one": r.one,
                "plddt": round(r.plddt, 1) if bfactor_is_plddt else None, "bsa": round(float(bsa[k]), 1),
                "partners": [other.residues[p].label() for p in partners],
                "interactions": sorted(types),
            })
        return rows

    def res_ref(chain: Chain, k: int) -> dict:
        r = chain.residues[k]
        return {"chain": chain.name, "seqid": r.seqid, "resname": r.resname, "index": k}

    def expand(items):
        out = []
        for it in items:
            e = dict(it)
            e["res_a"] = res_ref(A, it["a"])
            e["res_b"] = res_ref(B, it["b"])
            out.append(e)
        return out

    metrics["verdict"] = verdict(metrics)
    return {
        "chains": {
            "A": {"name": A.name, "length": na, "sequence": A.sequence,
                  "seqids": [r.seqid for r in A.residues],
                  "plddt": [round(x, 1) for x in plddt_a] if bfactor_is_plddt else None},
            "B": {"name": B.name, "length": nb, "sequence": B.sequence,
                  "seqids": [r.seqid for r in B.residues],
                  "plddt": [round(x, 1) for x in plddt_b] if bfactor_is_plddt else None},
        },
        "available_chains": chains,
        "metrics": metrics,
        "interface": {
            "A": residue_table(A, bsa_a, ("a", "b"), B),
            "B": residue_table(B, bsa_b, ("b", "a"), A),
        },
        "contacts": expand(contacts),
        "hbonds": expand(hbonds),
        "salt_bridges": expand(salts),
        "clashes": expand(clashes[:200]),
        "has_pae": pae_ab is not None,
        "has_plddt": bfactor_is_plddt,
        "warnings": warnings,
    }, pae_ab


def verdict(m: dict) -> dict:
    """Plain-language summary. Thresholds are the commonly used rules of thumb."""
    notes = []
    score = 0
    n = 0
    if m.get("iptm") is not None:
        n += 1
        v = m["iptm"]
        if v >= 0.8:
            score += 2; notes.append(f"ipTM {v:.2f} is high (>= 0.8): confident interface.")
        elif v >= 0.6:
            score += 1; notes.append(f"ipTM {v:.2f} is in the grey zone (0.6-0.8).")
        else:
            notes.append(f"ipTM {v:.2f} is low (< 0.6): the relative placement of the chains is uncertain.")
    if m.get("ipsae") is not None:
        n += 1
        v = m["ipsae"]
        if v >= 0.6:
            score += 2; notes.append(f"ipSAE {v:.2f} is high: low PAE between interacting residues.")
        elif v >= 0.3:
            score += 1; notes.append(f"ipSAE {v:.2f} is moderate.")
        else:
            notes.append(f"ipSAE {v:.2f} is low: little confident inter-chain PAE signal.")
    v = m.get("pdockq")
    if v is not None:
        n += 1
    if v is None:
        pass
    elif v >= 0.5:
        score += 2; notes.append(f"pDockQ {v:.2f} >= 0.5: likely an acceptable-quality interface model.")
    elif v >= 0.23:
        score += 1; notes.append(f"pDockQ {v:.2f} is intermediate (0.23-0.5).")
    else:
        notes.append(f"pDockQ {v:.2f} < 0.23: likely incorrect or no interface.")
    if m["n_contacts"] == 0:
        notes.append("The chains do not touch in this model (no contacts within 5 A).")
    if m["n_clashes"] > 10:
        notes.append(f"{m['n_clashes']} inter-chain atom clashes (< 2.2 A) - inspect the model.")
    if n == 0:
        notes.append("No confidence scores available (experimental structure without pLDDT/PAE): "
                     "only geometric interface descriptors are reported.")
        level = "n/a"
    else:
        frac = score / (2 * n)
        level = "high" if frac >= 0.75 else "medium" if frac >= 0.4 else "low"
    if m["n_contacts"] == 0:
        level = "low"
    return {"level": level, "notes": notes}
