"""Layer-4 (optional): account for EXAMPLES that a patent defines only inside a
Markush / variable-group TABLE IMAGE rather than as a named example in the text.

Some patents (e.g. WO2025101942A1) give a handful of examples not as "Example N.
<name>" paragraphs but as rows of a structure table -- "Table 1. Examples 2 - 5"
with columns ``Ex. | Y1 | LCMS [M+H]+`` -- where every row shares a common core and
draws only the variable group Y1, alongside the compound's reported mass. The name
feed and LeadMine never see these, so reconstruction misses them entirely.

This module recovers what is recoverable WITHOUT a structure-image recogniser:

  * :func:`find_markush_tables` - locate "Table N. Examples X - Y" structure tables
    and their image, from text (deterministic).
  * :func:`extract_roster` - OCR each such image's example-number and [M+H] columns
    so every example is at least ACCOUNTED FOR with its reported mass, flagged
    ``source="markush-image"`` with the structure pending.

And it RECONSTRUCTS the structures without any image recogniser, by mass-gated
enumeration (:func:`enumerate_markush`): a degrader whose examples vary only one
diamine shares a scaffold with a fully-named reference example, so for each row we
graft each linker from a curated library (:data:`LINKER_LIBRARY`) onto that scaffold
and keep the one whose computed [M+H]+ matches the row's reported mass. The patent's
scaffold is a one-time entry in :data:`SERIES`; the enumerator and library are
shared. A single-digit OCR slip in the reported mass is tolerated via a
nearest-match fallback, because realistic linkers differ by >=1 CH2 (~14 Da).

When a structure-image recogniser (DECIMER, via :mod:`structure_ocr`) IS installed,
:func:`recognise_rgroups` instead crops each row's drawing and reads it to a SMILES
fragment. Either way the roster (example + mass) is still produced, so the compound
count is complete even if a structure cannot be assigned.

Optional deps: opencv-python + pytesseract (+ Tesseract) and Pillow for the OCR
paths; OPSIN (py2opsin + Java) and RDKit for enumeration.
"""

from __future__ import annotations

import io
import json
import logging
import os
import re

log = logging.getLogger("e3miner.markush")

# ---------------------------------------------------------------------------
# Mass-gated structure reconstruction
# ---------------------------------------------------------------------------
# Common bivalent diamine linkers that appear as the varied Y-group of degrader
# Markush tables. Each ``yl`` is an OPSIN substituent name with an ``{R}`` slot for
# the substituent the reference example carries on the linker's far nitrogen; the
# orientation is the one patents conventionally draw. Mass fixes the FORMULA, not the
# isomer, so same-mass ties are reported, not guessed. Extend freely -- order is
# irrelevant (enumeration ranks by mass).
LINKER_LIBRARY: list[dict] = [
    {"name": "piperazine", "yl": "4-({R})piperazin-1-yl"},
    {"name": "1,4-diazepane (homopiperazine)", "yl": "4-({R})-1,4-diazepan-1-yl"},
    {"name": "2,6-diazaspiro[3.3]heptane", "yl": "6-({R})-2,6-diazaspiro[3.3]heptan-2-yl"},
    {"name": "2,6-diazaspiro[3.4]octane", "yl": "6-({R})-2,6-diazaspiro[3.4]octan-2-yl"},
    {"name": "2,7-diazaspiro[3.5]nonane", "yl": "7-({R})-2,7-diazaspiro[3.5]nonan-2-yl"},
    {"name": "2,8-diazaspiro[4.5]decane", "yl": "8-({R})-2,8-diazaspiro[4.5]decan-2-yl"},
    {"name": "3,9-diazaspiro[5.5]undecane", "yl": "9-({R})-3,9-diazaspiro[5.5]undecan-3-yl"},
    {"name": "octahydropyrrolo[3,4-c]pyrrole (cis)",
     "yl": "(3aR,6aS)-5-({R})octahydropyrrolo[3,4-c]pyrrol-2-yl"},
    {"name": "octahydropyrrolo[3,4-b]pyrrole",
     "yl": "5-({R})octahydropyrrolo[3,4-b]pyrrol-1-yl"},
    {"name": "3-aminopyrrolidine", "yl": "3-(({R})amino)pyrrolidin-1-yl"},
    {"name": "3-aminoazetidine", "yl": "3-(({R})amino)azetidin-1-yl"},
    {"name": "4-aminopiperidine", "yl": "4-(({R})amino)piperidin-1-yl"},
    {"name": "4-(aminomethyl)piperidine", "yl": "4-((({R})amino)methyl)piperidin-1-yl"},
    {"name": "4-amino-4-methylpiperidine", "yl": "4-(({R})amino)-4-methylpiperidin-1-yl"},
]

# Per-patent scaffold: a full-molecule OPSIN name with one ``{y1}`` slot (where the
# linker substituent goes) plus the ``r_group`` the linker carries on its far N.
# Derived once from a fully-named reference example; add an entry per new patent.
# A Markush series is nomenclature-agnostic: a scaffold ``template`` carries one or
# more named variable slots -- ``{R1}``, ``{R2}``, ``{Y1}``, ``{Z}`` ... whatever the
# patent labels its varied groups -- plus ``fixed`` sub-groups shared by every row
# (constant substituents that the varied fragment carries). ``assignments`` records,
# per example, which library fragment fills each variable slot (read from the
# drawing); ``variables`` lists the slot labels. The reconstruction mechanism only
# substitutes named slots and mass-checks, so it does not care whether a patent calls
# the group R, R1, Y1 or Z. Add one entry per patent; the library and the engine are
# shared.
SERIES: dict[str, dict] = {
    "WO2025101942A1": {
        "reference_example": 1,
        "variables": ["Y1"],                     # this patent labels its one slot "Y1"
        "template": ("N-(4-((1H-pyrazol-1-yl)methyl)-2,3-dihydrobenzofuro[7,6-d]"
                     "isoxazol-8-yl)-3-({Y1})benzenesulfonamide"),
        "fixed": {"R": ("((S)-1-(2-((S)-2,6-dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)"
                        "pyrrolidin-3-yl)methyl")},
        # per-example fragment for each variable slot (keyed by the patent's label).
        # Fixes the ISOMER (mass alone cannot); the reported mass CONFIRMS it.
        "assignments": {
            2: {"Y1": "octahydropyrrolo[3,4-c]pyrrole (cis)"},
            3: {"Y1": "3,9-diazaspiro[5.5]undecane"},
            4: {"Y1": "2,7-diazaspiro[3.5]nonane"},
            5: {"Y1": "4-aminopiperidine"},
        },
    },
}

# Whether the external config has been merged in yet (once per process is enough).
_CONFIG_LOADED = False


def _valid_series_entry(e) -> bool:
    """A config scaffold entry is usable iff it has a non-empty name ``template``,
    a ``variables`` list, and (if present) an ``assignments`` object."""
    return (isinstance(e, dict) and isinstance(e.get("template"), str)
            and e.get("template").strip() and isinstance(e.get("variables"), list)
            and isinstance(e.get("assignments", {}), dict)
            and isinstance(e.get("fixed", {}), dict))


def load_series_config(paths=None) -> int:
    """Merge Markush scaffold definitions from JSON file(s) into :data:`SERIES`, so a
    third party registers a patent's scaffold (and any new linker fragments) as DATA,
    with no code change. This is the honest generalization of Markush recovery: the
    mass-gated engine and library are shared; onboarding a patent is a config entry,
    not a code edit. (Auto-deriving the scaffold from an arbitrary patent would need
    recognition of the Markush CORE DRAWING -- the varied position is defined by that
    image, not by any chemical heuristic -- so the template is still authored once
    from a named reference example; this just moves it out of code.)

    Each file is JSON shaped either as ``{"<PUB>": <entry>, ...}`` or as
    ``{"series": {...}, "library": [{"name","yl"}, ...]}``. An ``<entry>`` matches a
    built-in :data:`SERIES` value (``reference_example``, ``variables``, ``template``,
    ``fixed``, ``assignments``); assignment keys may be string example numbers (JSON)
    and are coerced to int. Reads, in order: any ``paths`` given; the os.pathsep-split
    ``$E3MINER_MARKUSH_SERIES``; then ``./patents/markush_series.json`` if present.
    Later files win. Malformed entries are skipped with a warning. Returns the number
    of patent scaffolds added or overridden."""
    cand = list(paths or [])
    env = os.environ.get("E3MINER_MARKUSH_SERIES")
    if env:
        cand += [p for p in env.split(os.pathsep) if p]
    cand.append(os.path.join("patents", "markush_series.json"))
    n = 0
    for p in cand:
        if not p or not os.path.isfile(p):
            continue
        try:
            with open(p, encoding="utf-8") as fh:
                data = json.load(fh)
        except Exception as e:                              # noqa: BLE001
            log.warning("markush series config %s unreadable: %s", p, e)
            continue
        if not isinstance(data, dict):
            log.warning("markush series config %s: top level must be a JSON object", p)
            continue
        series = data.get("series") if "series" in data or "library" in data else data
        extra_lib = data.get("library") if isinstance(data.get("library"), list) else []
        # extra library fragments first, so scaffolds that reference them resolve
        have = {lk["name"] for lk in LINKER_LIBRARY}
        for lk in extra_lib:
            if isinstance(lk, dict) and lk.get("name") and lk.get("yl") and lk["name"] not in have:
                LINKER_LIBRARY.append({"name": lk["name"], "yl": lk["yl"]})
                have.add(lk["name"])
        if not isinstance(series, dict):
            continue
        for pub, entry in series.items():
            if not _valid_series_entry(entry):
                log.warning("markush series config %s: entry %r invalid, skipped", p, pub)
                continue
            entry = dict(entry)
            if "assignments" in entry:
                entry["assignments"] = {int(k): v for k, v in entry["assignments"].items()}
            SERIES[pub] = entry
            n += 1
    return n


def ensure_config_loaded() -> None:
    """Merge the external Markush config once per process (idempotent)."""
    global _CONFIG_LOADED
    if not _CONFIG_LOADED:
        _CONFIG_LOADED = True
        try:
            load_series_config()
        except Exception as e:                              # noqa: BLE001
            log.warning("markush config load failed: %s", e)

# A Markush variable-group label in a column header: R, R1, R', Rᵃ, Y1, Y², Z, Q, W,
# X, Ar ... (not "Ex", "Example", "No", "Cpd", "LCMS", "[M+H]"). Used only on short
# header tokens, so single capitals are safe.
_VAR_LABEL = re.compile(
    r"^(?:Ar|[RYZQWGLTXV])(?:['\u2019]|[0-9\u00b9\u00b2\u00b3\u2070-\u2079]|[a-f])?$")
_NOT_VAR = {"ex", "example", "examples", "no", "cpd", "cmpd", "compound", "lcms",
            "ms", "mz", "structure", "mh"}


def looks_like_variable_label(token: str) -> bool:
    """True when a (short, OCR'd) column-header token reads as a Markush variable-group
    label -- R / R1 / R' / Rᵃ / Y1 / Y² / Z / Q / Ar ... -- regardless of which the
    patent chose, and not an index or mass header."""
    t = (token or "").strip()
    norm = re.sub(r"[^a-z0-9]", "", t.lower())
    if not t or norm in _NOT_VAR or "m+h" in t.lower().replace(" ", ""):
        return False
    return bool(_VAR_LABEL.match(t.replace(" ", "")))

_MASS_TOL = 0.6       # exact match -> "mass-verified"
_NEAREST_WINDOW = 5.0  # else accept the nearest linker within this of the reported m/z
_NEAREST_GAP = 8.0     # ...only when the runner-up is at least this much farther


def _build_name(template: str, slot_values: dict) -> str | None:
    """Fill the scaffold's named variable slots. Missing slot -> None (skip)."""
    try:
        return template.format_map(slot_values)
    except (KeyError, IndexError, ValueError):
        return None


def _fragment_substituent(lk: dict, fixed: dict) -> str | None:
    """Render a library fragment's substituent name, filling its own fixed sub-slots
    (e.g. ``{R}``) from the series' ``fixed`` groups. Extra fixed keys are ignored;
    a referenced-but-absent sub-slot means the fragment is not usable here."""
    try:
        return lk["yl"].format(**(fixed or {}))
    except (KeyError, IndexError):
        return None


def _mh(smi: str):
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    from . import reconstruct as _rc
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return round(rdMolDescriptors.CalcExactMolWt(m) + _rc.PROTON, 3)


def _candidate_structures(template: str, fixed: dict, variable: str,
                          known: dict | None = None, library=None) -> list[dict]:
    """Vary ONE slot ``variable`` over the library (holding any other slots at
    ``known``), returning ``[{"linker","smiles","cleaned","stereo","calc_mh"}]`` for
    those that OPSIN parses. Needs OPSIN + RDKit."""
    from . import reconstruct as _rc
    if not (_rc.opsin_available() and _rc.rdkit_available()):
        return []
    out = []
    for lk in (library or LINKER_LIBRARY):
        sub = _fragment_substituent(lk, fixed)
        if sub is None:
            continue
        name = _build_name(template, {**(known or {}), variable: sub})
        if name is None:
            continue
        smi, cleaned, stereo = _rc.name_to_smiles(name)
        if not smi:
            continue
        calc = _mh(smi)
        if calc is None:
            continue
        out.append({"linker": lk["name"], "smiles": smi, "cleaned": cleaned,
                    "stereo": stereo, "calc_mh": calc})
    return out


def enumerate_markush(template: str, fixed: dict, rows: dict, variable: str | None = None,
                      known: dict | None = None, library=None,
                      tol: float = _MASS_TOL) -> dict:
    """Mass-gated DISCOVERY for a single unknown variable slot. ``rows`` maps example
    to its reported [M+H]+. For each row, rank library fragments grafted into the
    ``variable`` slot (default: the template's sole slot) by |calc - reported| and
    accept the nearest as ``mass-verified`` (<=``tol``) or ``mass-nearest`` (<=5 Da,
    absorbing a one-digit OCR slip); when a same-mass isomer tie exists it is reported
    as ``ambiguous`` with the candidate list, never guessed. Returns ``{ex: {...,
    confidence}}``."""
    import string
    if variable is None:
        slots = [f[1] for f in string.Formatter().parse(template) if f[1]]
        variable = slots[0] if len(slots) == 1 else None
    if variable is None:
        return {}
    cands = _candidate_structures(template, fixed, variable, known, library)
    out = {}
    for ex, obs in rows.items():
        a = _classify(cands, obs, tol)
        if a is not None:
            out[ex] = a
    return out


def _classify(cands: list[dict], obs, tol: float = _MASS_TOL) -> dict | None:
    """Rank mass candidates for one row by |calc - reported| and decide. Returns the
    winning candidate augmented with ``obs_mh``/``delta``/``confidence``
    (``mass-verified`` <=tol, or ``mass-nearest`` <=5 Da when alone), or an
    ``ambiguous`` record with the tied ``candidates`` when a same-mass isomer sits
    within reach, or None when nothing is close enough. Each candidate must carry
    ``calc_mh`` and a ``linker`` or ``label``."""
    if obs is None or not cands:
        return None
    ranked = sorted(cands, key=lambda c: abs(c["calc_mh"] - obs))
    best = ranked[0]
    d0 = abs(best["calc_mh"] - obs)
    d1 = abs(ranked[1]["calc_mh"] - obs) if len(ranked) > 1 else 1e9
    if d1 - d0 < _NEAREST_GAP and d0 <= _NEAREST_WINDOW:
        tied = [c.get("linker") or c.get("label")
                for c in ranked if abs(c["calc_mh"] - obs) <= d0 + 2.0]
        return {"confidence": "ambiguous", "obs_mh": obs, "delta": round(d0, 3),
                "candidates": tied}
    if d0 <= tol:
        conf = "mass-verified"
    elif d0 <= _NEAREST_WINDOW:
        conf = "mass-nearest"
    else:
        return None
    return {**best, "obs_mh": obs, "delta": round(d0, 3), "confidence": conf}


# ---------------------------------------------------------------------------
# SMILES-level engine: generic core (a drawn scaffold, or an R-group decomposition)
# with marked attachment points, assembled with variable fragments. Unlike the
# name-template path this needs no name for the core, so it serves patents whose
# shared scaffold is a "Formula (I)" DRAWING read by a structure recogniser.
# ---------------------------------------------------------------------------
def assemble_smiles(core: str, *frags: str) -> str | None:
    """Join a core SMILES to one or more fragment SMILES at matching map-numbered
    dummy atoms (``[*:1]``, ``[*:2]`` ...) via RDKit ``molzip``. Handles any valence,
    so one call covers a monovalent R-group on a connected core and a bivalent linker
    bridging two core pieces alike. Returns canonical SMILES, or None on failure."""
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(core)
        if m is None:
            return None
        for f in frags:
            fm = Chem.MolFromSmiles(f)
            if fm is None:
                return None
            m = Chem.CombineMols(m, fm)
        return Chem.MolToSmiles(Chem.molzip(m))
    except Exception as e:                               # noqa: BLE001
        log.debug("assemble_smiles failed: %s", e)
        return None


def core_from_reference(ref_smiles: str, var_smarts: str) -> tuple[str | None, str | None]:
    """Decompose a fully-known reference molecule into ``(core, variable)``, breaking
    the bonds between the ``var_smarts`` substructure and the rest and capping both
    sides with map-numbered dummies. Attachment numbering is stable (the dummy whose
    core-side neighbour is aromatic gets the lower number), so a fragment extracted
    from one example assembles onto another example's core in the right orientation.
    Returns ``(None, None)`` if the substructure is absent."""
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(ref_smiles)
        var = Chem.MolFromSmarts(var_smarts)
        if m is None or var is None:
            return None, None
        match = set(m.GetSubstructMatch(var))
        if not match:
            return None, None
        cuts = []
        for b in m.GetBonds():
            a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if (a in match) ^ (c in match):
                va, ca = (a, c) if a in match else (c, a)
                cuts.append((va, ca, b.GetBondType()))
        if not cuts:
            return None, None
        cuts.sort(key=lambda t: (not m.GetAtomWithIdx(t[1]).GetIsAromatic(),
                                 m.GetAtomWithIdx(t[1]).GetAtomicNum(), t[1]))
        for at in m.GetAtoms():
            at.SetBoolProp("_v", at.GetIdx() in match)
        rw = Chem.RWMol(m)
        for k, (va, ca, bt) in enumerate(cuts, start=1):
            rw.RemoveBond(va, ca)
            dc = rw.AddAtom(Chem.Atom(0))
            rw.GetAtomWithIdx(dc).SetAtomMapNum(k)
            rw.GetAtomWithIdx(dc).SetBoolProp("_v", False)
            rw.AddBond(ca, dc, bt)
            dv = rw.AddAtom(Chem.Atom(0))
            rw.GetAtomWithIdx(dv).SetAtomMapNum(k)
            rw.GetAtomWithIdx(dv).SetBoolProp("_v", True)
            rw.AddBond(va, dv, bt)
        m2 = rw.GetMol()
        Chem.SanitizeMol(m2)
        core = Chem.MolFragmentToSmiles(
            m2, [a.GetIdx() for a in m2.GetAtoms() if not a.GetBoolProp("_v")])
        varf = Chem.MolFragmentToSmiles(
            m2, [a.GetIdx() for a in m2.GetAtoms() if a.GetBoolProp("_v")])
        return core, varf
    except Exception as e:                               # noqa: BLE001
        log.debug("core_from_reference failed: %s", e)
        return None, None


def enumerate_smiles(core: str, rows: dict, frag_library: list[dict],
                     tol: float = _MASS_TOL) -> dict:
    """SMILES-level mass-gated reconstruction: assemble ``core`` with each fragment in
    ``frag_library`` (each ``{"name", "frag"}`` where ``frag`` is a SMILES with
    matching ``[*:n]`` dummies) and, per row, keep the mass match with the same
    confidence / isomer-ambiguity rules as :func:`enumerate_markush`. Use this when
    the core and fragments come from a structure recogniser rather than from names.
    Returns ``{ex: {label, smiles, calc_mh, obs_mh, delta, confidence}}``."""
    from . import reconstruct as _rc
    if not _rc.rdkit_available():
        return {}
    cands = []
    for fr in frag_library:
        smi = assemble_smiles(core, fr["frag"])
        if not smi:
            continue
        calc = _mh(smi)
        if calc is None:
            continue
        cands.append({"label": fr["name"], "linker": fr["name"], "smiles": smi,
                      "calc_mh": calc})
    out = {}
    for ex, obs in rows.items():
        a = _classify(cands, obs, tol)
        if a is not None:
            out[ex] = a
    return out


def reconstruct_series(series: dict, masses: dict, library=None) -> dict:
    """Authoritative reconstruction: for each example, fill every variable slot from
    its RECORDED fragment identity (``series["assignments"][ex] = {label: fragment}``,
    read from the drawing), build the full name and CONFIRM it against the reported
    mass. Works for any slot labels (R / R1 / Y1 / Z ...) and any number of slots.
    Returns ``{ex: {linker, smiles, cleaned, stereo, calc_mh, obs_mh, confidence}}``;
    confidence is ``mass-verified`` when the reported [M+H]+ agrees (within tol), else
    ``unverified`` (the structure stands; the mass was unreadable or OCR-slipped).
    ``masses`` maps example -> [M+H]+ and may be empty."""
    from . import reconstruct as _rc
    assignments = series.get("assignments") or {}
    if not assignments or not (_rc.opsin_available() and _rc.rdkit_available()):
        return {}
    lib = {lk["name"]: lk for lk in (library or LINKER_LIBRARY)}
    fixed = series.get("fixed") or {}
    out = {}
    for ex, varmap in assignments.items():
        slot_values, labels, ok = {}, [], True
        for label, fragname in varmap.items():
            lk = lib.get(fragname)
            sub = _fragment_substituent(lk, fixed) if lk else None
            if sub is None:
                log.warning("markush: fragment %r (%s) for example %s unusable",
                            fragname, label, ex)
                ok = False
                break
            slot_values[label] = sub
            labels.append(f"{label}={fragname}")
        if not ok:
            continue
        name = _build_name(series["template"], slot_values)
        smi, cleaned, stereo = _rc.name_to_smiles(name) if name else (None, "", False)
        if not smi:
            continue
        calc = _mh(smi)
        if calc is None:
            continue
        obs = masses.get(ex)
        verified = obs is not None and abs(calc - obs) <= _MASS_TOL
        out[ex] = {"linker": ", ".join(labels), "smiles": smi, "cleaned": cleaned,
                   "stereo": stereo, "calc_mh": calc, "obs_mh": obs,
                   "confidence": "mass-verified" if verified else "unverified"}
    return out


def apply_assignments(results: list[dict], assigned: dict) -> int:
    """Upgrade reconstruction rows for examples that enumeration resolved: fill the
    SMILES, re-profile (properties / E3 recruiter / regions), and flag
    ``source="markush-recovered"``. Returns how many rows were upgraded."""
    from . import reconstruct as _rc
    byex = {}
    for row in results:
        m = re.search(r"(\d+)", row.get("example", "") or "")
        if m:
            byex[int(m.group(1))] = row
    n = 0
    for ex, a in assigned.items():
        row = byex.get(ex)
        if row is None or not a.get("smiles"):
            continue
        try:
            row.update(_rc._analyse(a["smiles"]))
        except Exception:                               # noqa: BLE001
            pass
        row["smiles"] = a["smiles"]
        row["cleaned_name"] = a.get("cleaned", "")
        row["stereo_kept"] = a.get("stereo", False)
        row["calc_mh"] = a.get("calc_mh")
        row["verified"] = a.get("confidence") == "mass-verified"
        row["source"] = "markush-recovered"
        row["markush_linker"] = a.get("linker")
        row["markush_confidence"] = a.get("confidence")
        row.pop("note", None)
        n += 1
    return n


# 'Table N. Examples X - Y' immediately followed (after the caption) by its image
_MARKUSH_TABLE = re.compile(
    r"Table\s+(?P<num>\d+)\s*[.:]?\s*Examples?\s+(?P<lo>\d+)\s*[-\u2010-\u2015]\s*"
    r"(?P<hi>\d+)\b(?P<after>.{0,400}?)<img[^>]*\bsrc=\"(?P<src>[^\"]+)\"",
    re.I | re.S)


def find_markush_tables(text: str) -> list[dict]:
    """Locate variable-group example tables. Returns
    ``[{"num", "lo", "hi", "examples": [..], "src"}]`` for each
    'Table N. Examples X - Y' with an image. ``lo``/``hi`` bound the example numbers
    the table enumerates."""
    out = []
    for m in _MARKUSH_TABLE.finditer(text):
        lo, hi = int(m.group("lo")), int(m.group("hi"))
        if not (0 < lo <= hi <= lo + 500):
            continue
        out.append({"num": int(m.group("num")), "lo": lo, "hi": hi,
                    "examples": list(range(lo, hi + 1)), "src": m.group("src")})
    return out


def _deps():
    try:
        import cv2, numpy as np, pytesseract        # noqa: F401
        from PIL import Image                        # noqa: F401
        return True
    except Exception as e:                           # noqa: BLE001
        log.info("markush image deps unavailable: %s", e)
        return False


def _grid(mask, axis):
    import numpy as np                               # noqa: F401
    proj = mask.sum(axis=axis)
    if proj.max() == 0:
        return []
    on = proj > 0.5 * proj.max()
    pos, i = [], 0
    while i < len(on):
        if on[i]:
            j = i
            while j < len(on) and on[j]:
                j += 1
            pos.append((i + j) // 2)
            i = j
        else:
            i += 1
    return pos


def _ocr_grid_cols(image_bytes: bytes):
    """Return (ys, xs, g) grid geometry and the up-scaled grayscale for a bordered
    table image, or (None, None, None) when no grid is found / deps missing."""
    if not _deps():
        return None, None, None
    import cv2
    import numpy as np
    from PIL import Image
    g = np.array(Image.open(io.BytesIO(image_bytes)).convert("L"))
    g = cv2.resize(g, None, fx=2, fy=2, interpolation=cv2.INTER_CUBIC)
    h, w = g.shape
    _, inv = cv2.threshold(g, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    ys = _grid(cv2.morphologyEx(inv, cv2.MORPH_OPEN,
               cv2.getStructuringElement(cv2.MORPH_RECT, (w // 15, 1))), 1)
    xs = _grid(cv2.morphologyEx(inv, cv2.MORPH_OPEN,
               cv2.getStructuringElement(cv2.MORPH_RECT, (1, h // 15))), 0)
    if len(ys) < 2 or len(xs) < 3:
        return None, None, None
    return ys, xs, g


def _ocr_cell(g, y0, y1, x0, x1, whitelist, psm):
    import cv2
    import numpy as np
    import pytesseract
    crop = g[y0:y1, x0:x1]
    if crop.size == 0 or min(crop.shape) < 8:
        return ""
    _, ci = cv2.threshold(crop, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    yy, xx = np.where(ci > 0)
    if len(xx):
        crop = crop[max(0, yy.min() - 6):yy.max() + 6, max(0, xx.min() - 6):xx.max() + 6]
    crop = cv2.copyMakeBorder(crop, 14, 14, 14, 14, cv2.BORDER_CONSTANT, value=255)
    return pytesseract.image_to_string(
        crop, config=f"{psm} -c tessedit_char_whitelist={whitelist}").strip()


def extract_roster(http, text: str, base="https://www.surechembl.org") -> dict:
    """OCR the example-number and [M+H] columns of every Markush structure table so
    each image-only example is accounted for. Returns
    ``{example_no: {"obs_mh": float|None, "table": n, "source": "markush-image"}}``.
    Best-effort; returns {} without the image deps or when no such table is found."""
    tables = find_markush_tables(text)
    if not tables or not _deps():
        return {}
    roster: dict[int, dict] = {}
    for t in tables:
        src = t["src"]
        try:
            r = http.s.get(base + src if src.startswith("/") else src, timeout=60)
            ys, xs, g = _ocr_grid_cols(r.content)
        except Exception as e:                       # noqa: BLE001
            log.info("markush OCR failed (%s): %s", src, e)
            continue
        if ys is None:
            continue
        # data rows (skip the header row); first column = example #, last = [M+H]+
        exrows = []
        for ri in range(1, len(ys) - 1):
            y0, y1 = ys[ri] + 3, ys[ri + 1] - 3
            ex = _ocr_cell(g, y0, y1, xs[0] + 3, xs[1] - 3, "0123456789", "--psm 8")
            mh = _ocr_cell(g, y0, y1, xs[-2] + 3, xs[-1] - 3, "0123456789.", "--psm 7")
            exrows.append((ex, mh))
        # prefer the OCR'd example numbers; fall back to the caption's lo..hi range
        want = t["examples"]
        for i, (ex, mh) in enumerate(exrows):
            n = int(ex) if ex.isdigit() and t["lo"] <= int(ex) <= t["hi"] else (
                want[i] if i < len(want) else None)
            if n is None:
                continue
            mval = None
            mm = re.fullmatch(r"\d{2,5}(?:\.\d)?", mh or "")
            if mm:
                mval = float(mh)
            roster.setdefault(n, {"obs_mh": mval, "table": t["num"],
                                  "source": "markush-image"})
    return roster


def merge_roster(results: list[dict], roster: dict) -> int:
    """Append examples that only exist in a Markush image to the reconstruction
    results (as mass-only rows, structure pending), and fill a missing mass on a row
    already present. Returns how many NEW rows were added."""
    have = set()
    for row in results:
        m = re.search(r"(\d+)", row.get("example", "") or "")
        if m:
            have.add(int(m.group(1)))
            # backfill a mass we lacked
            if row.get("obs_mh") is None and int(m.group(1)) in roster:
                row["obs_mh"] = roster[int(m.group(1))].get("obs_mh")
    added = 0
    for n in sorted(roster):
        if n in have:
            continue
        info = roster[n]
        results.append({
            "example": f"Example {n}", "obs_mh": info.get("obs_mh"),
            "smiles": "", "cleaned_name": "", "stereo_kept": False,
            "calc_mh": None, "verified": False, "source": info["source"],
            "activity": [], "activity_str": "",
            "note": f"structure drawn in Table {info['table']} (image); "
                    f"recognition pending"})
        added += 1
    return added


def recognise_rgroups(http, text, base="https://www.surechembl.org") -> dict:
    """When a structure-image recogniser (DECIMER) is installed, crop each Markush
    row's variable-group drawing and read it to a SMILES fragment, returning
    ``{example_no: fragment_smiles}``. Full-molecule enumeration against the shared
    core is left to the caller (and should stay mass-gated). Returns {} when the
    recogniser is unavailable -- the roster still stands."""
    try:
        from . import structure_ocr
        if not structure_ocr.recognizer_available():
            return {}
    except Exception:                                # noqa: BLE001
        return {}
    import tempfile
    import os
    from DECIMER import predict_SMILES               # type: ignore
    import cv2
    out = {}
    for t in find_markush_tables(text):
        src = t["src"]
        try:
            r = http.s.get(base + src if src.startswith("/") else src, timeout=60)
            ys, xs, g = _ocr_grid_cols(r.content)
        except Exception:                            # noqa: BLE001
            continue
        if ys is None or len(xs) < 3:
            continue
        want = t["examples"]
        for ri in range(1, len(ys) - 1):
            n = want[ri - 1] if ri - 1 < len(want) else None
            if n is None:
                continue
            cell = g[ys[ri] + 3:ys[ri + 1] - 3, xs[1] + 3:xs[2] - 3]   # Y1 column
            fd, tmp = tempfile.mkstemp(suffix=".png")
            os.close(fd)
            try:
                cv2.imwrite(tmp, cell)
                out[n] = predict_SMILES(tmp)
            except Exception as e:                   # noqa: BLE001
                log.debug("DECIMER failed on Markush example %s: %s", n, e)
            finally:
                os.unlink(tmp)
    return out
