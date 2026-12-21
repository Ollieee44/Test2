"""Layer-2 (optional): reconstruct a patent's EXAMPLE *structures* from their
obfuscated names, and verify each against the patent's own reported mass.

Where ``warhead_scan`` only *flags* which E3 warhead a patent names, this module
tries to recover the actual example compounds. Degrader patents publish their
examples as OCR-degraded / deliberately obfuscated IUPAC names (injected spaces,
``v``->``y``, ``ii``->``n``, ligatures, ``l``->``1``, ring-fusion ``|4.3-c|``,
italic ``H``/``R`` rendered as ``/f`` / ``/?``, the amide-N locant written
``7V-`` or ``A-`` ...). We reverse those systematic tactics, hand the cleaned
name to OPSIN (name -> SMILES), then recompute [M+H]+ with RDKit and compare it
to the mass the patent reports for that example.

The mass comparison is the trust gate: a reconstruction is only reported as
VERIFIED when it parses *and* its [M+H]+ matches the patent's value. Stereo does
not change the molecular formula, so when OCR mangles a stereodescriptor beyond
repair we strip it and still recover the correct *constitution* (which the mass
then confirms). Yield is bounded by the quality of the source full text: on the
SureChEMBL OCR of WO2026215237A1 it reconstructs on the order of one example in
six, and every reconstruction that had a checkable mass matched it.

Optional dependencies: OPSIN (via ``py2opsin``, needs Java) and RDKit. The
text-parsing / de-obfuscation functions are pure-stdlib and always work; the
name->structure and mass steps need those extras. When they are missing,
:func:`reconstruct_patent` returns ``available=False`` with a reason instead of
raising, so ``patent_scan`` keeps working without them.
"""

from __future__ import annotations

import logging
import re

log = logging.getLogger("e3miner.reconstruct")

PROTON = 1.00728
MASS_TOL = 0.6  # Da; LCMS values are reported to 1 dp, matched vs mono or avg [M+H]+

# --------------------------------------------------------------- text parsing ----

_P = re.compile(r'<p\b[^>]*>(.*?)</p>', flags=re.S)
_EX_HEAD = re.compile(r'(?i)^example\s+\d+\s*$')
# reported [M+H]+ mass: tolerate [M+H]/[M+l]/[M+1], optional spaces, no-space MS
_MSRE = re.compile(r'MS\s*\([^)]*m/z[^)]*\)\s*:?\s*([\d]+\.?[\d]*)\s*\[M\s*\+\s*(?:H|l|1)\]')


def _clean_tags(s: str) -> str:
    s = re.sub(r'<su[bp]>(.*?)</su[bp]>', r'\1', s)
    s = re.sub(r'<[^>]+>', '', s)
    return re.sub(r'\s+', ' ', s).strip()


def example_records(text: str) -> list[dict]:
    """Parse a patent's SureChEMBL-style ``<p>`` text into EXAMPLE records:
    ``{"example", "name", "mh"}`` where ``name`` is the (still obfuscated) title
    name paragraph and ``mh`` is the last reported [M+H]+ in the block (or None).
    Returns [] when the text carries no ``<p>`` paragraphs (e.g. a plain-text
    fallback source), since reconstruction relies on that structure."""
    paras = [_clean_tags(p) for p in _P.findall(text)]
    if not paras:
        return []
    heads = [i for i, p in enumerate(paras) if _EX_HEAD.match(p)]
    recs = []
    for k, idx in enumerate(heads):
        end = heads[k + 1] if k + 1 < len(heads) else len(paras)
        name = paras[idx + 1] if idx + 1 < end else ""
        masses = [float(m.group(1)) for j in range(idx + 1, end)
                  for m in [_MSRE.search(paras[j])] if m]
        recs.append({"example": paras[idx], "name": name,
                     "mh": masses[-1] if masses else None})
    return recs


# ------------------------------------------------------------ de-obfuscation ----

_LIG = [("tli", "th"), ("pli", "ph"), ("cli", "ch"), ("fli", "fl")]

# high-frequency OCR word-damage in this chemistry vocabulary (u->n, dropped r, ...)
_WORDFIX = [
    ("pyndin", "pyridin"), ("pyridi n", "pyridin"), ("pynmidin", "pyrimidin"),
    ("Cyam)", "Cyano)"), ("cyam)", "cyano)"),
    ("KthyI", "Ethyl"), ("Kthyl", "Ethyl"), ("KthyT", "Ethyl"),
    ("methoty", "methoxy"), ("snlfonimidoyl", "sulfonimidoyl"), ("snlfon", "sulfon"),
]

# synthesis boilerplate that follows the name in the same paragraph
_BOILER = re.compile(
    r'(Obtained|Prepared|wasprepared|Thetitle|Thecompound|Following|Toa|'
    r'Asolution|Amixture|Synthesi|Step\d|Example\d|Thismaterial|Thedesired|'
    r'wassynthesi|wasobtained|wasuseddirectly|Purif)', re.I)

# a stereo wrapper is a short paren group of only stereo-ish chars, including the
# ways OCR mangles R/S (/, ?, f, y, l, I, X, V, J) and unicode quotes. H is
# EXCLUDED so indicated-H groups like (1H,3H) survive. Mass is stereo-independent,
# so dropping a mangled descriptor still yields the right constitution.
_STEREO = re.compile(r"\([0-9RSrsEZXVJIlyY/?.,'\u2019\u2018\s-]{1,9}\)")


def extract_name(para: str) -> str:
    """Keep only the chemical name: drop trailing synthesis prose by cutting at
    the first boilerplate marker (checked on the space-collapsed string, so OCR
    spaces inside the name do not matter)."""
    collapsed = para.replace(" ", "")
    m = _BOILER.search(collapsed)
    return collapsed[:m.start()] if m else collapsed


def _balance(s: str) -> str:
    """Trim a trailing tail so round/square brackets end balanced."""
    depth = 0
    for i, c in enumerate(s):
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
            if depth < 0:
                return s[:i]
    if depth == 0:
        return s
    last = 0
    depth = 0
    for i, c in enumerate(s):
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        if depth == 0:
            last = i + 1
    return s[:last] if last else s


def deobfuscate(name: str) -> str:
    """Reverse the patent's systematic OCR/obfuscation tactics to recover a
    parseable IUPAC name (stereodescriptors may still be mangled; see
    :func:`strip_stereo`)."""
    s = name
    # normalise the dihydropyrimidine-dione indicated-H tail first, so the stereo
    # stripper cannot eat it:  -2,4(<ocr junk>)-dione -> -2,4(1H,3H)-dione
    s = re.sub(r'-2,4\([^)]{0,10}\)-dione', '-2,4(1H,3H)-dione', s)
    # ring-fusion brackets:  |4.3-c| -> [4,3-c]   (| is both delimiters; . -> ,)
    s = re.sub(r'\|\s*([0-9]+)\s*\.\s*([0-9]+)\s*-\s*([a-z])\s*\|', r'[\1,\2-\3]', s)
    s = re.sub(r'\|\s*([0-9]+)\s*\.\s*([0-9]+)\s*\|', r'[\1,\2]', s)
    s = s.replace("|", "")
    for a, b in _LIG:                       # ligatures
        s = s.replace(a, b)
    s = s.replace("v", "y")                 # v -> y  (metlivl->methyl, plienvl->phenyl)
    s = re.sub(r'ii', 'n', s)               # ii -> n (sulfoiiimidoyl->sulfonimidoyl)
    for a, b in _WORDFIX:
        s = s.replace(a, b)
    s = s.replace("\u03bb\u03bb6", "\u03bb6")       # λλ6 -> λ6
    s = s.replace(" ", "")                  # systematic IUPAC names carry no spaces
    # amide/amine N-locant OCR'd as 7V / A / V / JV / 7F before "(" or a capital or
    # ethyl/methyl  (e.g. "4-hydroxy-7V-(1-..." / "-A-(" / "-A-ethyl")  ->  "N-"
    s = re.sub(r'(?<![A-Za-z0-9])(?:7V|JV|7F|A|V)-(?=[(\dA-Z]|[Ee]thyl|[Mm]ethyl)',
               'N-', s)
    s = s.replace("lH", "1H").replace("llf", "1H")      # lowercase l used as digit 1
    s = re.sub(r'(?<=[-(\[,])l(?=[-)\],])', '1', s)
    s = re.sub(r'(?<=[-(\[,])l(?=H)', '1', s)
    s = re.sub(r'(?<![A-Za-z0-9])l(?=-)', '1', s)
    # sulfoximine S-descriptor mangled to a digit/letter: "<x>-methylsulfonimidoyl"
    s = re.sub(r"[0-9X'\u2019`]+-methylsulfonimidoyl", 'S-methylsulfonimidoyl', s)
    s = s.replace("N-ethyl-N-methylsulfonimidoyl", "N-ethyl-S-methylsulfonimidoyl")
    s = s.replace("'", "").replace("`", "").replace("\u2019", "").replace("\u2018", "")
    return _balance(s)


def strip_stereo(s: str) -> str:
    """Remove (possibly OCR-mangled) stereodescriptor groups. Safe for mass /
    constitution: real substituents contain characters outside the stereo set,
    so they are not matched."""
    prev = None
    while prev != s:
        prev = s
        s = _STEREO.sub("", s)
    s = re.sub(r'\(-+', '(', s)       # "(-4-" left by a removed descriptor -> "(4-"
    s = re.sub(r',-', ',', s)
    s = re.sub(r'^-+', '', s).replace("()", "")
    return s


# ----------------------------------------------------- name -> structure (opt) ----

def opsin_available() -> bool:
    try:
        import py2opsin  # noqa: F401
        return True
    except Exception:    # noqa: BLE001
        return False


def rdkit_available() -> bool:
    try:
        import rdkit  # noqa: F401
        return True
    except Exception:    # noqa: BLE001
        return False


def name_to_smiles(name: str) -> tuple[str | None, str, bool]:
    """Isolate, de-obfuscate and OPSIN-parse a name. Try with stereo first; on
    failure (usually a mangled descriptor) retry stereo-stripped. Returns
    ``(smiles | None, cleaned_name, stereo_kept)``."""
    import warnings
    from py2opsin import py2opsin
    cleaned = deobfuscate(extract_name(name))
    if not cleaned:
        return None, cleaned, False
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        smi = py2opsin(cleaned)
        if smi:
            return smi, cleaned, True
        flat = strip_stereo(cleaned)
        smi = py2opsin(flat)
        if smi:
            return smi, flat, False
    return None, cleaned, False


def mass_check(mh_obs: float, smiles: str, tol: float = MASS_TOL) -> tuple[bool, float | None]:
    """Compare an observed [M+H]+ to the SMILES' computed [M+H]+ (monoisotopic or
    average). Returns ``(matched, calc_monoisotopic)``."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return False, None
    mono = rdMolDescriptors.CalcExactMolWt(m) + PROTON
    avg = Descriptors.MolWt(m) + PROTON
    ok = min(abs(mono - mh_obs), abs(avg - mh_obs)) <= tol
    return ok, round(mono, 3)


def _analyse(smiles: str) -> dict:
    """Light chem profile for a reconstructed SMILES, reusing ``chem.py``."""
    try:
        from . import chem
        if not chem.HAVE_RDKIT:
            return {}
        p = chem.from_smiles(smiles)
        return {"mw": p.mw, "recruiter_e3": chem.recruiter_e3(smiles) or "",
                "triage": chem.triage(p)}
    except Exception as e:                      # noqa: BLE001
        log.debug("chem analyse failed: %s", e)
        return {}


def reconstruct_patent(text: str, analyse: bool = True, limit: int | None = None) -> dict:
    """Reconstruct the EXAMPLE structures in ``text``. Returns a summary dict:

      available       whether OPSIN+RDKit were usable (else reason is set)
      reason          why unavailable (only when available is False)
      total           EXAMPLE records found
      parsed          records reconstructed to a valid SMILES
      mass_checkable  records that had a reported [M+H]+ and parsed
      mass_verified   of those, how many matched the patent's mass
      results         per-record dicts (example, obs_mh, calc_mh, verified,
                      stereo_kept, smiles, + chem profile when analyse)
    """
    recs = example_records(text)
    if limit:
        recs = recs[:limit]
    summary = {"available": True, "total": len(recs), "parsed": 0,
               "mass_checkable": 0, "mass_verified": 0, "results": []}
    if not (opsin_available() and rdkit_available()):
        missing = [n for n, ok in (("py2opsin/OPSIN", opsin_available()),
                                   ("rdkit", rdkit_available())) if not ok]
        summary["available"] = False
        summary["reason"] = ("reconstruction needs optional deps: "
                             + ", ".join(missing) + " (pip install py2opsin rdkit; "
                             "OPSIN also needs Java)")
        return summary
    for r in recs:
        smi, cleaned, stereo = name_to_smiles(r["name"])
        row = {"example": r["example"], "obs_mh": r["mh"], "smiles": smi or "",
               "cleaned_name": cleaned, "stereo_kept": bool(smi) and stereo,
               "calc_mh": None, "verified": False}
        if smi:
            summary["parsed"] += 1
            if r["mh"] is not None:
                summary["mass_checkable"] += 1
                ok, calc = mass_check(r["mh"], smi)
                row["calc_mh"] = calc
                row["verified"] = ok
                if ok:
                    summary["mass_verified"] += 1
            if analyse:
                row.update(_analyse(smi))
        summary["results"].append(row)
    return summary


# ------------------------------------------------------------------ reporting ----

def to_markdown(summary: dict, patent: str = "") -> str:
    out = [f"### Example reconstruction{' — `' + patent + '`' if patent else ''}", ""]
    if not summary.get("available"):
        out += [f"_Not run: {summary.get('reason', 'unavailable')}._", ""]
        return "\n".join(out)
    out += [f"{summary['total']} examples · reconstructed **{summary['parsed']}** · "
            f"mass-verified **{summary['mass_verified']}/{summary['mass_checkable']}** "
            "with a reported mass.", "",
            "| Example | obs [M+H]+ | calc [M+H]+ | verified | recruiter | SMILES |",
            "|---|---|---|---|---|---|"]
    for r in summary["results"]:
        if not r["smiles"]:
            continue
        v = "✅" if r["verified"] else ("—" if r["obs_mh"] is None else "✗")
        out.append(f"| {r['example']} | {r['obs_mh'] or '—'} | {r['calc_mh'] or '—'} "
                   f"| {v} | {r.get('recruiter_e3', '') or '—'} | `{r['smiles'][:60]}` |")
    out.append("")
    return "\n".join(out)
