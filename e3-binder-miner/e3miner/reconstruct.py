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
# the other common LC-MS layout: 'calc. for <formula> [M+H]+: m/z = <calc>;
# Found: <obs>' -- here the observed mass follows 'Found:' AFTER the [M+H] token.
_FOUND_MS = re.compile(
    r'\[M\s*\+\s*(?:H|l|1)\]\s*\+?\s*:?\s*m/z\s*=\s*[\d.]+\s*;?\s*'
    r'Found:\s*(\d+(?:\.\d+)?)', re.I)
# an 'Example N.' / 'Example N:' header that carries the compound NAME inline, as
# opposed to a standalone 'Example N' paragraph whose name is the NEXT paragraph.
_EX_INLINE = re.compile(r'(?is)\bExample\s+(\d+)\s*[.:]\s+(.+)')
# where an inline name ends and synthesis prose / a paragraph marker begins
_NAME_STOP = re.compile(
    r'\[\d{3,4}\]|<img|\bTo a (?:solution|stirred|mixture)|'
    r'\bA (?:solution|mixture|suspension)\b|\bStep\s+\d|\bSynthesi|'
    r'\bThe title|\bPrepared\b|\bScheme\b|\bGeneral procedure', re.I)

# biological activity in the body text: a metric, an optional relation, a value
# and a unit. Degrader patents often render the potency TABLE as an image, which
# this text feed does not capture -- this pulls only activity written inline.
_METRIC = r'(?:pIC50|pKd|pKi|IC50|EC50|DC50|GI50|CC50|AC50|Kd|Ki|Dmax)'
_METRIC_CANON = {"ic50": "IC50", "ec50": "EC50", "dc50": "DC50", "gi50": "GI50",
                 "cc50": "CC50", "ac50": "AC50", "kd": "Kd", "ki": "Ki",
                 "dmax": "Dmax", "pic50": "pIC50", "pkd": "pKd", "pki": "pKi"}
_ACT = re.compile(
    r'(?P<metric>' + _METRIC + r')\s*(?:value|app|\(app\))?\s*'
    r'(?P<rel>[=<>~]|\u2264|\u2265|\bof\b|\bis\b)?\s*'
    r'(?P<val>\d+\.?\d*)\s*(?P<unit>nM|\u00b5M|\u03bcM|uM|mM|pM|%)',
    re.I)


def extract_activity(block: str) -> list[dict]:
    """Pull inline biological-activity readings (IC50/EC50/DC50/Kd/Ki/Dmax ...
    with a value and unit) from an example's body text. Returns a de-duplicated
    list of ``{metric, relation, value, unit, raw}``; [] when none are written in
    the text (e.g. when the patent's potency table is an image)."""
    out, seen = [], set()
    for m in _ACT.finditer(block):
        metric = _METRIC_CANON.get(m.group("metric").lower(), m.group("metric"))
        rel = (m.group("rel") or "=").replace("of", "=").replace("is", "=")
        key = (metric, rel, m.group("val"), m.group("unit"))
        if key in seen:
            continue
        seen.add(key)
        out.append({"metric": metric, "relation": rel, "value": m.group("val"),
                    "unit": m.group("unit"), "raw": m.group(0).strip()})
    return out


def activity_str(acts: list[dict]) -> str:
    """Compact one-line rendering, e.g. 'DC50=5 nM; Dmax=92 %'."""
    return "; ".join(f"{a['metric']}{a['relation']}{a['value']} {a['unit']}"
                     for a in acts)


def _clean_tags(s: str) -> str:
    s = re.sub(r'<su[bp]>(.*?)</su[bp]>', r'\1', s)
    s = re.sub(r'<[^>]+>', '', s)
    return re.sub(r'\s+', ' ', s).strip()


def example_records(text: str) -> list[dict]:
    """Parse a patent's full text into EXAMPLE records ``{"example", "name", "mh",
    "activity"}`` where ``name`` is the (possibly obfuscated) compound name and
    ``mh`` is the last reported final-product [M+H]+ in the block (or None).

    Two document layouts are handled, chosen automatically:

    * **paragraph layout** -- ``<p>...</p>`` paragraphs with a standalone
      ``Example N`` header whose name is the NEXT paragraph (e.g. WO2026215237A1).
    * **inline layout** -- no ``<p>`` structure; paragraphs delimited by ``[NNNN]``
      markers and the name written inline as ``Example N. <name>`` (e.g.
      WO2025101942A1). Segmented on the ``Example N.`` boundaries.

    Returns [] only when neither layout yields a single example."""
    paras = [_clean_tags(p) for p in _P.findall(text)]
    heads = [i for i, p in enumerate(paras) if _EX_HEAD.match(p)] if paras else []
    if heads:
        return _dedupe_records(_records_from_paras(paras, heads))
    return _dedupe_records(_records_inline(_clean_tags(text)))


def _records_from_paras(paras: list[str], heads: list[int]) -> list[dict]:
    """Paragraph layout: name is the paragraph after each standalone ``Example N``."""
    recs = []
    for k, idx in enumerate(heads):
        end = heads[k + 1] if k + 1 < len(heads) else len(paras)
        name = paras[idx + 1] if idx + 1 < end else ""
        block = " ".join(paras[idx:end])
        masses = [float(m.group(1)) for j in range(idx + 1, end)
                  for m in [_MSRE.search(paras[j])] if m]
        recs.append({"example": paras[idx], "name": name,
                     "mh": masses[-1] if masses else None,
                     "activity": extract_activity(block)})
    return recs


def _records_inline(flat: str) -> list[dict]:
    """Inline layout: split the tag-stripped text on ``Example N.`` boundaries; the
    name runs from the header to the first synthesis / paragraph-marker cue, and the
    final-product mass is the LAST ``Found:`` reading in the block (earlier ones are
    step intermediates). Accepts both the ``Found:`` and ``MS (.. m/z ..) [M+H]``
    mass layouts."""
    recs = []
    for seg in re.split(r'(?i)(?=\bExample\s+\d+\s*[.:]\s)', flat):
        m = _EX_INLINE.match(seg)
        if not m:
            continue
        num, rest = m.group(1), m.group(2)
        stop = _NAME_STOP.search(rest)
        name = (rest[:stop.start()] if stop else rest).strip().rstrip('.').strip()
        if len(name) < 12 or not re.search(r'[a-z]', name):
            continue
        masses = [float(x) for x in _FOUND_MS.findall(seg)]
        if not masses:
            masses = [float(x.group(1)) for x in _MSRE.finditer(seg)]
        recs.append({"example": f"Example {num}", "name": name,
                     "mh": masses[-1] if masses else None,
                     "activity": extract_activity(seg)})
    return recs


def _dedupe_records(recs: list[dict]) -> list[dict]:
    """The same EXAMPLE number can head two blocks: the compound definition and a
    later characterisation re-run (whose "name" is an MS/NMR line, not a structure).
    Keep, per number, the record whose name looks most like a chemical name (longest
    after trimming), preserving first-seen order."""
    best: dict[str, dict] = {}
    for r in recs:
        m = re.search(r"(\d+)", r["example"])
        key = m.group(1) if m else r["example"]
        cur = best.get(key)
        if cur is None or len(r["name"].strip()) > len(cur["name"].strip()):
            best[key] = r
    seen, out = set(), []
    for r in recs:
        m = re.search(r"(\d+)", r["example"])
        key = m.group(1) if m else r["example"]
        if key in seen:
            continue
        seen.add(key)
        out.append(best[key])
    return out


# ------------------------------------------------------------ de-obfuscation ----

_LIG = [("tli", "th"), ("pli", "ph"), ("cli", "ch"), ("fli", "fl")]

# high-frequency OCR word-damage in this chemistry vocabulary (u->n, dropped r, ...)
_WORDFIX = [
    ("pyndin", "pyridin"), ("pyridi n", "pyridin"), ("pynmidin", "pyrimidin"),
    ("pynmidni", "pyrimidin"), ("pyrimidni", "pyrimidin"),
    # cyano with a spurious OCR ")" inserted after it: "(4-Cyam)benzyl)" is really
    # "(4-cyanobenzyl)" -- drop the stray paren so _balance keeps the whole name
    ("Cyam)", "cyano"), ("cyam)", "cyano"), ("Cyano)", "cyano"), ("cyano)", "cyano"),
    ("1)ifl", "Difl"),            # a leading "D" read as "1)" in difluoro...
    ("KthyI", "Ethyl"), ("Kthyl", "Ethyl"), ("KthyT", "Ethyl"),
    ("methoty", "methoxy"), ("snlfonimidoyl", "sulfonimidoyl"), ("snlfon", "sulfon"),
    # phenyl / cyclohexyl / butan OCR mangles, and digit-1 read for a terminal -yl
    ("plKnyl", "phenyl"), ("plKmyl", "phenyl"), ("plienyl", "phenyl"),
    ("hienyl", "phenyl"), ("cycloliexyl", "cyclohexyl"), ("cyclohexyI", "cyclohexyl"),
    ("diflioro", "difluoro"), ("difloro", "difluoro"),
    ("oxobntan", "oxobutan"), ("bntan", "butan"), ("amim)", "amino)"),
    ("propy1", "propyl"), ("methy1", "methyl"), ("ethy1", "ethyl"), ("buty1", "butyl"),
]

# The sulfoximine pharmacophore of this degrader family, OCR-mangled many ways.
# Two steps: (1) repair the mangled "N-ethyl" locant (2V-Ethyl, N-Ithl, N-Kthyl),
# (2) anchored on that, canonicalise the whole "N-ethyl-S-methylsulfonimidoyl"
# token whatever damage sits on the S-methyl descriptor. Anchoring on N-ethyl
# avoids stranding the leading "m" of "methyl".
_SULFOX_N = re.compile(r"(?:2V|7V|JV|7F)-(?=[EIK]th)", re.I)
_SULFOX = re.compile(
    r"N-[EIK]th[yl]{0,2}[\s.\-]*(?:N[\s.\-]*)?[SX.\-]*\s*"
    r"(?:m?ethyl)?-?s[un]?lf[on]{1,3}imid(?:o)?yl", re.I)

# OCR mangles indicated-hydrogen "1H" before a heterocycle into l//, ll/, lZf, ...
# Require an H-marker (/ H f Z) or a letter-l pair so a true ring locant (the "1"
# in 1,2,3-triazol) is never mistaken for a mangled 1H.
_RING = (r"pyrazol|imidazol|pyrrol|triazol|tetrazol|indazol|indol|purin|"
         r"pyridin|pyrimidin|benzo|isoindol|quinolin")
_INDH = re.compile(
    r"(?<=-)(?:[1lI]{1,2}[/HfZz]{1,2}|[lI]{2}|[lI][/HfZz]?)"
    r"(?=-?(?:[0-9,]+-)?(?:" + _RING + "))", re.I)

# synthesis boilerplate that follows the name in the same paragraph
_BOILER = re.compile(
    r'(Obtained|Prepared|wasprepared|Thetitle|Thecompound|Following|Toa|'
    r'Asolution|Amixture|Synthesi|Step\d|Example\d|Thismaterial|Thedesired|'
    r'wassynthesi|wasobtained|wasuseddirectly|Purif)', re.I)

# a stereo wrapper is a short paren group of only stereo-ish chars, including the
# ways OCR mangles R/S (/, ?, f, y, l, I, X, V, J) and unicode quotes. H is
# EXCLUDED so indicated-H groups like (1H,3H) survive. Mass is stereo-independent,
# so dropping a mangled descriptor still yields the right constitution.
_STEREO = re.compile(r"\([0-9RSrsEZXVJIlyYAafx\\/?.,'\u2019\u2018\s-]{1,10}\)")


def extract_name(para: str) -> str:
    """Keep only the chemical name: drop trailing synthesis prose by cutting at
    the first boilerplate marker (checked on the space-collapsed string, so OCR
    spaces inside the name do not matter)."""
    collapsed = para.replace(" ", "")
    m = _BOILER.search(collapsed)
    return collapsed[:m.start()] if m else collapsed


def _balance(s: str) -> str:
    """Repair round/square bracket balance in place. OCR routinely drops or adds a
    single closing bracket in a long name; truncating at the first mismatch would
    discard most of the structure, so instead drop an unmatched *closing* bracket
    and append the closers still owed to unmatched *openers* (in LIFO order). The
    mass gate catches any repair that lands on the wrong constitution."""
    out: list[str] = []
    stack: list[str] = []
    for c in s:
        if c in "([":
            stack.append(c)
            out.append(c)
        elif c in ")]":
            want = "(" if c == ")" else "["
            if stack and stack[-1] == want:
                stack.pop()
                out.append(c)
            # else: drop the unmatched / mismatched closer
        else:
            out.append(c)
    while stack:                                   # close what is still open
        out.append(")" if stack.pop() == "(" else "]")
    return "".join(out)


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
    # --- stronger, pattern-level OCR repair (recovers ~3x more parseable names) ---
    # a mixture written as "<name A>and-<name B>" (regioisomers): keep the first
    # (lookbehind keeps the ")" / "sulfanone" boundary on name A)
    if re.search(r'(?:\)|sulfanone)and[-(]', s):
        s = re.split(r'(?:(?<=\))|(?<=sulfanone))and[-(]', s)[0]
    s = _SULFOX_N.sub("N-", s)                               # 2V-Ethyl / 7V-ethyl -> N-ethyl
    s = _SULFOX.sub("N-ethyl-S-methylsulfonimidoyl", s)      # the recurring warhead-distal group
    s = _INDH.sub("1H", s)                                   # -ll/-pyrazol / -lZf-imidazol -> -1H-
    s = re.sub(r'(?<![0-9])[.,/](?=[NSO]-)', '', s)          # ",N-ethyl" / "/N-" -> drop the junk
    s = re.sub(r'(?<=[0-9])\.(?=[0-9])', ',', s)             # 2.4-difluoro -> 2,4-difluoro
    # lambda-convention sulfoximine descriptor OCR'd: Z6 / Xλ6 / A,6 -> λ6
    s = re.sub(r'-[XAZ]?,?\u03bb?6-sulfan', '-\u03bb6-sulfan', s)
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
    # removing a descriptor group can leave a paren unmatched ("amino))"): re-balance
    return _balance(s)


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
    import os
    import tempfile
    import warnings
    from py2opsin import py2opsin
    cleaned = deobfuscate(extract_name(name))
    if not cleaned:
        return None, cleaned, False
    # py2opsin writes a temp file at a *relative* path in the current directory;
    # give it an absolute, unique path in the system temp dir so the call does not
    # depend on (or collide in) the working directory.
    fd, tmp = tempfile.mkstemp(prefix="py2opsin_", suffix=".txt")
    os.close(fd)

    def _opsin(n):
        # allow_bad_stereo keeps the constitution when a (often OCR-mangled)
        # stereodescriptor is uninterpretable, instead of rejecting the whole name.
        return py2opsin(n, tmp_fpath=tmp, allow_bad_stereo=True)

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            smi = _opsin(cleaned)
            if smi:
                return smi, cleaned, True
            flat = strip_stereo(cleaned)
            smi = _opsin(flat)
            if smi:
                return smi, flat, False
        return None, cleaned, False
    finally:
        try:
            os.unlink(tmp)
        except OSError:
            pass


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
    """Light chem profile for a reconstructed SMILES, reusing ``chem.py``:
    properties (MW/cLogP/HBD/HBA/TPSA), the InChIKey, the E3 recruiter, the
    specific warhead handle + tier (e.g. VHL 'canonical' vs 'generalized'), and a
    warhead/linker/target decomposition when a recruiter warhead is present."""
    try:
        from . import chem
        if not chem.HAVE_RDKIT:
            return {}
        # The conserved VHL-ligand stereochemistry is known, so graft it onto the
        # warhead before profiling; the mangled OCR'd names usually drop it. This only
        # adds warhead configuration -- target-side centres keep whatever the source
        # supplied -- and does not touch the constitution, so mass verification stands.
        grafted = chem.graft_vhl_stereo(smiles)
        p = chem.from_smiles(grafted)
        e3, tier, handle = chem.recruiter_detail(grafted)
        out = {"mw": p.mw, "logp": p.logp, "hbd": p.hbd, "hba": p.hba,
               "tpsa": p.tpsa, "rotb": p.rotb, "inchikey": p.inchikey,
               "recruiter_e3": e3 or "", "warhead": handle or "",
               "warhead_tier": tier or "", "triage": chem.triage(p)}
        if grafted != smiles:
            out["smiles"] = grafted
            out["warhead_stereo"] = "grafted"
        smiles = grafted
        if handle:
            reg = chem.decompose_regions(smiles)
            if reg:
                out["regions"] = reg
                wh, lk, poi = reg.get("warhead", {}), reg.get("linker", {}), reg.get("poi", {})
                out["warhead_smiles"] = wh.get("smiles", "")
                out["linker_smiles"] = lk.get("smiles", "")
                out["poi_smiles"] = poi.get("smiles", "")
                out["linker_length"] = lk.get("length")
                out["warhead_mw"] = wh.get("mw")
                out["linker_mw"] = lk.get("mw")
                out["poi_mw"] = poi.get("mw")
                out["poi_tpsa"] = poi.get("tpsa")
                # Full E3-binder-alone profile (computed per region, previously only
                # MW survived to the output): the recruiter fragment's own cLogP, H-bond
                # donors/acceptors, TPSA, heavy-atom count and InChIKey.
                out["warhead_logp"] = wh.get("logp")
                out["warhead_hbd"] = wh.get("hbd")
                out["warhead_hba"] = wh.get("hba")
                out["warhead_tpsa"] = wh.get("tpsa")
                out["warhead_heavy"] = wh.get("heavy")
                if wh.get("smiles"):
                    try:
                        out["warhead_inchikey"] = chem.from_smiles(wh["smiles"]).inchikey
                    except Exception:                       # noqa: BLE001
                        out["warhead_inchikey"] = ""
        return out
    except Exception as e:                      # noqa: BLE001
        log.debug("chem analyse failed: %s", e)
        return {}


def _example_number(label: str) -> int | None:
    m = re.search(r"(\d+)", label or "")
    return int(m.group(1)) if m else None


def reconstruct_patent(text: str, analyse: bool = True, limit: int | None = None,
                       pdf_names: dict | None = None,
                       image_smiles: dict | None = None,
                       leadmine: dict | None = None) -> dict:
    """Reconstruct the EXAMPLE structures in ``text``. Returns a summary dict:

      available       whether OPSIN+RDKit were usable (else reason is set)
      reason          why unavailable (only when available is False)
      total           EXAMPLE records found
      parsed          records reconstructed to a valid SMILES
      mass_checkable  records that had a reported [M+H]+ and parsed
      mass_verified   of those, how many matched the patent's mass
      with_activity   records with inline biological activity parsed from text
      sources         {source: count} of which text source won each structure
      results         per-record dicts (example, obs_mh, calc_mh, verified,
                      stereo_kept, smiles, source, activity, + chem profile)

    ``pdf_names`` optionally maps an EXAMPLE number to its name as read from the
    PDF text layer (a second, independent OCR). It is used as a fallback source:
    where the primary (SureChEMBL) name fails to parse or mass-verify, the PDF
    name is tried, and any EXAMPLE the primary feed missed entirely is added. The
    PDF text of this family is often cleaner on pages the HTML OCR mangled.

    ``image_smiles`` optionally maps an EXAMPLE number to a SMILES read directly
    from the patent's structure *drawing* (image recognition; see
    :mod:`structure_ocr`). This is a THIRD source that never went through name
    text at all, so it rescues examples both name feeds mangle. It is tried, like
    the PDF names, only where the earlier sources did not already mass-verify, and
    the mass gate still decides whether it is trusted.
    """
    pdf_names = {int(k): v for k, v in (pdf_names or {}).items()}
    image_smiles = {int(k): v for k, v in (image_smiles or {}).items()}
    recs = example_records(text)
    sc_by = {}
    order = []
    for r in recs:
        n = _example_number(r["example"])
        if n is None:
            continue
        sc_by[n] = r
        order.append(n)
    extra = sorted(set(pdf_names) | set(image_smiles))
    for n in extra:                             # EXAMPLEs the primary feed lacked
        if n not in sc_by:
            order.append(n)
    if limit:
        order = order[:limit]

    summary = {"available": True, "total": len(order), "parsed": 0,
               "mass_checkable": 0, "mass_verified": 0, "with_activity": 0,
               "sources": {}, "results": []}
    if not (opsin_available() and rdkit_available()):
        missing = [n for n, ok in (("py2opsin/OPSIN", opsin_available()),
                                   ("rdkit", rdkit_available())) if not ok]
        summary["available"] = False
        summary["reason"] = ("reconstruction needs optional deps: "
                             + ", ".join(missing) + " (pip install py2opsin rdkit; "
                             "OPSIN also needs Java)")
        return summary

    def _try(name, mh):
        smi, cleaned, stereo = name_to_smiles(name)
        verified, calc = (False, None)
        if smi and mh is not None:
            verified, calc = mass_check(mh, smi)
        score = 2 if verified else (1 if smi else 0)
        return {"smi": smi or "", "cleaned": cleaned, "stereo": bool(smi) and stereo,
                "verified": verified, "calc": calc, "score": score}

    def _try_smiles(smi, mh, label="(image OCR)"):
        """A candidate from an already-resolved structure (image OCR or a SureChEMBL
        LeadMine resolution): no OPSIN, just sanitise and apply the same mass gate."""
        from rdkit import Chem
        m = Chem.MolFromSmiles(smi or "")
        if m is None:
            return {"smi": "", "cleaned": "", "stereo": False,
                    "verified": False, "calc": None, "score": 0}
        canon = Chem.MolToSmiles(m)
        verified, calc = (False, None)
        if mh is not None:
            verified, calc = mass_check(mh, canon)
        return {"smi": canon, "cleaned": label, "stereo": False,
                "verified": verified, "calc": calc, "score": 2 if verified else 1}

    for n in order:
        sc = sc_by.get(n)
        label = sc["example"] if sc else f"EXAMPLE {n}"
        mh = sc["mh"] if sc else None
        acts = (sc.get("activity") if sc else None) or []
        # primary source first; only reach for the PDF when it didn't verify
        best, src = None, ""
        if sc:
            best, src = _try(sc["name"], mh), "surechembl"
        if (best is None or best["score"] < 2) and n in pdf_names:
            alt = _try(pdf_names[n], mh)
            if best is None or alt["score"] > best["score"]:
                best, src = alt, "pdf"
        # third source: the structure drawing, read by image recognition
        if (best is None or best["score"] < 2) and n in image_smiles:
            alt = _try_smiles(image_smiles[n], mh)
            if best is None or alt["score"] > best["score"]:
                best, src = alt, "image-ocr"
        # fourth source: SureChEMBL's own LeadMine resolution of the EXAMPLE name,
        # looked up by name (it carries no example numbering). Pre-resolved SMILES,
        # still mass-gated like every other source.
        if (best is None or best["score"] < 2) and leadmine and sc and sc.get("name"):
            from . import patent_leadmine as _lm
            lmsmi = _lm.smiles_for_name(leadmine, sc["name"])
            if lmsmi:
                alt = _try_smiles(lmsmi, mh, "(leadmine)")
                if best is None or alt["score"] > best["score"]:
                    best, src = alt, "leadmine"
        if best is None:
            best, src = {"smi": "", "cleaned": "", "stereo": False,
                         "verified": False, "calc": None, "score": 0}, ""

        if acts:
            summary["with_activity"] += 1
        row = {"example": label, "obs_mh": mh, "smiles": best["smi"],
               "cleaned_name": best["cleaned"], "stereo_kept": best["stereo"],
               "calc_mh": best["calc"], "verified": best["verified"],
               "source": src if best["smi"] else "",
               "activity": acts, "activity_str": activity_str(acts)}
        if best["smi"]:
            summary["parsed"] += 1
            summary["sources"][src] = summary["sources"].get(src, 0) + 1
            if mh is not None:
                summary["mass_checkable"] += 1
                if best["verified"]:
                    summary["mass_verified"] += 1
            if analyse:
                row.update(_analyse(best["smi"]))
        summary["results"].append(row)
    return summary


# ------------------------------------------------------------------ reporting ----

def to_markdown(summary: dict, patent: str = "") -> str:
    out = [f"### Example reconstruction{' — `' + patent + '`' if patent else ''}", ""]
    if not summary.get("available"):
        out += [f"_Not run: {summary.get('reason', 'unavailable')}._", ""]
        return "\n".join(out)
    src = summary.get("sources") or {}
    src_note = (" · sources " + ", ".join(f"{k} {v}" for k, v in sorted(src.items()))
                if src else "")
    out += [f"{summary['total']} examples · reconstructed **{summary['parsed']}** · "
            f"mass-verified **{summary['mass_verified']}/{summary['mass_checkable']}** "
            f"with a reported mass · **{summary.get('with_activity', 0)}** with inline "
            f"activity{src_note}.", "",
            "| Example | obs [M+H]+ | calc [M+H]+ | verified | recruiter | activity | SMILES |",
            "|---|---|---|---|---|---|---|"]
    for r in summary["results"]:
        if not r["smiles"]:
            continue
        v = "✅" if r["verified"] else ("—" if r["obs_mh"] is None else "✗")
        out.append(f"| {r['example']} | {r['obs_mh'] or '—'} | {r['calc_mh'] or '—'} "
                   f"| {v} | {r.get('recruiter_e3', '') or '—'} "
                   f"| {r.get('activity_str') or '—'} | `{r['smiles'][:60]}` |")
    out.append("")
    return "\n".join(out)


# ------------------------------------------------------- exports (SDF/xlsx/HTML) ----

# the per-structure fields carried into every export
_EXPORT_FIELDS = ["patent", "example", "smiles", "source", "obs_mh", "calc_mh",
                  "verified", "stereo_kept", "recruiter_e3", "warhead", "warhead_tier",
                  "warhead_smiles", "linker_smiles", "poi_smiles", "linker_length",
                  "warhead_mw", "linker_mw", "poi_mw",
                  "warhead_logp", "warhead_hbd", "warhead_hba", "warhead_tpsa",
                  "warhead_heavy", "warhead_inchikey",
                  "mw", "logp", "hba", "hbd", "tpsa", "inchikey", "activity_str",
                  "activity_category", "chembl_id", "chembl_activity",
                  "chembl_targets", "chembl_url", "chembl_max_phase"]


def export_rows(results_by_patent: list[tuple[str, dict]]) -> list[dict]:
    """Flatten ``[(patent, summary), ...]`` into one list of per-structure rows
    (only reconstructed ones, i.e. with a SMILES), ready for the writers."""
    rows = []
    for patent, summary in results_by_patent:
        for r in summary.get("results", []):
            if not r.get("smiles"):
                continue
            row = {"patent": patent, "example": r.get("example", ""),
                   "smiles": r["smiles"]}
            for k in ("source", "obs_mh", "calc_mh", "verified", "stereo_kept",
                      "recruiter_e3", "warhead", "warhead_tier", "warhead_smiles",
                      "linker_smiles", "poi_smiles", "linker_length", "warhead_mw",
                      "linker_mw", "poi_mw",
                      "warhead_logp", "warhead_hbd", "warhead_hba", "warhead_tpsa",
                      "warhead_heavy", "warhead_inchikey",
                      "mw", "logp", "hbd",
                      "hba", "tpsa", "inchikey", "activity_str", "activity_category",
                      "chembl_id", "chembl_activity", "chembl_targets", "chembl_url",
                      "chembl_max_phase"):
                row[k] = r.get(k)
            row["verified"] = bool(row.get("verified"))
            row["stereo_kept"] = bool(row.get("stereo_kept"))
            for k in ("source", "recruiter_e3", "warhead", "warhead_tier",
                      "warhead_smiles", "warhead_inchikey", "linker_smiles",
                      "poi_smiles", "inchikey",
                      "activity_str", "activity_category", "chembl_id",
                      "chembl_activity", "chembl_targets", "chembl_url",
                      "chembl_max_phase"):
                row[k] = row.get(k) or ""
            # The warhead/linker/POI decomposition (atom indices + per-region props)
            # drives the HTML viewer's region highlight and property table; carry it
            # through in-memory. The flat exporters (csv/sdf/xlsx) select explicit
            # keys, so this does not affect them.
            row["regions"] = r.get("regions")
            rows.append(row)
    return rows


def write_sdf(rows: list[dict], path) -> int:
    """Write an SD file (one record per reconstructed structure) with the data as
    SD tags. The cheminformatics-standard import format. Returns records written."""
    from rdkit import Chem
    w = Chem.SDWriter(str(path))
    n = 0
    try:
        for r in rows:
            m = Chem.MolFromSmiles(r["smiles"])
            if m is None:
                continue
            m.SetProp("_Name", f"{r['patent']} {r['example']}".strip())
            _sd_names = {"activity_str": "Activity", "activity_category": "ActivityCategory",
                         "recruiter_e3": "recruiter", "warhead": "warhead",
                         "warhead_tier": "warhead_tier", "warhead_smiles": "warhead_SMILES",
                         "linker_smiles": "linker_SMILES", "poi_smiles": "POI_SMILES",
                         "linker_length": "linker_length", "warhead_mw": "warhead_MW",
                         "linker_mw": "linker_MW", "poi_mw": "POI_MW",
                         "warhead_logp": "warhead_cLogP", "warhead_hbd": "warhead_HBD",
                         "warhead_hba": "warhead_HBA", "warhead_tpsa": "warhead_TPSA",
                         "warhead_heavy": "warhead_heavy_atoms",
                         "warhead_inchikey": "warhead_InChIKey",
                         "inchikey": "InChIKey", "chembl_id": "ChEMBL_ID",
                         "chembl_activity": "ChEMBL_activity", "chembl_targets": "ChEMBL_targets",
                         "chembl_url": "ChEMBL_url", "chembl_max_phase": "ChEMBL_max_phase"}
            for k in ("patent", "example", "source", "obs_mh", "calc_mh", "verified",
                      "stereo_kept", "recruiter_e3", "warhead", "warhead_tier",
                      "warhead_smiles", "linker_smiles", "poi_smiles", "linker_length",
                      "warhead_mw", "linker_mw", "poi_mw",
                      "warhead_logp", "warhead_hbd", "warhead_hba", "warhead_tpsa",
                      "warhead_heavy", "warhead_inchikey", "inchikey",
                      "mw", "logp", "hbd", "hba", "tpsa", "activity_str",
                      "activity_category", "chembl_id", "chembl_activity",
                      "chembl_targets", "chembl_url", "chembl_max_phase"):
                v = r.get(k)
                if v not in (None, ""):
                    m.SetProp(_sd_names.get(k, k), str(v))
            m.SetProp("SMILES", r["smiles"])
            w.write(m)
            n += 1
    finally:
        w.close()
    return n


def write_xlsx(rows: list[dict], path, with_images: bool = True) -> int:
    """Write an .xlsx with one row per structure (data + SMILES), and, when
    possible, a 2D depiction thumbnail in the first column. Needs openpyxl (+ PIL
    and rdkit for images). Returns rows written."""
    import openpyxl
    from openpyxl.utils import get_column_letter
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "reconstructions"
    headers = ["structure", "patent", "example", "SMILES", "obs [M+H]+",
               "calc [M+H]+", "verified", "stereo kept", "recruiter", "warhead",
               "warhead tier", "MW", "cLogP", "HBD", "HBA", "TPSA",
               "activity", "activity grade", "warhead SMILES", "linker SMILES",
               "linker length", "InChIKey", "ChEMBL id", "ChEMBL activity",
               "ChEMBL targets", "ChEMBL max phase", "ChEMBL url", "POI SMILES",
               "warhead MW", "linker MW", "POI MW",
               "warhead cLogP", "warhead HBD", "warhead HBA", "warhead TPSA",
               "warhead heavy", "warhead InChIKey"]
    ws.append(headers)
    draw = with_images
    if draw:
        try:
            from rdkit import Chem
            from rdkit.Chem.Draw import rdMolDraw2D
            from openpyxl.drawing.image import Image as XLImage
            import io
        except Exception:                           # noqa: BLE001
            draw = False
    for i, r in enumerate(rows, start=2):
        ws.cell(i, 2, r["patent"]); ws.cell(i, 3, r["example"])
        ws.cell(i, 4, r["smiles"]); ws.cell(i, 5, r.get("obs_mh"))
        ws.cell(i, 6, r.get("calc_mh"))
        ws.cell(i, 7, "yes" if r.get("verified") else "")
        ws.cell(i, 8, "yes" if r.get("stereo_kept") else "")
        ws.cell(i, 9, r.get("recruiter_e3", "")); ws.cell(i, 10, r.get("warhead", ""))
        ws.cell(i, 11, r.get("warhead_tier", "")); ws.cell(i, 12, r.get("mw"))
        ws.cell(i, 13, r.get("logp")); ws.cell(i, 14, r.get("hbd"))
        ws.cell(i, 15, r.get("hba")); ws.cell(i, 16, r.get("tpsa"))
        ws.cell(i, 17, r.get("activity_str", "")); ws.cell(i, 18, r.get("activity_category", ""))
        ws.cell(i, 19, r.get("warhead_smiles", "")); ws.cell(i, 20, r.get("linker_smiles", ""))
        ws.cell(i, 21, r.get("linker_length")); ws.cell(i, 22, r.get("inchikey", ""))
        ws.cell(i, 23, r.get("chembl_id", "")); ws.cell(i, 24, r.get("chembl_activity", ""))
        ws.cell(i, 25, r.get("chembl_targets", "")); ws.cell(i, 26, r.get("chembl_max_phase", ""))
        ws.cell(i, 27, r.get("chembl_url", "")); ws.cell(i, 28, r.get("poi_smiles", ""))
        ws.cell(i, 29, r.get("warhead_mw")); ws.cell(i, 30, r.get("linker_mw"))
        ws.cell(i, 31, r.get("poi_mw"))
        ws.cell(i, 32, r.get("warhead_logp")); ws.cell(i, 33, r.get("warhead_hbd"))
        ws.cell(i, 34, r.get("warhead_hba")); ws.cell(i, 35, r.get("warhead_tpsa"))
        ws.cell(i, 36, r.get("warhead_heavy")); ws.cell(i, 37, r.get("warhead_inchikey", ""))
        if draw:
            m = Chem.MolFromSmiles(r["smiles"])
            if m is not None:
                d = rdMolDraw2D.MolDraw2DCairo(180, 130)
                d.DrawMolecule(m); d.FinishDrawing()
                img = XLImage(io.BytesIO(d.GetDrawingText()))
                ws.row_dimensions[i].height = 100
                ws.add_image(img, f"A{i}")
    ws.column_dimensions["A"].width = 26
    for c in range(2, len(headers) + 1):
        ws.column_dimensions[get_column_letter(c)].width = 16
    ws.column_dimensions["D"].width = 60
    ws.column_dimensions["S"].width = 44   # warhead SMILES
    ws.column_dimensions["T"].width = 50   # linker SMILES
    ws.column_dimensions["V"].width = 30   # InChIKey
    wb.save(str(path))
    return len(rows)


# region -> (RDKit highlight RGB 0-1, CSS hex for the legend dot, display label).
# Shared by the depiction highlighting and the legend/table so colours line up.
_REGION_COLORS = {
    "warhead": ((0.96, 0.62, 0.62), "#f59e9e", "E3 warhead"),
    "linker":  ((0.99, 0.81, 0.44), "#fdcd6e", "linker"),
    "poi":     ((0.60, 0.80, 0.96), "#99ccf5", "POI ligand"),
}


def _warhead_label(r: dict) -> str:
    """Human warhead sub-type label, e.g. 'VHL (hydroxyproline) · canonical'."""
    wh = r.get("warhead") or ""
    tier = r.get("warhead_tier") or ""
    if not wh:
        return ""
    return f"{wh} · {tier}" if tier else wh


# A potency bin is a letter grade (A-E) or a symbol bucket (+, ++, +++, +/-).
# '+' is not a legal CSS class character, so a badge needs a safe alias; the colour
# ramp then runs strongest -> weakest the same way A->E does (green -> red -> grey).
_GRADE_CLASS = {"+": "p1", "++": "p2", "+++": "p3", "++++": "p4", "+/-": "pm",
                "\u00b1": "pm"}


def _grade_class(cat: str) -> str:
    """CSS-safe suffix for a potency badge class ('+++' -> 'gp3', 'A' -> 'gA')."""
    return _GRADE_CLASS.get(cat, cat if cat.isalpha() else "x")


def _grade_badge(cat: str) -> str:
    """Potency pill: 'grade A' for a letter, the bare symbol for a +/++/+++ bucket."""
    if not cat:
        return ""
    import html as _html
    label = f"grade {cat}" if cat.isalpha() else cat
    return f'<span class="grade g{_grade_class(cat)}">{_html.escape(label)}</span>'


def write_html(rows: list[dict], path, title: str = "Reconstructed structures",
               three_region: bool = False, legend: dict | None = None) -> int:
    """Write a self-contained interactive viewer: a responsive, density-adjustable
    grid of 2D depictions (inline SVG from RDKit) with per-structure data and rich
    live filters (text, MW / cLogP / HBD / HBA / TPSA / linker-length ranges,
    activity grade, warhead sub-type, source, verified-only, ChEMBL-linked-only)
    plus multi-key sort, a per-card warhead/linker split, copy-SMILES, and
    download-the-filtered-selection as CSV. A substructure-search box (SMARTS or
    SMILES) is powered by RDKit.js loaded from a CDN -- the only part that touches
    the network, and it degrades gracefully when offline. Everything else is
    inline: no server, no bundled assets. Needs rdkit. Returns cards written."""
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    import html as _html

    def _num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return ""

    def _draw(mol, regions):
        """2D SVG, atoms/bonds tinted by region (warhead / linker / POI) when a
        decomposition is available, else a plain depiction."""
        dd = rdMolDraw2D.MolDraw2DSVG(300, 220)
        dd.drawOptions().addStereoAnnotation = True     # show (R)/(S) and wedges
        region_of, acol = {}, {}
        for reg, (rgb, _hex, _lab) in _REGION_COLORS.items():
            info = (regions or {}).get(reg)
            if info:
                for a in info.get("atoms", []):
                    if 0 <= a < mol.GetNumAtoms():
                        region_of[a] = reg
                        acol[a] = rgb
        if acol:
            bcol, hbonds = {}, []
            for b in mol.GetBonds():
                ri = region_of.get(b.GetBeginAtomIdx())
                if ri and ri == region_of.get(b.GetEndAtomIdx()):
                    bcol[b.GetIdx()] = _REGION_COLORS[ri][0]
                    hbonds.append(b.GetIdx())
            try:
                dd.DrawMolecule(mol, highlightAtoms=list(acol), highlightBonds=hbonds,
                                highlightAtomColors=acol, highlightBondColors=bcol)
            except Exception:                           # noqa: BLE001
                dd.DrawMolecule(mol)
        else:
            dd.DrawMolecule(mol)
        dd.FinishDrawing()
        return dd.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>", "")

    cards = []
    warheads: dict[str, int] = {}
    cats: dict[str, int] = {}
    n_chembl = 0
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        if (r.get("chembl_id") or "").strip():
            n_chembl += 1
        regions = r.get("regions") or {}
        # The E3 warhead highlight is reliable across degrader classes; the
        # linker/POI split is a heuristic that does not generalise, so the default
        # (general) view shows only the warhead. three_region=True opts into the full
        # split for a patent where it has been validated.
        shown = ("warhead", "linker", "poi") if three_region else ("warhead",)
        draw_regions = {k: v for k, v in regions.items() if k in shown}
        svg = _draw(m, draw_regions)
        v = "✅ mass-verified" if r.get("verified") else (
            "unverified" if r.get("obs_mh") is None else "✗ mass mismatch")
        whlabel = _warhead_label(r)
        if whlabel:
            warheads[whlabel] = warheads.get(whlabel, 0) + 1
        cat = (r.get("activity_category") or "").strip()
        if cat:
            cats[cat] = cats.get(cat, 0) + 1
        mw, logp, hbd, hba, tpsa = (_num(r.get(k)) for k in
                                    ("mw", "logp", "hbd", "hba", "tpsa"))
        linker = _num(r.get("linker_length"))
        meta = " · ".join(x for x in [
            _html.escape(str(r.get("patent", ""))), _html.escape(str(r.get("example", ""))),
            (f"recruiter {_html.escape(r['recruiter_e3'])}" if r.get("recruiter_e3") else ""),
        ] if x)
        props = " · ".join(x for x in [
            (f"MW {mw:.0f}" if mw != "" else ""),
            (f"cLogP {logp:.1f}" if logp != "" else ""),
            (f"HBD {hbd:.0f}" if hbd != "" else ""),
            (f"HBA {hba:.0f}" if hba != "" else ""),
            (f"TPSA {tpsa:.0f}" if tpsa != "" else ""),
            (f"linker {linker:.0f}" if linker != "" and three_region else ""),
        ] if x)
        act = _html.escape(r.get("activity_str", "") or "")
        actbadge = _grade_badge(cat)
        whbadge = (f'<span class="wh">{_html.escape(whlabel)}</span>' if whlabel else "")
        source = (r.get("source") or "").strip()
        srcbadge = (f'<span class="src">{_html.escape(source)}</span>' if source else "")
        # three-region map (warhead / linker / POI): a colour legend tied to the
        # highlighted depiction, plus a per-region property table with copy buttons.
        present = [reg for reg in shown if regions.get(reg)]
        reglegend = regtable = ""
        if present:
            reglegend = ('<div class="legend">' + "".join(
                f'<span class="lg"><i class="dot {reg}"></i>{_REGION_COLORS[reg][2]}</span>'
                for reg in present) + '</div>')

            def _cell(info, key, dp=0):
                val = info.get(key)
                return f"{val:.{dp}f}" if isinstance(val, (int, float)) else "–"
            trs = []
            for reg in present:
                info = regions[reg]
                lab = _REGION_COLORS[reg][2]
                if reg == "linker" and info.get("length") is not None:
                    lab += f" ({info['length']} atoms)"
                rsmi = _html.escape(info.get("smiles", "") or "")
                cbtn = (f'<button class="copy mini" data-smi="{rsmi}" title="copy {reg} SMILES">copy</button>'
                        if rsmi else "")
                trs.append(
                    f'<tr class="r_{reg}"><td class="rl"><i class="dot {reg}"></i>{_html.escape(lab)}</td>'
                    f'<td>{_cell(info, "mw")}</td><td>{_cell(info, "tpsa")}</td>'
                    f'<td>{_cell(info, "hbd")}</td><td>{_cell(info, "hba")}</td>'
                    f'<td>{_cell(info, "logp", 1)}</td><td>{cbtn}</td></tr>')
            # full view labels the three regions and flags the heuristic split; the
            # default E3-only view presents the warhead alone as the reliable region.
            summary = ('regions: warhead · linker · POI '
                       '<span class="hint">(warhead exact; linker/POI heuristic)</span>'
                       if three_region else
                       'E3 warhead <span class="hint">(from recruiter SMARTS)</span>')
            regtable = (
                f'<details class="regions"{"" if three_region else " open"}>'
                f'<summary>{summary}</summary>'
                '<table class="rtab"><thead><tr><th></th><th>MW</th><th>TPSA</th>'
                '<th>HBD</th><th>HBA</th><th>cLogP</th><th></th></tr></thead><tbody>'
                + "".join(trs) + '</tbody></table></details>')
        # ChEMBL bioactivity linkage (present only when --chembl was run)
        ch_id = r.get("chembl_id") or ""
        ch_act = r.get("chembl_activity") or ""
        ch_tgt = r.get("chembl_targets") or ""
        ch_url = r.get("chembl_url") or ""
        ch_phase = str(r.get("chembl_max_phase") or "").strip()
        chembl_block = ""
        if ch_id:
            link = (f'<a href="{_html.escape(ch_url)}" target="_blank" rel="noopener">{_html.escape(ch_id)}</a>'
                    if ch_url else _html.escape(ch_id))
            phase = (f' <span class="phase">phase {_html.escape(ch_phase.rstrip(".0") or ch_phase)}</span>'
                     if ch_phase and ch_phase not in ("0", "0.0", "None") else "")
            bits = [f'ChEMBL {link}{phase}']
            if ch_act:
                bits.append(_html.escape(ch_act))
            if ch_tgt:
                bits.append("→ " + _html.escape(ch_tgt))
            chembl_block = '<div class="chembl">' + " · ".join(bits) + "</div>"
        hay = _html.escape(" ".join(str(r.get(k, "")) for k in
                                    ("patent", "example", "recruiter_e3", "warhead",
                                     "warhead_tier", "activity_str", "activity_category",
                                     "source", "inchikey", "chembl_id", "chembl_activity",
                                     "chembl_targets", "smiles")).lower())
        esmi = _html.escape(r["smiles"])
        cards.append(
            f'<div class="card" data-hay="{hay}" data-smi="{esmi}" '
            f'data-patent="{_html.escape(str(r.get("patent", "")))}" '
            f'data-example="{_html.escape(str(r.get("example", "")))}" '
            f'data-recruiter="{_html.escape(r.get("recruiter_e3", "") or "")}" '
            f'data-act="{act}" data-ikey="{_html.escape(r.get("inchikey", "") or "")}" '
            f'data-chembl="{_html.escape(ch_id)}" data-chtgt="{_html.escape(ch_tgt)}" '
            f'data-mw="{mw}" data-logp="{logp}" data-hbd="{hbd}" '
            f'data-hba="{hba}" data-tpsa="{tpsa}" data-linker="{linker}" '
            f'data-wh="{_html.escape(whlabel)}" data-cat="{_html.escape(cat)}" '
            f'data-src="{_html.escape(source)}" '
            f'data-ver="{1 if r.get("verified") else 0}">'
            f'<div class="svg">{svg}</div>'
            + reglegend
            + f'<div class="meta">{meta}</div>'
            f'<div class="badges"><span class="badge {"ok" if r.get("verified") else "no"}">{v}</span>'
            f'{whbadge}{actbadge}{srcbadge}</div>'
            + (f'<div class="props">{props}</div>' if props else "")
            + (f'<div class="act">{act}</div>' if act else "")
            + chembl_block
            + regtable
            + f'<div class="smirow"><input class="smi" readonly value="{esmi}">'
            f'<button class="copy" data-smi="{esmi}">copy</button></div>'
            f'</div>')

    wh_opts = "".join(
        f'<label class="chk"><input type="checkbox" class="whf" value="{_html.escape(k)}">'
        f'{_html.escape(k)} <span class="n">({n})</span></label>'
        for k, n in sorted(warheads.items()))
    if not wh_opts:
        wh_opts = '<span class="muted">none detected</span>'
    cat_opts = "".join(
        f'<option value="{_html.escape(c)}">'
        f'{_html.escape(("grade " + c) if c.isalpha() else c)} ({cats[c]})</option>'
        for c in sorted(cats))

    chembl_ctrl = (f'<label class="grp"><input type="checkbox" id="chonly"> '
                   f'ChEMBL-linked only <span class="n">({n_chembl})</span></label>'
                   if n_chembl else "")
    # grading key: what each A/B/C or +/++/+++ bin means in THIS patent, shown once.
    # Only the bins actually present on the cards are listed, each with its colour.
    legend_key = ""
    if legend:
        items = []
        for g in sorted(k for k in legend if k in cats):
            desc = re.sub(r"DC\s?so", "DC50", (legend[g].get("desc") or "").strip(),
                          flags=re.I)
            if desc:
                items.append(f'<span class="grade g{_grade_class(g)}">'
                             f'{_html.escape(("grade " + g) if g.isalpha() else g)}'
                             f'</span> {_html.escape(desc)}')
        if items:
            legend_key = ('<div class="gradekey"><b>grading key</b>'
                          + "".join(f'<span class="gk">{it}</span>' for it in items)
                          + "</div>")
    doc = _HTML_TMPL.replace("__TITLE__", _html.escape(title)) \
                    .replace("__LEGEND_KEY__", legend_key) \
                    .replace("__N__", str(len(cards))) \
                    .replace("__WH_OPTS__", wh_opts) \
                    .replace("__CAT_OPTS__", cat_opts) \
                    .replace("__CHEMBL_CTRL__", chembl_ctrl) \
                    .replace("__CARDS__", "\n".join(cards))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(doc)
    return len(cards)


_HTML_TMPL = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
 :root{color-scheme:light dark;--card-min:320px}
 *{box-sizing:border-box}
 body{font:14px/1.45 system-ui,sans-serif;margin:0;padding:1rem;background:#fafafa;color:#111}
 h1{font-size:1.15rem;margin:.2rem 0}
 .bar{position:sticky;top:0;z-index:5;background:inherit;padding:.5rem 0;display:flex;
      gap:.6rem;align-items:center;flex-wrap:wrap}
 .bar input,.bar select{padding:.38rem .5rem;border:1px solid #ccc;border-radius:6px;font:inherit}
 #q{flex:1;min-width:200px}
 .grp{display:flex;gap:.25rem;align-items:center;font-size:.82rem;white-space:nowrap}
 .grp input[type=number]{width:4.3rem}
 .panel{border:1px solid #e3e3e6;border-radius:10px;background:#fff;padding:.6rem .8rem;
        margin:.4rem 0;display:flex;gap:1rem;flex-wrap:wrap;align-items:flex-start}
 .panel h3{font-size:.78rem;text-transform:uppercase;letter-spacing:.04em;color:#5a5a62;margin:0 0 .3rem}
 .col{display:flex;flex-direction:column;gap:.35rem}
 .chk{display:flex;gap:.3rem;align-items:center;font-size:.82rem;cursor:pointer}
 .chk .n{opacity:.7}
 .grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(var(--card-min),1fr));
       gap:.8rem;margin-top:.6rem}
 .card{border:1px solid #e3e3e6;border-radius:10px;padding:.6rem;background:#fff;
       display:flex;flex-direction:column;gap:.4rem}
 /* molecules are drawn as a dark skeleton on a transparent canvas, so they are
    illegible on a dark card; pin a white tile under every depiction in both
    themes so structures always read dark-on-white. */
 .svg{background:#fff;border:1px solid #e7e7ea;border-radius:8px;padding:.35rem}
 .svg svg{width:100%;height:auto;display:block}
 .meta{font-size:.82rem;color:#45464d}
 .props{font:12px ui-monospace,monospace;color:#30313a}
 .badges{display:flex;gap:.35rem;flex-wrap:wrap}
 .badge,.grade,.wh,.src{font-size:.7rem;font-weight:600;padding:.1rem .5rem;border-radius:999px}
 .badge.ok{background:#d8f5de;color:#136a2e}.badge.no{background:#f0e6c8;color:#6a4e13}
 .wh{background:#e2e8ff;color:#2a3a8c}
 .src{background:#eceff1;color:#555;text-transform:uppercase;font-size:.62rem;letter-spacing:.03em}
 .grade{background:#eee;color:#444}
 .grade.gA{background:#d8f5de;color:#136a2e}.grade.gB{background:#e8f3cf;color:#4a6a13}
 .grade.gC{background:#fdeccd;color:#8a5a13}.grade.gD{background:#f7dada;color:#8a2020}
 .grade.gE{background:#f7dada;color:#8a2020}
 .grade.gp3{background:#d8f5de;color:#136a2e}.grade.gp4{background:#cdeedd;color:#0f5a3c}
 .grade.gp2{background:#fdeccd;color:#8a5a13}.grade.gp1{background:#f7dada;color:#8a2020}
 .grade.gpm{background:#ededf0;color:#6a6a72}
 .gradekey{margin:0 0 .6rem;font-size:.78rem;color:#555}
 .gradekey b{display:block;color:#333;margin:0 0 .25rem;text-transform:uppercase;letter-spacing:.03em;font-size:.7rem}
 .gradekey .gk{display:block;margin:.18rem 0;line-height:1.5}
 .act{font-size:.8rem;font-weight:600}
 .chembl{font-size:.78rem;background:#eef6ff;border-radius:6px;padding:.25rem .45rem;line-height:1.35}
 .chembl a{color:#1763c7;text-decoration:none;font-weight:600}
 .phase{font-size:.64rem;font-weight:700;background:#dfe9ff;color:#24408c;padding:.02rem .35rem;border-radius:999px}
 @media(prefers-color-scheme:dark){.chembl{background:#17202e}.chembl a{color:#6fb0ff}
   .phase{background:#223055;color:#bcd0ff}}
 .decomp{font-size:.78rem;border-top:1px dashed #0003;padding-top:.3rem}
 .decomp summary{cursor:pointer;opacity:.82;user-select:none}
 .drow{display:flex;gap:.4rem;align-items:center;margin-top:.3rem}
 .drow .dk{flex:0 0 5.4rem;opacity:.75;font-size:.72rem;text-transform:uppercase;letter-spacing:.03em}
 .drow .dc{flex:1;font:11px ui-monospace,monospace;word-break:break-all;background:#0001;
           border-radius:4px;padding:.15rem .3rem}
 /* region map: legend chips + per-region property table */
 .legend{display:flex;gap:.55rem;flex-wrap:wrap;font-size:.7rem;opacity:.9;margin:.1rem 0 .25rem}
 .lg{display:inline-flex;gap:.25rem;align-items:center;white-space:nowrap}
 .dot{width:.72rem;height:.72rem;border-radius:3px;display:inline-block;flex:0 0 auto;
      border:1px solid #0002}
 .dot.warhead{background:#f59e9e}
 .dot.linker{background:#fdcd6e}
 .dot.poi{background:#99ccf5}
 .regions{font-size:.78rem;border-top:1px dashed #0003;padding-top:.3rem}
 .regions summary{cursor:pointer;opacity:.82;user-select:none}
 .regions .hint{opacity:.6;font-size:.68rem;font-weight:400}
 .rtab{width:100%;border-collapse:collapse;margin-top:.3rem;font:11px ui-monospace,monospace}
 .rtab th{text-align:right;opacity:.55;padding:.1rem .3rem;font-size:10px;font-weight:600}
 .rtab td{text-align:right;padding:.16rem .3rem;border-top:1px solid #0001}
 .rtab td.rl{text-align:left;white-space:nowrap}
 .rtab td.rl .dot{vertical-align:-1px;margin-right:.3rem}
 .smirow{display:flex;gap:.35rem;align-items:stretch}
 .smi{font:12px ui-monospace,monospace;border:1px solid #ddd;border-radius:6px;padding:.3rem;flex:1;min-width:0}
 .copy{cursor:pointer;border:1px solid #ccc;border-radius:6px;background:#f2f3f5;color:#333;
       font:inherit;font-size:.72rem;padding:.2rem .5rem;white-space:nowrap}
 .copy.mini{font-size:.66rem;padding:.1rem .4rem}
 .copy.ok{background:#d8f5de;color:#136a2e;border-color:#9ad8a9}
 @media(prefers-color-scheme:dark){.copy{background:#2a2c34;color:#ddd;border-color:#3a3c44}
   .drow .dc{background:#0004}}
 .count{opacity:.85;font-size:.85rem;margin-left:auto}
 .muted{opacity:.7;font-size:.82rem}
 #sstat{font-size:.72rem;opacity:.75}
 #smarts.bad{border-color:#d66;background:#fbe9e9}
 button.link{background:none;border:none;color:inherit;text-decoration:underline;
             cursor:pointer;font:inherit;opacity:.82;padding:0}
 button.act-btn{cursor:pointer;border:1px solid #ccc;border-radius:6px;background:#f2f3f5;
                color:#333;font:inherit;font-size:.82rem;padding:.35rem .6rem}
 @media(prefers-color-scheme:dark){button.act-btn{background:#2a2c34;color:#ddd;border-color:#3a3c44}}
 /* phones: tighter margins, one roomy column, bigger tap targets, no sticky bars
    eating the short viewport */
 @media(max-width:560px){
   body{padding:.6rem}
   .bar{position:static}
   .bar input,.bar select,button.act-btn{padding:.5rem .6rem;font-size:16px}
   #q,#smarts{flex:1 1 100%}
   .grp input[type=number]{width:3.6rem}
   .grid{grid-template-columns:1fr;gap:1rem}
   .copy{padding:.4rem .6rem}
   .count{margin-left:0}
 }
 /* dark mode LAST, so these overrides beat the base light rules above (equal
    specificity -> later source wins). The structure .svg tiles stay white on
    purpose so molecules read dark-on-white in either theme. */
 @media(prefers-color-scheme:dark){
   body{background:#15161a;color:#e8e8ea}
   .card,.panel{background:#1e1f25;border-color:#2b2d36}
   .smi{background:#111;color:#ddd;border-color:#333}
   .bar input,.bar select{background:#15161a;color:#e8e8ea;border-color:#3a3c44}
   .meta{color:#c2c2cc}.props{color:#d2d2db}.panel h3{color:#c3c3ce}
   .gradekey{color:#b7b7c0}.gradekey b{color:#d6d6de}
   .grade{background:#2a2b33;color:#d8d8de}.src{background:#2a2b33;color:#c7c7cf}
   .svg{border-color:#3a3c44}
   .regions{border-top-color:#ffffff24}.rtab td{border-top-color:#ffffff1a}.dot{border-color:#fff3}
 }
</style></head><body>
<h1>__TITLE__</h1>
__LEGEND_KEY__
<div class="bar">
 <input id="q" placeholder="search: patent, example, recruiter, warhead, activity, InChIKey, SMILES…">
 <select id="cat"><option value="">activity: any grade</option>__CAT_OPTS__
  <option value="__none__">ungraded</option></select>
 <label class="grp"><input type="checkbox" id="vonly"> verified only</label>
 __CHEMBL_CTRL__
 <select id="sort">
  <option value="doc">sort: as in patent</option>
  <option value="mw">MW &uarr;</option><option value="mwd">MW &darr;</option>
  <option value="tpsa">TPSA &uarr;</option><option value="tpsad">TPSA &darr;</option>
  <option value="hbd">HBD &uarr;</option><option value="hbdd">HBD &darr;</option>
  <option value="logp">cLogP &uarr;</option><option value="logpd">cLogP &darr;</option>
  <option value="linker">linker &uarr;</option><option value="linkerd">linker &darr;</option>
  <option value="cat">activity grade</option>
 </select>
 <label class="grp">density <input type="range" id="dens" min="200" max="460" step="20" value="320"></label>
 <button class="link" id="reset">reset</button>
 <span class="count"><span id="shown">__N__</span>/__N__</span>
</div>
<div class="bar">
 <input id="smarts" placeholder="substructure (SMARTS or SMILES), e.g. O=C1CCC(=O)N1  or  c1ccccc1" disabled>
 <span id="sstat">loading substructure engine…</span>
 <button class="act-btn" id="dlcsv">download visible (CSV)</button>
 <button class="act-btn" id="copyall">copy visible SMILES</button>
</div>
<div class="panel">
 <div class="col"><h3>Properties (min / max)</h3>
  <div class="grp">MW <input type="number" class="rng" data-k="mw" data-b="lo" placeholder="min">
       <input type="number" class="rng" data-k="mw" data-b="hi" placeholder="max"></div>
  <div class="grp">cLogP <input type="number" class="rng" data-k="logp" data-b="lo" placeholder="min">
       <input type="number" class="rng" data-k="logp" data-b="hi" placeholder="max"></div>
  <div class="grp">HBD <input type="number" class="rng" data-k="hbd" data-b="lo" placeholder="min">
       <input type="number" class="rng" data-k="hbd" data-b="hi" placeholder="max"></div>
  <div class="grp">HBA <input type="number" class="rng" data-k="hba" data-b="lo" placeholder="min">
       <input type="number" class="rng" data-k="hba" data-b="hi" placeholder="max"></div>
  <div class="grp">TPSA <input type="number" class="rng" data-k="tpsa" data-b="lo" placeholder="min">
       <input type="number" class="rng" data-k="tpsa" data-b="hi" placeholder="max"></div>
  <div class="grp">linker <input type="number" class="rng" data-k="linker" data-b="lo" placeholder="min">
       <input type="number" class="rng" data-k="linker" data-b="hi" placeholder="max"></div>
 </div>
 <div class="col"><h3>Warhead sub-type</h3>__WH_OPTS__
  <button class="link" id="whclear">clear warhead filter</button></div>
</div>
<div class="grid" id="grid">
__CARDS__
</div>
<script>
 const grid=document.getElementById('grid'),cards=[...grid.children];
 const q=document.getElementById('q'),vonly=document.getElementById('vonly'),
       sort=document.getElementById('sort'),cat=document.getElementById('cat'),
       dens=document.getElementById('dens'),shown=document.getElementById('shown'),
       smarts=document.getElementById('smarts'),sstat=document.getElementById('sstat'),
       chonly=document.getElementById('chonly'),
       rngs=[...document.querySelectorAll('.rng')],
       whf=[...document.querySelectorAll('.whf')];
 const num=(c,k)=>{const v=parseFloat(c.dataset[k]);return isNaN(v)?null:v;};
 // --- substructure matching (RDKit.js, loaded lazily; filter disabled until ready) ---
 let RDKit=null, qmol=null, subActive=false;
 const molCache=new WeakMap();
 function getMol(c){let m=molCache.get(c);if(m===undefined){
   try{m=RDKit.get_mol(c.dataset.smi);}catch(e){m=null;}molCache.set(c,m);}return m;}
 function buildQuery(){
   if(qmol){qmol.delete();qmol=null;}
   const s=smarts.value.trim();subActive=false;smarts.classList.remove('bad');
   if(!s||!RDKit)return;
   let qm=null;
   try{qm=RDKit.get_qmol(s);}catch(e){qm=null;}
   if(!qm||!qm.is_valid||!qm.is_valid()){
     try{qm=RDKit.get_mol(s);}catch(e){qm=null;}}   // fall back to SMILES query
   if(!qm||(qm.is_valid&&!qm.is_valid())){if(qm)qm.delete();smarts.classList.add('bad');return;}
   qmol=qm;subActive=true;}
 function subMatch(c){
   if(!subActive||!qmol)return true;
   const m=getMol(c);if(!m)return false;
   try{const r=JSON.parse(m.get_substruct_match(qmol));
       return r&&r.atoms&&r.atoms.length>0;}catch(e){return false;}}
 function apply(){
   const t=q.value.trim().toLowerCase(),vo=vonly.checked,cv=cat.value;
   const whsel=whf.filter(x=>x.checked).map(x=>x.value);
   const bounds={};
   for(const r of rngs){const v=parseFloat(r.value);if(!isNaN(v)){
     (bounds[r.dataset.k]=bounds[r.dataset.k]||{})[r.dataset.b]=v;}}
   let n=0;
   for(const c of cards){
     let ok=(!t||c.dataset.hay.includes(t))&&(!vo||c.dataset.ver==='1');
     if(ok&&chonly&&chonly.checked)ok=!!c.dataset.chembl;
     if(ok&&cv)ok=(cv==='__none__')?!c.dataset.cat:(c.dataset.cat===cv);
     if(ok&&whsel.length)ok=whsel.includes(c.dataset.wh);
     if(ok)for(const k in bounds){const val=num(c,k);
       if(val===null){ok=false;break;}
       if(bounds[k].lo!=null&&val<bounds[k].lo){ok=false;break;}
       if(bounds[k].hi!=null&&val>bounds[k].hi){ok=false;break;}}
     if(ok&&subActive)ok=subMatch(c);
     c.style.display=ok?'':'none';if(ok)n++;}
   shown.textContent=n;
   const s=[...cards],key=sort.value.replace(/d$/,''),desc=/d$/.test(sort.value);
   const gv=c=>({A:4,B:3,C:2,D:1}[c.dataset.cat]||0);
   if(sort.value==='cat')s.sort((a,b)=>gv(b)-gv(a));
   else if(key!=='doc')s.sort((a,b)=>{const x=num(a,key)??-1,y=num(b,key)??-1;
     return desc?y-x:x-y;});
   for(const c of s)grid.appendChild(c);
 }
 function runSub(){buildQuery();apply();}
 dens.oninput=()=>{document.documentElement.style.setProperty('--card-min',dens.value+'px');};
 document.getElementById('whclear').onclick=()=>{whf.forEach(x=>x.checked=false);apply();};
 document.getElementById('reset').onclick=()=>{q.value='';cat.value='';vonly.checked=false;
   sort.value='doc';rngs.forEach(r=>r.value='');whf.forEach(x=>x.checked=false);
   if(chonly)chonly.checked=false;
   smarts.value='';smarts.classList.remove('bad');buildQuery();
   dens.value=320;dens.oninput();apply();};
 for(const el of [q,vonly,sort,cat,...rngs,...whf,chonly].filter(Boolean))
   el.addEventListener(el.tagName==='INPUT'&&el.type!=='checkbox'?'input':'change',apply);
 // --- copy to clipboard (per-card + per-fragment), event-delegated ---
 function copyText(txt,btn){
   const done=()=>{if(btn){const o=btn.textContent;btn.textContent='copied';btn.classList.add('ok');
     setTimeout(()=>{btn.textContent=o;btn.classList.remove('ok');},1100);}};
   if(navigator.clipboard&&navigator.clipboard.writeText){
     navigator.clipboard.writeText(txt).then(done,()=>fallback(txt,done));}
   else fallback(txt,done);}
 function fallback(txt,done){const ta=document.createElement('textarea');ta.value=txt;
   ta.style.position='fixed';ta.style.opacity='0';document.body.appendChild(ta);ta.select();
   try{document.execCommand('copy');done();}catch(e){}document.body.removeChild(ta);}
 document.addEventListener('click',e=>{const b=e.target.closest('.copy');
   if(b&&b.dataset.smi!==undefined)copyText(b.dataset.smi,b);});
 // --- export visible selection (#10) ---
 const COLS=['patent','example','source','ver','recruiter','wh','linker','mw','logp',
             'hbd','hba','tpsa','cat','act','ikey','chembl','chtgt','smi'];
 const HDR=['patent','example','source','verified','recruiter','warhead','linker_length',
            'MW','cLogP','HBD','HBA','TPSA','activity_grade','activity','InChIKey',
            'ChEMBL_id','ChEMBL_targets','SMILES'];
 const esc=v=>{v=(v==null?'':String(v));return /[",\\n]/.test(v)?'"'+v.replace(/"/g,'""')+'"':v;};
 function visible(){return cards.filter(c=>c.style.display!=='none');}
 document.getElementById('dlcsv').onclick=()=>{
   const vis=visible();if(!vis.length){alert('nothing visible to export');return;}
   const lines=[HDR.join(',')];
   for(const c of vis)lines.push(COLS.map(k=>esc(k==='ver'?(c.dataset.ver==='1'?'yes':''):c.dataset[k])).join(','));
   const blob=new Blob([lines.join('\\n')],{type:'text/csv'}),u=URL.createObjectURL(blob);
   const a=document.createElement('a');a.href=u;a.download='reconstructions_filtered.csv';
   document.body.appendChild(a);a.click();a.remove();URL.revokeObjectURL(u);};
 document.getElementById('copyall').onclick=()=>{
   const vis=visible();if(!vis.length){return;}
   copyText(vis.map(c=>c.dataset.smi).join('\\n'),document.getElementById('copyall'));};
 apply();
 // load RDKit.js (WASM) for substructure search; stays disabled/offline-safe if it fails
 (function(){const s=document.createElement('script');
   s.src='https://unpkg.com/@rdkit/rdkit/dist/RDKit_minimal.js';
   s.onload=()=>{if(!window.initRDKitModule){sstat.textContent='substructure engine unavailable';return;}
     window.initRDKitModule().then(m=>{RDKit=m;smarts.disabled=false;
       sstat.textContent='substructure search ready';
       smarts.addEventListener('input',runSub);}).catch(()=>{sstat.textContent='substructure engine failed to load';});};
   s.onerror=()=>{sstat.textContent='substructure search needs network (offline)';};
   document.head.appendChild(s);})();
</script>
</body></html>"""
