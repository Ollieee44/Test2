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
        block = " ".join(paras[idx:end])
        masses = [float(m.group(1)) for j in range(idx + 1, end)
                  for m in [_MSRE.search(paras[j])] if m]
        recs.append({"example": paras[idx], "name": name,
                     "mh": masses[-1] if masses else None,
                     "activity": extract_activity(block)})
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
        return py2opsin(n, tmp_fpath=tmp)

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
      with_activity   records with inline biological activity parsed from text
      results         per-record dicts (example, obs_mh, calc_mh, verified,
                      stereo_kept, smiles, activity, + chem profile when analyse)
    """
    recs = example_records(text)
    if limit:
        recs = recs[:limit]
    summary = {"available": True, "total": len(recs), "parsed": 0,
               "mass_checkable": 0, "mass_verified": 0, "with_activity": 0,
               "results": []}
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
        acts = r.get("activity") or []
        if acts:
            summary["with_activity"] += 1
        row = {"example": r["example"], "obs_mh": r["mh"], "smiles": smi or "",
               "cleaned_name": cleaned, "stereo_kept": bool(smi) and stereo,
               "calc_mh": None, "verified": False,
               "activity": acts, "activity_str": activity_str(acts)}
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
            f"with a reported mass · **{summary.get('with_activity', 0)}** with inline "
            "activity.", "",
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
_EXPORT_FIELDS = ["patent", "example", "smiles", "obs_mh", "calc_mh", "verified",
                  "stereo_kept", "recruiter_e3", "mw", "activity_str"]


def export_rows(results_by_patent: list[tuple[str, dict]]) -> list[dict]:
    """Flatten ``[(patent, summary), ...]`` into one list of per-structure rows
    (only reconstructed ones, i.e. with a SMILES), ready for the writers."""
    rows = []
    for patent, summary in results_by_patent:
        for r in summary.get("results", []):
            if not r.get("smiles"):
                continue
            rows.append({"patent": patent, "example": r.get("example", ""),
                         "smiles": r["smiles"], "obs_mh": r.get("obs_mh"),
                         "calc_mh": r.get("calc_mh"), "verified": r.get("verified", False),
                         "stereo_kept": r.get("stereo_kept", False),
                         "recruiter_e3": r.get("recruiter_e3", "") or "",
                         "mw": r.get("mw"), "activity_str": r.get("activity_str", "") or ""})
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
            for k in ("patent", "example", "obs_mh", "calc_mh", "verified",
                      "stereo_kept", "recruiter_e3", "mw", "activity_str"):
                v = r.get(k)
                if v not in (None, ""):
                    m.SetProp("Activity" if k == "activity_str" else k, str(v))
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
               "calc [M+H]+", "verified", "stereo kept", "recruiter", "MW", "activity"]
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
        ws.cell(i, 9, r.get("recruiter_e3", "")); ws.cell(i, 10, r.get("mw"))
        ws.cell(i, 11, r.get("activity_str", ""))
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
    wb.save(str(path))
    return len(rows)


def write_html(rows: list[dict], path, title: str = "Reconstructed structures") -> int:
    """Write a self-contained interactive viewer: a grid of 2D depictions (inline
    SVG from RDKit) with per-structure data, a live text filter and sort. No
    server, no external assets. Needs rdkit. Returns cards written."""
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    import html as _html
    import json as _json
    cards = []
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        d = rdMolDraw2D.MolDraw2DSVG(300, 220)
        d.DrawMolecule(m); d.FinishDrawing()
        svg = d.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>", "")
        v = "✅ mass-verified" if r.get("verified") else (
            "unverified" if r.get("obs_mh") is None else "✗ mass mismatch")
        meta = " · ".join(x for x in [
            _html.escape(str(r.get("patent", ""))), _html.escape(str(r.get("example", ""))),
            (f"MW {r.get('mw')}" if r.get("mw") else ""),
            (f"recruiter {_html.escape(r['recruiter_e3'])}" if r.get("recruiter_e3") else ""),
        ] if x)
        act = _html.escape(r.get("activity_str", "") or "")
        hay = _html.escape(" ".join(str(r.get(k, "")) for k in
                                    ("patent", "example", "recruiter_e3", "activity_str", "smiles")).lower())
        sortkey = r.get("mw") or 0
        cards.append(
            f'<div class="card" data-hay="{hay}" data-mw="{sortkey}" '
            f'data-ver="{1 if r.get("verified") else 0}">'
            f'<div class="svg">{svg}</div>'
            f'<div class="meta">{meta}</div>'
            f'<div class="badge {"ok" if r.get("verified") else "no"}">{v}</div>'
            + (f'<div class="act">{act}</div>' if act else "")
            + f'<input class="smi" readonly value="{_html.escape(r["smiles"])}">'
            f'</div>')
    doc = _HTML_TMPL.replace("__TITLE__", _html.escape(title)) \
                    .replace("__N__", str(len(cards))) \
                    .replace("__CARDS__", "\n".join(cards))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(doc)
    return len(cards)


_HTML_TMPL = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
 :root{color-scheme:light dark}
 body{font:14px/1.45 system-ui,sans-serif;margin:0;padding:1rem;background:#fafafa;color:#111}
 @media(prefers-color-scheme:dark){body{background:#15161a;color:#e8e8ea}
   .card{background:#1e1f25;border-color:#2b2d36}.smi{background:#111;color:#ddd;border-color:#333}}
 h1{font-size:1.15rem;margin:.2rem 0}
 .bar{position:sticky;top:0;background:inherit;padding:.5rem 0;display:flex;gap:.6rem;align-items:center;flex-wrap:wrap}
 .bar input,.bar select{padding:.4rem .5rem;border:1px solid #ccc;border-radius:6px;font:inherit}
 #q{flex:1;min-width:180px}
 .grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(320px,1fr));gap:.8rem;margin-top:.6rem}
 .card{border:1px solid #e3e3e6;border-radius:10px;padding:.6rem;background:#fff;display:flex;flex-direction:column;gap:.4rem}
 .svg svg{width:100%;height:auto}
 .meta{font-size:.82rem;opacity:.8}
 .badge{font-size:.72rem;font-weight:600;align-self:flex-start;padding:.1rem .5rem;border-radius:999px}
 .badge.ok{background:#d8f5de;color:#136a2e}.badge.no{background:#f0e6c8;color:#6a4e13}
 .act{font-size:.8rem;font-weight:600}
 .smi{font:12px ui-monospace,monospace;border:1px solid #ddd;border-radius:6px;padding:.3rem;width:100%;box-sizing:border-box}
 .count{opacity:.7;font-size:.85rem}
</style></head><body>
<h1>__TITLE__</h1>
<div class="bar">
 <input id="q" placeholder="filter: patent, example, recruiter, activity, SMILES…">
 <label><input type="checkbox" id="vonly"> verified only</label>
 <select id="sort"><option value="doc">order: as in patent</option>
  <option value="mw">MW ↑</option><option value="mwd">MW ↓</option></select>
 <span class="count"><span id="shown">__N__</span>/__N__</span>
</div>
<div class="grid" id="grid">
__CARDS__
</div>
<script>
 const grid=document.getElementById('grid'),cards=[...grid.children];
 const q=document.getElementById('q'),vonly=document.getElementById('vonly'),
       sort=document.getElementById('sort'),shown=document.getElementById('shown');
 function apply(){
   const t=q.value.trim().toLowerCase(),vo=vonly.checked;let n=0;
   for(const c of cards){
     const ok=(!t||c.dataset.hay.includes(t))&&(!vo||c.dataset.ver==='1');
     c.style.display=ok?'':'none';if(ok)n++;}
   shown.textContent=n;
   let s=[...cards];const m=c=>parseFloat(c.dataset.mw)||0;
   if(sort.value==='mw')s.sort((a,b)=>m(a)-m(b));
   else if(sort.value==='mwd')s.sort((a,b)=>m(b)-m(a));
   for(const c of s)grid.appendChild(c);
 }
 q.oninput=vonly.onchange=sort.onchange=apply;apply();
</script>
</body></html>"""
