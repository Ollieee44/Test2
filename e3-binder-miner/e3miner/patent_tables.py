"""Extract the biological-activity TABLE from a patent PDF.

Degrader patents commonly publish per-example potency as a *table* that the
plain-text feeds (SureChEMBL / Google Patents) drop -- either because it is a
page image, or because the tabular layout is lost in linearised text. This module
reads the table straight from the PDF and returns structured activity rows, keyed
by EXAMPLE number so they can be merged onto the reconstructed structures.

Two tactics, tried per candidate page:

  1. VECTOR -- ``pymupdf`` ``page.find_tables()`` (and a reading-order text
     fallback). Exact, no OCR, for born-digital PDFs. The STAT6-VHL patent's
     "Table 1" is read this way.
  2. OCR -- when a page carries no usable text layer (scanned/raster), render the
     table region to an image and run Tesseract over it. Needs ``pytesseract``
     (+ the ``tesseract`` binary); skipped with a note when unavailable.

Activity comes in two shapes, both handled:

  * NUMERIC  -- columns like ``Example | DC50 (nM) | Dmax (%)``; values parsed
    from the header.
  * CATEGORICAL -- a potency bin per example with a per-patent legend. The bin is
    either a LETTER grade (``A/B/C/D/E``) or a SYMBOL bucket (``+``/``++``/``+++``,
    with ``+/-`` or ``±`` for weak/inactive) -- both conventions are common across
    degrader patents and both are recognised. The legend
    ("A = DC50 < 50 nM and Dmax > 90%", "+++ = DC50 < 100 nM", ...) is parsed from
    the page and each bin is decoded to its DC50/Dmax range. The patent publishes
    only the bin, so the bin + range is the most that exists to recover.

Each detected table region is also cropped to a PNG ("the table as an image")
when an output directory is given.

Everything here is optional: it needs ``pymupdf`` for any PDF work and Tesseract
only for the OCR fallback. ``extract_tables`` reports itself unavailable (rather
than raising) when a dependency is missing, so the base scan is never affected.
"""

from __future__ import annotations

import logging
import re

log = logging.getLogger("e3miner.patent_tables")

_METRICS = ("DC50", "IC50", "EC50", "Dmax", "Kd", "Ki", "pIC50",
            # p-scaled (negative-log) variants: unitless, higher = more potent
            "pDC50", "pEC50", "pDmax", "pKd", "pKi")
_GRADES = ("A", "B", "C", "D", "E")

# A categorical potency bin is either a LETTER grade (A/B/C/D/E) or a SYMBOL bucket
# -- the +, ++, +++(+) and +/- (= ±) convention many degrader patents use instead.
# One matcher recognises both; _norm_grade canonicalises the token used as the key.
_GRADE_RE = re.compile(r"^(?:[A-E]|\+{1,4}|\u00b1|\+\s*/\s*[-\u2212])$")


def _is_grade(s: str) -> bool:
    return bool(_GRADE_RE.match(s.strip()))


def _norm_grade(s: str) -> str:
    """Canonical key for a categorical bin: upper-cased letter, the plus string as
    written (+, ++, +++), and ± / '+ / -' both folded to '+/-'."""
    s = s.strip().replace("\u2212", "-").replace(" ", "")
    if s in ("\u00b1", "+/-"):
        return "+/-"
    return s.upper() if s.isalpha() else s


# a legend line:  "A = Compounds with DCso < 50 nM and Dmax > 90%"  or
#                 "+++ = DC50 < 100 nM"  /  "++  0.1-1 uM"  (symbol buckets)
# ("DCso"/"DC50" subscript tolerated; metric/relation/value/unit captured loosely).
# The = / : separator is optional for symbol buckets (patents often drop it); the
# mandatory unit in the description plus _RANGE downstream keep prose out.
_INACTIVE = r"inactive|no\s*(?:activity|degradation)|not\s*active|n/?a\b"
# longer symbol tokens (+/- , ±) must precede \+{1,4} so '+/-' is not eaten as '+'
_LEGEND_LINE = re.compile(
    r"^\s*(?P<grade>[A-E]|\u00b1|\+\s*/\s*[-\u2212]|\+{1,4})\s*[=:]?\s*"
    r"(?P<desc>.*(?:nM|\u00b5M|\u03bcM|uM|pM|mM|%|" + _INACTIVE + r").*)$", re.I)
# a two-sided range with the unit at the end: 'DC50 0.1-1 uM' / '10 - 100 nM'
_RANGE2 = re.compile(
    r"(?P<metric>DC\s?50|DCso|IC\s?50|EC\s?50|Dmax|Kd|Ki)\s*(?:of|[:=])?\s*"
    r"(?P<lo>\d+(?:\.\d+)?)\s*[-\u2013\u2014]\s*(?P<hi>\d+(?:\.\d+)?)\s*"
    r"(?P<unit>nM|\u00b5M|\u03bcM|uM|pM|mM|%)", re.I)
_RANGE = re.compile(
    r"(?P<metric>DC\s?50|DCso|IC\s?50|EC\s?50|Dmax|Kd|Ki)\s*"
    r"(?P<rel>[<>\u2264\u2265~=]|\bof\b)?\s*(?P<val>\d+(?:\.\d+)?)\s*"
    r"(?P<unit>nM|\u00b5M|\u03bcM|uM|pM|mM|%)", re.I)


# a publication number embedded in a filename: 2-letter country + >=5 digits +
# optional kind code, e.g. WO2026215237A1, US10787443B2, EP1234567B1. The kind
# code is a letter followed by 1-2 digits (A1, B2, U1), or a lone trailing letter
# (A, B) -- but NOT the first letter of a following word, so a document-type token
# run onto the number by separator-stripping ('WO2025101942-PAMPH-...' ->
# 'WO2025101942PAMPH...') does not turn into a bogus 'WO2025101942P'.
_PN_IN_NAME = re.compile(
    r"([A-Z]{2}\d{5,}(?:[A-Z]\d{1,2}|[A-Z](?![A-Z\d]))?)", re.I)


def patent_number_from_filename(name: str) -> str | None:
    """Best-effort publication number parsed from a PDF filename. Returns the
    (upper-cased) number, or None when the name carries no recognisable one.
    Tolerates prefixes/suffixes, e.g. '7ffb-WO2026215237A1_almirall.pdf'."""
    from pathlib import Path
    stem = re.sub(r"[^A-Za-z0-9]+", "", Path(name).stem).upper()
    m = _PN_IN_NAME.search(stem)
    return m.group(1).upper() if m else None


def discover_pdfs(directory) -> list[tuple[str, str]]:
    """List ``(patent_number, path)`` for every ``*.pdf`` in ``directory`` whose
    filename carries a recognisable publication number, sorted by number. PDFs
    with no parseable number are skipped. Returns [] when the directory is absent
    or empty."""
    from pathlib import Path
    d = Path(directory)
    if not d.is_dir():
        return []
    out = []
    for p in sorted(d.iterdir()):
        if p.suffix.lower() != ".pdf":
            continue
        pn = patent_number_from_filename(p.name)
        if pn:
            out.append((pn, str(p)))
    out.sort(key=lambda t: t[0])
    return out


def pymupdf_available() -> bool:
    try:
        import pymupdf  # noqa: F401
        return True
    except Exception:                                   # noqa: BLE001
        return False


def ocr_available() -> bool:
    try:
        import pytesseract
        pytesseract.get_tesseract_version()
        return True
    except Exception:                                   # noqa: BLE001
        return False


# patent furniture (running headers / bare page numbers) that interrupts a name
# where it wraps across a page break
_FURNITURE = re.compile(
    r"(?m)^\s*(?:WO\s*20\d{2}/\d+|PCT/\w+\d{4}/\d+|\d{1,4})\s*$")
_EX_HEAD_PDF = re.compile(r"(?im)^\s*Example\s+(\d+)\s*$")
# a name ends where synthesis prose / analytics / the next header begins
_NAME_END = re.compile(
    r"(?i)(?:^|\n)\s*(?:To a |To an |A solution|A mixture|Step\s*\d|MS\b|"
    r"[0-9.]+\s*\(|1H[\s-]*NMR|Prep-?\s*HPLC|SFC\b|Obtained|Prepared|"
    r"The title|Following|Intermediate|Instrument|Column|Mobile phase|"
    r"Example\s+\d)")


def example_names_from_pdf(pdf_path: str) -> dict[int, str]:
    """Read the PDF *text layer* and return ``{example_number: name}`` — the
    (still possibly OCR-mangled) chemical name that follows each ``Example N``
    header, de-hyphenated across line and page breaks. A second, independent text
    source for reconstruction; empty when PyMuPDF is unavailable or the PDF has no
    text layer. The longest candidate wins when a number heads more than one block
    (a definition plus a later characterisation re-run)."""
    if not pymupdf_available():
        return {}
    import pymupdf
    try:
        doc = pymupdf.open(pdf_path)
    except Exception as e:                              # noqa: BLE001
        log.debug("pymupdf open %s failed: %s", pdf_path, e)
        return {}
    try:
        text = "\n".join(doc[i].get_text() for i in range(doc.page_count))
    finally:
        doc.close()
    out: dict[int, str] = {}
    for m in _EX_HEAD_PDF.finditer(text):
        num = int(m.group(1))
        tail = text[m.end():m.end() + 1600]
        end = _NAME_END.search(tail)
        chunk = tail[:end.start()] if end else tail[:400]
        chunk = _FURNITURE.sub(" ", chunk)
        # join a soft hyphenation (word split across lines: "dihy-\ndropyrimidine")
        # but keep a real locant hyphen that happens to fall at a line end
        # ("pyrrolidine-\n2-carboxamide"); remaining newlines become spaces, which
        # deobfuscate() collapses out of the (space-free) systematic name.
        chunk = re.sub(r"-\n(?=[A-Za-z])", "", chunk).replace("\n", " ")
        name = chunk.strip()
        if len(name) > len(out.get(num, "")):
            out[num] = name
    return out


def _norm_metric(s: str) -> str:
    """Canonical metric name from a header/legend token, tolerating a trailing unit
    in parens: 'DC50 (nM)' / 'DCso' / 'Dmax(%)' all normalise to the metric alone."""
    s = re.sub(r"\s+", "", s).upper().replace("DCSO", "DC50")
    # p-prefixed log metrics (pDC50 = -log10 DC50) are matched before their bases
    m = re.search(r"PDC50|PEC50|PIC50|PDMAX|PKD|PKI|DC50|IC50|EC50|DMAX|KD|KI", s)
    key = m.group(0) if m else s
    return {"DC50": "DC50", "IC50": "IC50", "EC50": "EC50", "DMAX": "Dmax",
            "KD": "Kd", "KI": "Ki", "PIC50": "pIC50", "PDC50": "pDC50",
            "PEC50": "pEC50", "PDMAX": "pDmax", "PKD": "pKd", "PKI": "pKi"}.get(key, key)


def _header_unit(s: str) -> str:
    """The measurement unit carried in a column header, e.g. 'DC50 (nM)' -> 'nM'."""
    m = re.search(r"(nM|\u00b5M|\u03bcM|uM|pM|mM|%)", s or "", re.I)
    return m.group(1) if m else ""


def parse_legend(text: str) -> dict[str, dict]:
    """Parse an ``A/B/C/D`` grade legend into ``{grade: {desc, dc50_nM, dmax_pct,
    ...}}``. Returns {} when the page carries no such legend."""
    legend: dict[str, dict] = {}
    for line in text.splitlines():
        m = _LEGEND_LINE.match(line.strip())
        if not m:
            continue
        desc = re.sub(r"\s+", " ", m.group("desc")).strip()
        entry = {"desc": desc}
        got = False
        seen: set[str] = set()
        _KEY = {"DC50": "dc50_nM", "Dmax": "dmax_pct", "IC50": "ic50_nM",
                "EC50": "ec50_nM"}

        def _fold(val, unit, key):                      # fold a legend value to nM
            if not key.endswith("_nM"):
                return val
            mult = {"nM": 1, "uM": 1e3, "\u00b5M": 1e3, "\u03bcM": 1e3,
                    "mM": 1e6, "pM": 1e-3}.get(unit, 1)
            return f"{float(val) * mult:g}"

        for r in _RANGE2.finditer(desc):                # two-sided ranges first
            key = _KEY.get(_norm_metric(r.group("metric")))
            if key and key not in seen:
                lo = _fold(r.group("lo"), r.group("unit"), key)
                hi = _fold(r.group("hi"), r.group("unit"), key)
                entry[key] = f"{lo}-{hi}"
                seen.add(key)
                got = True
        for r in _RANGE.finditer(desc):                 # single bounds otherwise
            key = _KEY.get(_norm_metric(r.group("metric")))
            if key and key not in seen:
                rel = (r.group("rel") or "").replace("of", "").strip() or "="
                entry[key] = f"{rel}{_fold(r.group('val'), r.group('unit'), key)}"
                seen.add(key)
                got = True
        # with the separator now optional, accept a line only when it carries an
        # explicit '=' / ':' OR we actually parsed a metric range -- so a prose line
        # that merely starts with a grade letter and mentions a unit is not a legend.
        has_sep = bool(re.match(r"^\s*(?:[A-E]|\+{1,4}|\u00b1|\+\s*/\s*[-\u2212])"
                                r"\s*[=:]", line.strip()))
        if has_sep or got:
            legend[_norm_grade(m.group("grade"))] = entry
    return legend


def _table_page_indices(doc) -> list[int]:
    """Pages that look like an activity table: a cluster of grades or numeric
    potency values alongside example numbers."""
    out = []
    for i in range(doc.page_count):
        t = doc[i].get_text()
        grades = len(re.findall(r"(?m)^(?:[A-E]|\+{1,4}|\u00b1)$", t))
        nums = len(re.findall(r"(?m)^\d{1,3}$", t))
        vals = len(re.findall(r"\d+(?:\.\d+)?\s*(?:nM|\u00b5M|uM|pM)", t))
        metric = re.search(r"DC\s?50|DCso|IC\s?50|Dmax", t, re.I)
        # a born-digital numeric table carries its unit in the column header
        # ('DC50 (nM)') and bare numbers in the cells, so 'vals' (inline number+unit)
        # is 0: catch it on a unit-bearing metric header plus a column of example rows.
        header_metric = re.search(
            r"(?:DC\s?50|DCso|IC\s?50|EC\s?50|Dmax|Kd|Ki|pIC50)\s*[(\[]?\s*"
            r"(?:nM|\u00b5M|\u03bcM|uM|pM|mM|%)", t, re.I)
        # p-scaled columns are unitless, so they carry no unit for header_metric to
        # anchor on; the distinctive 'pDC50/pEC50/pKi' token + example rows is enough.
        plog_metric = re.search(r"p(?:DC|IC|EC)\s?50|pDmax|pK[di]", t)
        if ((grades >= 5 and nums >= 5) or (vals >= 4 and metric)
                or (header_metric and nums >= 4) or (plog_metric and nums >= 4)):
            out.append(i)
    return out


def _rows_from_page(page, legend: dict) -> list[dict]:
    """Return activity rows from one page. Vector first, text fallback."""
    rows: list[dict] = []

    def emit(ex, cat=None, numeric=None):
        if ex is None:
            return
        row = {"example": int(ex)}
        if cat:
            g = _norm_grade(cat)
            if g in (legend or {}):
                row["category"] = g
                row.update({k: v for k, v in legend[g].items()})
            elif _is_grade(cat):
                row["category"] = g
        if numeric:
            row.update(numeric)
        if "category" in row or numeric:
            rows.append(row)

    tf = page.find_tables()
    for tb in tf.tables:
        data = tb.extract()
        raw_header = [c or "" for c in (data[0] if data else [])]
        # j -> (metric, header unit); the unit is re-attached to bare numeric cells
        metric_cols = {j: (_norm_metric(raw_header[j]), _header_unit(raw_header[j]))
                       for j in range(len(raw_header))
                       if _norm_metric(raw_header[j]) in _METRICS}
        for r in (data[1:] if metric_cols else data):
            cells = [(c or "").strip() for c in r]
            nonempty = [c for c in cells if c]
            if not nonempty or not cells[0].strip().isdigit():
                continue
            ex = cells[0].strip()
            if metric_cols:
                num = {}
                for j, (met, unit) in metric_cols.items():
                    if j < len(cells) and cells[j]:
                        v = cells[j].strip()
                        # attach the header unit to a bare number ('3.2' -> '3.2 nM'),
                        # but leave a cell that already carries a unit/symbol as-is.
                        num[met] = (f"{v} {unit}" if unit and re.fullmatch(
                            r"[<>~=\u2264\u2265]?\d+(?:\.\d+)?", v) else v)
                emit(ex, numeric=num or None)
            elif len(nonempty) >= 2 and _is_grade(nonempty[1]):
                emit(ex, cat=nonempty[1])
    if rows:
        return rows

    # fallback: interleave bare number lines with the grade lines (reading order)
    lines = [ln.strip() for ln in page.get_text().splitlines() if ln.strip()]
    nums = [ln for ln in lines if re.fullmatch(r"\d{1,3}", ln)]
    cats = [ln for ln in lines if _is_grade(ln)]
    if len(nums) >= 5 and abs(len(nums) - len(cats)) <= 2:
        for n, c in zip(nums, cats):
            emit(n, cat=c)
    return rows


def _ocr_rows(page, legend: dict):
    """OCR fallback for a raster table page. Returns (rows, note)."""
    try:
        import io

        import pymupdf  # noqa: F401
        import pytesseract
        from PIL import Image
    except Exception as e:                              # noqa: BLE001
        return [], f"OCR unavailable: {e}"
    pix = page.get_pixmap(dpi=300)
    img = Image.open(io.BytesIO(pix.tobytes("png")))
    text = pytesseract.image_to_string(img)
    rows, lines = [], [ln.strip() for ln in text.splitlines() if ln.strip()]
    for ln in lines:                                    # "123  B" / "123 +++" / "123 500 92"
        m = re.match(r"^(\d{1,3})\s+([A-E]|\+{1,4})(?:\s|$)", ln)
        if m:
            g = _norm_grade(m.group(2))
            if not legend or g in legend:
                r = {"example": int(m.group(1)), "category": g}
                r.update(legend.get(g, {}))
                rows.append(r)
    return rows, ("ocr" if rows else "ocr: no rows parsed")


def extract_tables(pdf_path: str, out_dir=None, crop: bool = True) -> dict:
    """Extract per-example activity from a patent PDF.

    Returns a dict::

        {available, reason?, source, pages, legend, rows, by_example, images}

    ``by_example`` maps ``int -> row`` for a direct join onto reconstructed
    structures. ``images`` lists cropped table-region PNGs (when ``out_dir`` and
    ``crop``). Never raises for a missing optional dependency -- it reports
    ``available: False`` instead."""
    result = {"available": False, "source": None, "pages": [], "legend": {},
              "rows": [], "by_example": {}, "images": []}
    if not pymupdf_available():
        result["reason"] = "pymupdf not installed (pip install pymupdf)"
        return result
    import pymupdf
    try:
        doc = pymupdf.open(pdf_path)
    except Exception as e:                              # noqa: BLE001
        result["reason"] = f"could not open PDF: {type(e).__name__}: {e}"[:160]
        return result

    pages = _table_page_indices(doc)
    if not pages:
        result.update(available=True, reason="no activity table located")
        return result

    # legend: scan the candidate pages and the one just before (legends often
    # sit at the top of the first table page or its lead-in page).
    legend: dict = {}
    for i in {max(0, pages[0] - 1), *pages}:
        legend.update(parse_legend(doc[i].get_text()))

    rows, seen, source, used_pages = [], set(), "vector", []
    from pathlib import Path
    out = Path(out_dir) if out_dir else None
    if out:
        out.mkdir(parents=True, exist_ok=True)
    for i in pages:
        page = doc[i]
        page_rows = _rows_from_page(page, legend)
        if not page_rows and not page.get_text().strip():   # raster page
            page_rows, note = _ocr_rows(page, legend)
            if page_rows:
                source = "ocr"
                log.info("page %d via %s", i + 1, note)
        new = 0
        for r in page_rows:
            if r["example"] in seen:
                continue
            seen.add(r["example"])
            r["page"] = i + 1
            rows.append(r)
            new += 1
        if new:
            used_pages.append(i + 1)
        # crop only pages that actually contributed table rows (skip prose pages
        # the density heuristic flagged but that hold no table)
        if out and crop and new:
            tf = page.find_tables()
            clip = tf.tables[0].bbox if tf.tables else page.rect
            name = out / f"table_p{i + 1}.png"
            page.get_pixmap(dpi=200, clip=clip).save(str(name))
            result["images"].append(str(name))

    rows.sort(key=lambda r: r["example"])
    result.update(available=True, source=source, pages=used_pages,
                  legend=legend, rows=rows,
                  by_example={r["example"]: r for r in rows})
    if not rows:
        result["reason"] = "table pages found but no rows parsed"
    return result


def activity_label(row: dict) -> str:
    """One-line activity label for a table row: the numeric reading if present,
    else the grade with its decoded range."""
    nums = [f"{m}={row[k]}" for m, k in (("DC50", "DC50"), ("IC50", "IC50"),
            ("EC50", "EC50"), ("Dmax", "Dmax"), ("Ki", "Ki"), ("Kd", "Kd"),
            ("pIC50", "pIC50"), ("pDC50", "pDC50"), ("pEC50", "pEC50"),
            ("pDmax", "pDmax"), ("pKd", "pKd"), ("pKi", "pKi")) if row.get(k)]
    if nums:
        return "; ".join(nums)
    cat = row.get("category")
    if not cat:
        return ""
    rng = []
    if row.get("dc50_nM"):
        rng.append(f"DC50{row['dc50_nM']} nM")
    if row.get("dmax_pct"):
        rng.append(f"Dmax{row['dmax_pct']}%")
    return f"{cat} ({'; '.join(rng)})" if rng else cat
