"""Layer-3 (optional): per-example activity GRADES from a patent's embedded TABLE
IMAGES.

Some degrader patents (e.g. WO2025101942A1) print their potency table as a raster
IMAGE inside otherwise-text content, writing only the grade LEGEND as prose:

    "In Table 3, column DC50, an 'A' denotes DC50 < 10 nM; a 'B' denotes
     10 nM <= DC50 < 100 nM; ...  In Table 3, column Dmax, an 'A' denotes
     Dmax > 75%; ..."

This module

  1. :func:`parse_prose_legend` - parse that legend into
     ``{metric: {grade: human-readable bound}}``  (deterministic, text-only), and
  2. :func:`ocr_grade_table` - OCR the grade-grid image into rows of
     ``{"example": n, metric: grade}``                     (best-effort),

so a reconstructed compound can carry its DC50 / Dmax grade. OCR of a
low-resolution grade grid is imperfect, so every grid value is flagged
``source="image-ocr"`` and example numbers are cross-checked against the
sequential row order (a read number must agree with its row position).

Optional deps: opencv-python, pytesseract (+ the Tesseract binary) and Pillow.
When any is missing, :func:`activity_from_images` returns ``available=False`` and
the pipeline is unaffected -- exactly like the OPSIN / DECIMER layers.
"""

from __future__ import annotations

import html as _html
import io
import logging
import re

log = logging.getLogger("e3miner.table_activity")


def _clean(s: str) -> str:
    """Unwrap <sub>/<sup> (so 'DC<sub>50</sub>' -> 'DC50'), strip other tags, and
    decode HTML entities (so '&lt;' -> '<' and does not look like a ';' terminator)."""
    s = re.sub(r"<su[bp]>(.*?)</su[bp]>", r"\1", s or "")
    s = re.sub(r"<[^>]+>", " ", s)
    return _html.unescape(s)

# ------------------------------------------------------------------- legend ----

# a 'column <METRIC>,' section introduces the grade definitions for one metric
_COL_SECTION = re.compile(
    r"column\s+(?P<metric>p?[A-Za-z]{2,5}\s?\d{0,2})\s*[,:]?\s*(?P<body>.*?)"
    r"(?=column\s+p?[A-Za-z]{2,5}\s?\d{0,2}\s*[,:]|Table\s+\d|$)",
    re.I | re.S)
# 'an "A" denotes <desc>' / 'a "B" denotes <desc>' / 'D represents <desc>'
_GRADE_DEF = re.compile(
    r"[\"'\u201c\u2018]?(?P<g>[A-G])[\"'\u201d\u2019]?\s+"
    r"(?:denotes?|represents?|indicates?|means?)\s+(?P<desc>[^;.]+)",
    re.I)


def _norm_metric(s: str) -> str:
    s = re.sub(r"\s+", "", s or "").upper().replace("DCSO", "DC50")
    m = re.search(r"PDC50|PIC50|DC50|IC50|EC50|DMAX|KD|KI", s)
    key = m.group(0) if m else s
    return {"DC50": "DC50", "IC50": "IC50", "EC50": "EC50", "DMAX": "Dmax",
            "KD": "Kd", "KI": "Ki", "PDC50": "pDC50", "PIC50": "pIC50"}.get(key, key)


def parse_prose_legend(text: str) -> dict:
    """Parse a prose grade legend into ``{metric: {grade: desc}}``.

    Handles the 'In Table N, column <metric>, an "A" denotes <bound>; ...' form.
    Several tables repeating the same legend are merged (the definitions agree).
    Returns {} when no such legend is present."""
    text = _clean(text)
    out: dict[str, dict] = {}
    for sec in _COL_SECTION.finditer(text):
        metric = _norm_metric(sec.group("metric"))
        if not metric:
            continue
        grades = out.setdefault(metric, {})
        for g in _GRADE_DEF.finditer(sec.group("body")):
            desc = re.sub(r"\s+", " ", g.group("desc")).strip()
            # drop trailing noise ('due to screening parameters') and a leading
            # 'that a' left from 'D represents that a DC50 was not calculated'
            desc = re.sub(r"\s+due to .*$", "", desc, flags=re.I).strip()
            desc = re.sub(r"^that\s+(?:a\s+)?", "", desc, flags=re.I).strip()
            grades.setdefault(g.group("g").upper(), desc)
    # keep only metrics that actually defined grades
    return {k: v for k, v in out.items() if v}


# -------------------------------------------------------------- table images ----

# a 'Table N. <caption>  <img src="...">' pairing: the image right after a caption
_TABLE_IMG = re.compile(
    r"Table\s+(?P<num>\d+)\s*[.:]?\s*(?P<caption>[^<\[]{0,80}?)\s*"
    r"<img[^>]*\bsrc=\"(?P<src>[^\"]+)\"",
    re.I)


def _deps():
    try:
        import cv2, numpy as np, pytesseract           # noqa: F401
        from PIL import Image                           # noqa: F401
        return True
    except Exception as e:                              # noqa: BLE001
        log.info("table_activity image deps unavailable: %s", e)
        return False


def _grid_positions(mask, axis):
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


def ocr_grade_table(image_bytes: bytes, n_value_cols: int = 2,
                    grade_chars: str = "ABCDE") -> list[dict]:
    """OCR a bordered grade grid (first column = example number, the rest single
    letter grades) into ``[{"col0": "3", "cols": ["B","A"]}, ...]`` for the data rows
    (header skipped by the caller). ``grade_chars`` is the OCR whitelist for the grade
    columns -- pass the grades the patent's legend actually defines so tables graded
    beyond A-E are read. Best-effort; returns [] if deps or the grid are missing."""
    if not _deps():
        return []
    import cv2
    import numpy as np
    import pytesseract
    from PIL import Image
    g = np.array(Image.open(io.BytesIO(image_bytes)).convert("L"))
    g = cv2.resize(g, None, fx=2, fy=2, interpolation=cv2.INTER_CUBIC)
    h, w = g.shape
    _, inv = cv2.threshold(g, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    ys = _grid_positions(cv2.morphologyEx(
        inv, cv2.MORPH_OPEN, cv2.getStructuringElement(cv2.MORPH_RECT, (w // 15, 1))), 1)
    xs = _grid_positions(cv2.morphologyEx(
        inv, cv2.MORPH_OPEN, cv2.getStructuringElement(cv2.MORPH_RECT, (1, h // 15))), 0)
    if len(ys) < 3 or len(xs) < 2:
        return []

    def cell(crop, kind):
        if crop.size == 0 or crop.shape[0] < 6 or crop.shape[1] < 6:
            return ""
        _, ci = cv2.threshold(crop, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
        yy, xx = np.where(ci > 0)
        if len(xx):
            crop = crop[max(0, yy.min() - 4):yy.max() + 4,
                        max(0, xx.min() - 4):xx.max() + 4]
        crop = cv2.copyMakeBorder(crop, 12, 12, 12, 12, cv2.BORDER_CONSTANT, value=255)
        crop = cv2.resize(crop, None, fx=2, fy=2, interpolation=cv2.INTER_CUBIC)
        wl, psm = ("0123456789", "--psm 8") if kind == "num" else (grade_chars, "--psm 10")
        t = pytesseract.image_to_string(
            crop, config=f"{psm} -c tessedit_char_whitelist={wl}").strip()
        if kind == "grade":
            t = re.sub(r"(.)\1+", r"\1", t)[:1]
        return t

    rows = []
    for ri in range(len(ys) - 1):
        y0, y1 = ys[ri] + 2, ys[ri + 1] - 2
        col0 = cell(g[y0:y1, xs[0] + 2:xs[1] - 2], "num")
        cols = [cell(g[y0:y1, xs[c] + 2:xs[c + 1] - 2], "grade")
                for c in range(1, min(len(xs) - 1, 1 + n_value_cols))]
        rows.append({"col0": col0, "cols": cols})
    return rows


def _assign_examples(rows: list[dict]) -> list[int | None]:
    """Infer each data row's example number. The read number (when present) must
    agree with its row position for an offset to be trusted; then every row is
    numbered by position. Returns a parallel list of ints (or None if no reliable
    offset could be found)."""
    votes: dict[int, int] = {}
    for i, r in enumerate(rows):
        if r["col0"].isdigit():
            votes[int(r["col0"]) - i] = votes.get(int(r["col0"]) - i, 0) + 1
    if not votes:
        return [None] * len(rows)
    offset, n = max(votes.items(), key=lambda kv: kv[1])
    if n < 2:                                   # need >=2 agreeing anchors
        return [None] * len(rows)
    return [offset + i for i in range(len(rows))]


def activity_from_images(http, text: str, base="https://www.surechembl.org") -> dict:
    """Find graded activity tables that are embedded as images, OCR their grids, and
    return::

        {"available": bool, "reason": str,
         "legend": {metric: {grade: desc}},
         "by_example": {example_no: {metric: grade, ...}},
         "source": "image-ocr", "tables": [table numbers OCR'd]}

    Grades are OCR-derived (flagged by ``source``); the legend is parsed from text.
    Only tables whose prose legend defines grades for a metric are read."""
    legend = parse_prose_legend(text)
    res = {"available": False, "reason": "", "legend": legend,
           "by_example": {}, "source": "image-ocr", "tables": []}
    if not legend:
        res["reason"] = "no graded-table legend in text"
        return res
    if not _deps():
        res["reason"] = "image OCR deps unavailable"
        return res
    metrics = list(legend)                       # column order: as legend lists them
    # Accept exactly the grades each metric's legend DEFINES (so a table graded A-F,
    # or one with a 'not-calculated' code, is captured -- not just a fixed A-E), with
    # A-E as a floor. Single-char keys only, matching the grid OCR.
    allowed = {m: {g.upper() for g in legend.get(m, {}) if len(g) == 1} | set("ABCDE")
               for m in metrics}
    grade_chars = "".join(sorted(set().union(*allowed.values()))) if allowed else "ABCDE"
    by_ex: dict[int, dict] = {}
    for m in _TABLE_IMG.finditer(text):
        # only read a table whose caption region is near a grade legend (degradation
        # tables); a structure/scheme image has no such legend and is skipped.
        src = m.group("src")
        if not src or "imgf" not in src:
            continue
        try:
            r = http.s.get(base + src if src.startswith("/") else src, timeout=60)
            rows = ocr_grade_table(r.content, n_value_cols=len(metrics),
                                   grade_chars=grade_chars)
        except Exception as e:                   # noqa: BLE001
            log.info("table image OCR failed (%s): %s", src, e)
            continue
        # the first grid row is the column header (metric names), not a compound;
        # drop it so example numbering starts at the first real row.
        data = rows[1:] if rows else []
        nums = _assign_examples(data)
        got = 0
        for row, ex in zip(data, nums):
            if ex is None or ex < 1:
                continue
            cell = by_ex.setdefault(ex, {})
            for metric, grade in zip(metrics, row["cols"]):
                # a later table repeats the same compounds at another timepoint;
                # keep the first table's grade rather than overwrite (setdefault).
                if grade in allowed.get(metric, set("ABCDE")):
                    if cell.setdefault(metric, grade) == grade:
                        got += 1
        tnum = int(m.group("num"))
        if got and tnum not in res["tables"]:
            res["tables"].append(tnum)
    res["by_example"] = by_ex
    res["available"] = bool(by_ex)
    if not by_ex:
        res["reason"] = "no example-linked grades recovered from table images"
    return res


def describe_grade(legend: dict, metric: str, grade: str) -> str:
    """'B (10 nM <= DC50 < 100 nM)' from a parsed legend, or just the grade."""
    d = (legend.get(metric) or {}).get(grade)
    return f"{grade} ({d})" if d else grade


def merge_onto_results(results: list[dict], img_act: dict) -> int:
    """Attach image-OCR'd grades to reconstructed EXAMPLE rows by example number.
    Adds ``image_activity`` ({metric: grade}), ``image_activity_str`` (decoded) and
    ``image_activity_source='image-ocr'`` to each matched row. Returns the count
    matched. The flag keeps these visibly distinct from text-parsed activity."""
    legend = img_act.get("legend") or {}
    by_ex = img_act.get("by_example") or {}
    n = 0
    for row in results:
        m = re.search(r"(\d+)", row.get("example", "") or "")
        if not m:
            continue
        cells = by_ex.get(int(m.group(1)))
        if not cells:
            continue
        row["image_activity"] = dict(cells)
        row["image_activity_str"] = "; ".join(
            describe_grade(legend, metric, g) for metric, g in cells.items())
        row["image_activity_source"] = "image-ocr"
        n += 1
    return n
