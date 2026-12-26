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

When a structure-image recogniser (DECIMER, via :mod:`structure_ocr`) IS installed,
:func:`recognise_rgroups` additionally crops each row's variable-group drawing and
reads it to a SMILES fragment; full-molecule enumeration against the shared core is
left to the caller and still mass-gated. Absent the recogniser, the roster (example
+ mass) is still produced, so the compound count is complete even when 4 of them
carry a mass but no structure yet.

Optional deps: opencv-python + pytesseract (+ Tesseract) and Pillow, same as
:mod:`table_activity`; absent any, :func:`extract_roster` returns {}.
"""

from __future__ import annotations

import io
import logging
import re

log = logging.getLogger("e3miner.markush")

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
