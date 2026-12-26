"""Layer-2b (optional): read a patent's EXAMPLE *structure drawings* straight off
the page with chemical-structure image recognition, as a THIRD reconstruction
source independent of the name text.

The name-based reconstruction in :mod:`reconstruct` goes through the lossiest
possible channel -- OCR of an obfuscated IUPAC *name*. When a patent prints the
2D structure *drawing* for an example, that drawing is the ground truth and never
passed through name-OCR at all. This module extracts the structure images a PDF
embeds, recognises each with an image-to-SMILES model, maps it to its EXAMPLE
number, and hands the SMILES back to :func:`reconstruct.reconstruct_patent`,
where the patent's own reported mass still gates whether it is trusted.

It is deliberately an *optional* layer, like OPSIN and RDKit before it:

* The recogniser (DECIMER, a TensorFlow model) is heavy and import-gated. When it
  is not installed, :func:`example_smiles_from_pdf` returns ``{}`` with no error
  and the pipeline runs exactly as before.
* Only *embedded* structure images are read. Many patents (including fully
  scanned ones, where every page is a single full-page raster) carry no separate
  structure XObjects -- there, this correctly finds nothing to add. The gain
  shows up on patents that embed per-example drawings or a drawn compound table.

Install the recogniser with ``pip install decimer`` (pulls TensorFlow; the model
weights download on first use).
"""

from __future__ import annotations

import logging
import re

log = logging.getLogger("e3miner.structure_ocr")

_EX_HEAD = re.compile(r"\bExample\s+(\d+)\b", re.I)

# An embedded image is treated as a candidate single-structure drawing only when
# it is neither a tiny glyph/logo nor a near-full-page scan. Fractions are of the
# page area; a per-example structure drawing sits comfortably between.
_MIN_AREA_FRAC = 0.02
_MAX_AREA_FRAC = 0.75
_MIN_PIXELS = 120            # min width/height in px; filters rules, bullets, logos
# A full-page scan is a single very large raster (e.g. 2478x3507 at 300 dpi). A
# single embedded structure drawing is far smaller. Rejecting oversized rasters by
# their pixel dimensions -- which the image list carries for free -- lets us skip
# the costly per-image placement lookup on every page of a fully scanned patent.
_MAX_PIXELS = 1600


def recognizer_available() -> bool:
    """Whether an image-to-SMILES recogniser (DECIMER) can be imported."""
    try:
        import DECIMER  # noqa: F401
        return True
    except Exception:        # noqa: BLE001
        return False


def pymupdf_available() -> bool:
    try:
        import pymupdf  # noqa: F401
        return True
    except Exception:        # noqa: BLE001
        return False


def _example_headers_on_page(page) -> list[tuple[float, int]]:
    """Sorted ``[(y_top, example_number), ...]`` for every 'Example N' line on the
    page, so an image can be attached to the header above it."""
    out = []
    try:
        d = page.get_text("dict")
    except Exception:        # noqa: BLE001
        return out
    for blk in d.get("blocks", []):
        for ln in blk.get("lines", []):
            s = "".join(sp.get("text", "") for sp in ln.get("spans", []))
            m = _EX_HEAD.search(s)
            if m:
                out.append((ln["bbox"][1], int(m.group(1))))
    out.sort()
    return out


def extract_structure_images(pdf_path) -> list[dict]:
    """Pull candidate per-structure images out of a PDF, each tagged with the
    EXAMPLE number it most likely belongs to.

    Returns ``[{"example": int|None, "png": bytes}, ...]``. An image is kept only
    when its on-page size is in the single-structure band (not a glyph, not a
    full-page scan). The EXAMPLE number is the header at or above the image on its
    page, else the most recent header seen on an earlier page (drawings often sit
    just under their header). Needs PyMuPDF; returns ``[]`` without it.
    """
    if not pymupdf_available():
        return []
    import pymupdf
    out = []
    try:
        doc = pymupdf.open(str(pdf_path))
    except Exception as e:   # noqa: BLE001
        log.warning("cannot open PDF for image OCR: %s", e)
        return []
    running = None                          # last example header seen so far
    for page in doc:
        page_area = abs(page.rect.width * page.rect.height) or 1.0
        # the cheap test first: is there any structure-sized image at all? On a
        # fully scanned patent (every page one full-page raster) this skips the
        # whole page without touching the text layer, so the pass stays fast.
        sized = []
        for img in page.get_images(full=True):
            px_w, px_h = img[2], img[3]      # pixel dimensions, free from the list
            if min(px_w, px_h) < _MIN_PIXELS or max(px_w, px_h) > _MAX_PIXELS:
                continue                     # tiny glyph, or an oversized page scan
            try:
                bbox = page.get_image_bbox(img)
            except Exception:                # noqa: BLE001
                bbox = None
            if bbox is None:
                continue
            w, h = abs(bbox.width), abs(bbox.height)
            frac = (w * h) / page_area
            if frac < _MIN_AREA_FRAC or frac > _MAX_AREA_FRAC:
                continue                     # glyph/logo, or a full-page scan
            if w < _MIN_PIXELS or h < _MIN_PIXELS:
                continue
            sized.append((img, bbox))
        if not sized:
            continue                         # nothing to recognise on this page
        # only now (a page with a real drawing) read the precise header positions
        headers = _example_headers_on_page(page)
        if headers:
            running = headers[-1][1]
        for img, bbox in sized:
            # which example header sits at or above this image on the page?
            ex = running
            for y, n in headers:
                if y <= bbox.y0 + 2:
                    ex = n
            try:
                pix = pymupdf.Pixmap(doc, img[0])
                if pix.n - pix.alpha >= 4:   # CMYK -> RGB
                    pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
                png = pix.tobytes("png")
            except Exception as e:           # noqa: BLE001
                log.debug("pixmap failed: %s", e)
                continue
            out.append({"example": ex, "png": png})
    return out


def _canonical(smiles: str) -> str:
    """RDKit-canonical SMILES, or '' if unparseable. Keeps only recognitions that
    are at least valid molecules before the mass gate ever sees them."""
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(m) if m is not None else ""
    except Exception:        # noqa: BLE001
        return smiles or ""


def example_smiles_from_pdf(pdf_path, limit: int | None = None) -> dict:
    """Map ``{example_number: SMILES}`` read from the PDF's structure *drawings*.

    Extracts candidate structure images, recognises each with DECIMER, keeps the
    valid ones, and returns the SMILES per EXAMPLE number. Returns ``{}`` (no
    error) when the recogniser is unavailable or the PDF embeds no structure
    drawings -- the caller then simply has no third source for that patent.

    ``limit`` caps how many images are recognised (recognition is ~seconds each).
    """
    if not recognizer_available():
        log.info("image OCR skipped: DECIMER recogniser not installed")
        return {}
    imgs = extract_structure_images(pdf_path)
    if not imgs:
        return {}
    if limit:
        imgs = imgs[:limit]
    import os
    import tempfile
    from DECIMER import predict_SMILES
    out: dict[int, str] = {}
    for rec in imgs:
        ex = rec["example"]
        if ex is None:
            continue
        fd, tmp = tempfile.mkstemp(prefix="e3ocr_", suffix=".png")
        try:
            with os.fdopen(fd, "wb") as fh:
                fh.write(rec["png"])
            raw = predict_SMILES(tmp)
        except Exception as e:               # noqa: BLE001
            log.debug("DECIMER failed on example %s: %s", ex, e)
            continue
        finally:
            try:
                os.unlink(tmp)
            except OSError:
                pass
        smi = _canonical(raw)
        if smi and ex not in out:            # first drawing per example wins
            out[ex] = smi
    log.info("image OCR recognised %d structure(s)", len(out))
    return out


def read_image_smiles(image_bytes: bytes) -> str | None:
    """Recognise a single-molecule structure DRAWING (PNG/TIF/... bytes) to a
    canonical SMILES with DECIMER. Returns None when the recogniser is unavailable or
    recognition fails. ALWAYS mass-gate the result before trusting it -- recognisers
    do err, and a wrong-but-plausible SMILES is worse than none."""
    if not recognizer_available():
        return None
    import io
    import os
    import tempfile
    try:
        from PIL import Image
        img = Image.open(io.BytesIO(image_bytes)).convert("RGB")
    except Exception as e:                   # noqa: BLE001
        log.debug("image decode failed: %s", e)
        return None
    from DECIMER import predict_SMILES
    fd, tmp = tempfile.mkstemp(prefix="e3ocr_", suffix=".png")
    try:
        os.close(fd)
        img.save(tmp, "PNG")
        raw = predict_SMILES(tmp)
    except Exception as e:                   # noqa: BLE001
        log.debug("DECIMER failed: %s", e)
        return None
    finally:
        try:
            os.unlink(tmp)
        except OSError:
            pass
    return _canonical(raw) or None


def smiles_from_image(image_bytes: bytes, obs_mh: float | None = None,
                      tol: float = 0.6) -> dict:
    """Recognise a drawing and mass-gate it. Returns ``{"smiles", "calc_mh",
    "verified", "recogniser"}`` -- ``smiles`` None on failure; ``verified`` True only
    when a reported mass is supplied and the recognised structure's [M+H]+ matches
    within ``tol``."""
    smi = read_image_smiles(image_bytes)
    out = {"smiles": smi, "calc_mh": None, "verified": False, "recogniser": "decimer"}
    if not smi:
        return out
    try:
        from . import reconstruct as _rc
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
        m = Chem.MolFromSmiles(smi)
        if m is not None:
            out["calc_mh"] = round(rdMolDescriptors.CalcExactMolWt(m) + _rc.PROTON, 3)
        if obs_mh is not None and m is not None:
            out["verified"] = abs(out["calc_mh"] - obs_mh) <= tol
    except Exception:                        # noqa: BLE001
        pass
    return out
