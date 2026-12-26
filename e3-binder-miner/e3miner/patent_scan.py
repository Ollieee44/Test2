"""Patent-centric E3 recruiter-warhead scanner.

Given one or more patent publication numbers, report which E3-ligase recruiter
warhead(s) each patent discloses -- the inverse of ``surechembl_discovery`` (which
goes warhead -> patents). This is the step that actually *confirmed* a patent like
WO2026215237A1 (an Almirall STAT6 degrader): its title is "HETEROCYCLIC DERIVATIVE
AND USE THEREOF" and it names no ligase in any searchable field, yet its
description is built on the classic VHL 4-hydroxypyrrolidine-2-carboxamide warhead
and CRBN glutarimide/isoindolinone warheads.

Methodology (deterministic, text-based -- no structure reconstruction needed):

  1. fetch the patent's FULL text (abstract + description + claims). Two sources,
     tried in order:
       a. SureChEMBL  GET /api/patent/get_patent/{ucid}  -- returns the complete
          description, which is where the warhead lives; reliable and primary.
       b. Google Patents page (``patent_text.fetch_text``) as a fallback.
  2. run the OCR/obfuscation-tolerant warhead name-fragment scanner
     (``warhead_scan.scan_document``) over that text. A warhead is a conserved
     pharmacophore that leaves a short, conserved NAME FRAGMENT
     ("hydroxypyrrolidin", "dioxopiperidin", ...), which survives the garbling
     that defeats whole-name reconstruction.

Every hit is a FLAG FOR MANUAL VERIFICATION, not a structural verdict: the scanner
is deliberately tuned to not miss an important VHL/CRBN patent, so it tolerates
some false positives. A ``primary`` signature (the E3-contact core or a named
ligand) is strong on its own; a non-primary one only corroborates.

Note on the SureChEMBL structure index: its per-patent structure-extraction
endpoints (``/api/patent/leadmine`` and ``/api/patent/analyze_sections_with_leadmine``)
were returning HTTP 500 when this module was written, so pulling the exact
extracted structures for a named patent is not currently reliable through the API.
The text scan above does not depend on them.

Optional structure reconstruction: ``--reconstruct`` (or ``analyze(..., reconstruct=
True)``) additionally rebuilds the EXAMPLE structures from their obfuscated names
and mass-verifies each against the patent's reported [M+H]+ -- see
``reconstruct.py``. It needs the optional extras OPSIN (``py2opsin``, + Java) and
RDKit; without them the scan still runs and reconstruction reports itself as not
available. Yield is bounded by source OCR quality, and the mass check is the trust
gate. With ``--pdf`` the PDF's own text layer is used as an independent second
source: it rescues names the HTML OCR mangled and adds EXAMPLEs the feed missed (on
WO2026215237A1, 234 reconstructed from SureChEMBL alone, 281 combined with the PDF).
"""

from __future__ import annotations

import logging
import re

from .surechembl import ucid
from .warhead_scan import scan_document

log = logging.getLogger("e3miner.patent_scan")

_GET_PATENT = "https://www.surechembl.org/api/patent/get_patent/{}"
_SECTION_KEYS = ("title", "abstract_text", "description", "claims")


def _flat(x) -> str:
    """Flatten a SureChEMBL text field (str | list | dict, possibly nested) into
    a single plain string. Title/abstract come as lists of ``{language, text}``."""
    if x is None:
        return ""
    if isinstance(x, str):
        return x
    if isinstance(x, list):
        return " ".join(_flat(e) for e in x)
    if isinstance(x, dict):
        if isinstance(x.get("text"), str):
            return x["text"]
        return " ".join(_flat(v) for v in x.values())
    return str(x)


def _title_of(d: dict) -> str:
    t = d.get("title")
    if isinstance(t, list):
        for e in t:                                   # prefer the English title
            if isinstance(e, dict) and (e.get("language") or "").upper() == "EN" and e.get("text"):
                return e["text"][:300]
    return _flat(t)[:300]


def _assignee_of(d: dict) -> str:
    """Best-effort applicant/assignee name from the patent's parties block."""
    parties = d.get("parties")
    names: list[str] = []

    def walk(node):
        if isinstance(node, dict):
            role = (node.get("party_type") or node.get("type") or node.get("sequence") or "")
            name = node.get("name") or node.get("orgname") or node.get("extracted_name")
            if isinstance(name, dict):
                name = name.get("text") or name.get("name")
            if isinstance(name, str) and name.strip():
                names.append(name.strip())
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)

    walk(parties)
    # de-dupe, keep order
    seen, out = set(), []
    for n in names:
        if n.lower() not in seen:
            seen.add(n.lower())
            out.append(n)
    return "; ".join(out[:3])


def _date_of(d: dict) -> str:
    pd = d.get("published_date") or d.get("pd") or ""
    return str(pd)[:10]


# Publication KIND CODES to try, most common first, when a number arrives WITHOUT
# one -- the usual case for a filename-derived or hand-typed number. SureChEMBL
# (unlike the Google Patents fallback) is keyed by the full UCID incl. kind code and
# is the source that carries the LeadMine structures and the table images the
# reconstruction needs, so resolving the code is what lets a bare number scan fully.
_KIND_CODES = ("A1", "A2", "A", "B1", "B2", "B", "A3", "U1")


def _has_kind(uc: str) -> bool:
    return bool(re.search(r"-[A-Z]\d?$", uc or ""))


def _surechembl_text(http, uc: str):
    """``(text, doc)`` from SureChEMBL for a full UCID, or ``(None, None)``."""
    try:
        d = http.json(_GET_PATENT.format(uc))
    except Exception as e:                              # noqa: BLE001
        log.debug("surechembl get_patent %s failed: %s", uc, e)
        return None, None
    if isinstance(d, dict):
        text = " ".join(p for p in (_flat(d.get(k)) for k in _SECTION_KEYS) if p)
        if text.strip():
            return text, d
    return None, None


def fetch_patent_text(http, patent_number: str):
    """Return ``(text, meta)`` for a publication number. ``meta`` carries the patent
    id, the UCID that actually resolved, title, assignee, date, which source the text
    came from (``surechembl`` / ``google_patents`` / ``none``), the character count,
    and -- on failure -- an actionable ``note``. ``text`` is '' when nothing resolves.

    A number without a kind code (e.g. ``WO2025101942`` from a PDF filename) is
    resolved by trying the common codes against SureChEMBL, so a folder/manual scan
    lands on the rich SureChEMBL source instead of silently dropping to the weaker
    Google Patents text (or nothing)."""
    uc = ucid(patent_number)
    meta = {"patent": patent_number, "ucid": uc, "title": "", "assignee": "",
            "date": "", "text_source": "none", "chars": 0}
    tried = []

    # 1) SureChEMBL, resolving the kind code when the number lacks one.
    if uc:
        candidates = [uc] if _has_kind(uc) else [f"{uc}-{k}" for k in _KIND_CODES]
        for cand in candidates:
            tried.append(cand)
            text, d = _surechembl_text(http, cand)
            if text:
                meta.update(ucid=cand, title=_title_of(d), assignee=_assignee_of(d),
                            date=_date_of(d), text_source="surechembl", chars=len(text))
                return text, meta

    # 2) Google Patents fallback (text only; no LeadMine/images). Try the bare number
    #    and, when no kind code was given, an A1 variant.
    from . import patent_text
    base = (patent_number or "").replace("-", "").replace(" ", "").upper()
    has_kind_plain = bool(re.search(r"\d[A-Z]\d?$", base))
    gp = [base] if has_kind_plain else [base, f"{base}A1"]
    for pn in gp:
        try:
            text = patent_text.fetch_text(http, pn)
        except Exception as e:                          # noqa: BLE001
            log.debug("google patents %s failed: %s", pn, e)
            continue
        if text and text.strip():
            meta.update(ucid=ucid(pn) or meta["ucid"], text_source="google_patents",
                        chars=len(text))
            return text, meta

    # 3) Nothing resolved -- say what was tried and how to fix it.
    hint = base if has_kind_plain else f"{base}A1"
    meta["note"] = (
        "no full text from SureChEMBL or Google Patents"
        + (f" (tried {', '.join(tried[:4])} …)" if tried else "")
        + f". Re-run with the full publication number including its kind code, "
          f"e.g. {hint}.")
    return "", meta


def _merge_table_activity(reconstruction: dict, tables: dict) -> int:
    """Fill each reconstructed structure's activity from the PDF activity table,
    keyed by EXAMPLE number, where the text carried none. Returns how many rows
    gained an activity reading from the table."""
    from . import patent_tables
    by_ex = tables.get("by_example") or {}
    n = 0
    for row in reconstruction.get("results", []):
        m = re.search(r"(\d+)", row.get("example", ""))
        if not m:
            continue
        trow = by_ex.get(int(m.group(1)))
        if not trow:
            continue
        label = patent_tables.activity_label(trow)
        row["activity_category"] = trow.get("category", "")
        if label and not row.get("activity_str"):
            row["activity_str"] = label
            row["activity_source"] = "table"
            n += 1
    return n


def analyze(http, patent_number: str, reconstruct: bool = False,
            pdf: str | None = None, table_crop_dir: str | None = None,
            image_ocr: bool = False, chembl: bool = False) -> dict:
    """Scan one patent; return a flat result dict (see module docstring). With
    ``reconstruct=True`` also attempt to reconstruct the EXAMPLE structures from
    the same full text (optional, needs OPSIN+RDKit) under key ``reconstruction``.
    With ``pdf`` set, additionally extract the per-example biological-activity
    table from that PDF (key ``tables``) and merge its readings onto the
    reconstructed structures by example number. With ``image_ocr=True`` (and a
    ``pdf``), also read the structure *drawings* the PDF embeds as a third
    reconstruction source (needs the DECIMER recogniser; see
    :mod:`structure_ocr`)."""
    text, meta = fetch_patent_text(http, patent_number)
    if not text:
        return {**meta, "flagged": False, "e3": [], "signatures": [],
                "example_counts": {},
                "note": meta.get("note")
                or "no full text available from SureChEMBL or Google Patents"}
    res = scan_document(text)
    sigs = [{"e3": e, "label": lab, "primary": prim}
            for (e, lab, prim) in res.get("signatures", [])]
    out = {**meta, "flagged": res.get("flagged", False), "e3": res.get("e3", []),
           "signatures": sigs, "example_counts": res.get("example_counts", {})}
    if reconstruct:
        # the reconstruction layer is optional and best-effort: never let it take
        # down the (deterministic) base warhead scan.
        try:
            from . import reconstruct as _recon        # lazy: optional deps
            pdf_names = {}
            if pdf:
                # the PDF text layer is a second, independent source: it rescues
                # names the HTML OCR mangled and adds EXAMPLEs the feed missed.
                try:
                    from . import patent_tables
                    pdf_names = patent_tables.example_names_from_pdf(pdf)
                except Exception as e:                  # noqa: BLE001
                    log.warning("PDF name extraction failed for %s: %s", patent_number, e)
            image_smiles = {}
            if pdf and image_ocr:
                # third source: read the structure DRAWINGS the PDF embeds. Heavy
                # and optional (needs DECIMER); never fails the base reconstruction.
                try:
                    from . import structure_ocr
                    image_smiles = structure_ocr.example_smiles_from_pdf(pdf)
                except Exception as e:                  # noqa: BLE001
                    log.warning("image OCR failed for %s: %s", patent_number, e)
            # fourth source: SureChEMBL's own LeadMine structure resolution for the
            # named EXAMPLE compounds (pre-resolved SMILES; still mass-gated).
            leadmine = None
            try:
                from . import patent_leadmine
                leadmine = patent_leadmine.fetch_structures(
                    http, meta.get("ucid") or ucid(patent_number))
                if not leadmine.get("available"):
                    leadmine = None
            except Exception as e:                          # noqa: BLE001
                log.warning("leadmine fetch failed for %s: %s", patent_number, e)
            out["reconstruction"] = _recon.reconstruct_patent(
                text, pdf_names=pdf_names, image_smiles=image_smiles,
                leadmine=leadmine)
            if chembl:
                # link each reconstructed structure to measured ChEMBL bioactivity
                # by InChIKey. Best-effort: never fails the reconstruction.
                try:
                    from . import chembl as _chembl
                    rows = out["reconstruction"].get("results") or []
                    n = _chembl.enrich_rows(http, rows)
                    out["reconstruction"]["chembl_matched"] = n
                except Exception as e:                  # noqa: BLE001
                    log.warning("ChEMBL enrichment failed for %s: %s", patent_number, e)
        except Exception as e:                          # noqa: BLE001
            log.warning("reconstruction failed for %s: %s", patent_number, e)
            out["reconstruction"] = {"available": False,
                                     "reason": f"{type(e).__name__}: {e}"[:200],
                                     "total": 0, "parsed": 0, "mass_checkable": 0,
                                     "mass_verified": 0, "with_activity": 0,
                                     "results": []}
    if pdf:
        # best-effort PDF activity-table layer; never let it fail the base scan
        try:
            from . import patent_tables
            tbl = patent_tables.extract_tables(pdf, out_dir=table_crop_dir)
            out["tables"] = tbl
            rc = out.get("reconstruction")
            if tbl.get("available") and rc and rc.get("results"):
                rc["with_table_activity"] = _merge_table_activity(rc, tbl)
        except Exception as e:                          # noqa: BLE001
            log.warning("table extraction failed for %s: %s", patent_number, e)
            out["tables"] = {"available": False,
                             "reason": f"{type(e).__name__}: {e}"[:200],
                             "rows": [], "by_example": {}, "images": []}
    if reconstruct:
        # Markush roster: examples defined only inside a structure-table image
        # ("Table N. Examples X - Y"), which the name feed and LeadMine never see.
        # OCR their example-number + [M+H] columns so every example is accounted for
        # (structure pending a recogniser). Added BEFORE the activity merge so these
        # rows also pick up their grades.
        try:
            from . import markush
            roster = markush.extract_roster(http, text)
            rc = out.get("reconstruction")
            if roster and rc is not None and rc.get("results") is not None:
                out["markush_roster"] = roster
                rc["markush_added"] = markush.merge_roster(rc["results"], roster)
                rc["total"] = len(rc["results"])
                # reconstruct the image-only structures by mass-gated enumeration
                # against this patent's scaffold (when one is registered in SERIES).
                # Merge any external (config-file) Markush scaffolds first, so a
                # third party can register a patent as data without a code change.
                markush.ensure_config_loaded()
                # Try the raw input, the UCID, and the UCID without separators --
                # SERIES is keyed by the full publication number (e.g.
                # "WO2025101942A1"), so a scan that resolved from a bare
                # "WO2025101942" must also match on the kind-coded form.
                uc = meta.get("ucid") or ""
                ser = next((markush.SERIES[k] for k in
                            (patent_number, uc, uc.replace("-", ""))
                            if k and k in markush.SERIES), None)
                if ser:
                    masses = {ex: info.get("obs_mh") for ex, info in roster.items()}
                    # authoritative: recorded Y1 identity, mass-confirmed; fall back to
                    # ambiguity-aware mass enumeration for examples not yet recorded.
                    assigned = markush.reconstruct_series(ser, masses)
                    disc = markush.enumerate_markush(
                        ser["template"], ser.get("fixed", {}),
                        {ex: m for ex, m in masses.items() if ex not in assigned})
                    assigned.update({ex: a for ex, a in disc.items() if a.get("smiles")})
                    rc["markush_recovered"] = markush.apply_assignments(
                        rc["results"], assigned)
                    # refresh the parsed/verified counts now that rows gained structures
                    rc["parsed"] = sum(1 for r in rc["results"] if r.get("smiles"))
                    rc["mass_verified"] = sum(1 for r in rc["results"] if r.get("verified"))
        except Exception as e:                          # noqa: BLE001
            log.warning("markush roster failed for %s: %s", patent_number, e)
    if reconstruct:
        # image-table activity: patents that print the potency table as an IMAGE
        # with only the grade legend as prose (e.g. WO2025101942A1). Best-effort OCR
        # of the grid, flagged image-ocr; never fails the base scan.
        try:
            from . import table_activity
            img_act = table_activity.activity_from_images(http, text)
            if img_act.get("available"):
                out["image_activity"] = img_act
                rc = out.get("reconstruction")
                if rc and rc.get("results"):
                    rc["with_image_activity"] = table_activity.merge_onto_results(
                        rc["results"], img_act)
                    # Surface the OCR'd grades in the EXPORTED activity columns
                    # (csv/sdf/xlsx/html read activity_str/activity_category), using
                    # them only where the text carried no inline activity.
                    for row in rc["results"]:
                        ia = row.get("image_activity") or {}
                        if ia and not (row.get("activity_str") or "").strip():
                            row["activity_str"] = row.get("image_activity_str", "")
                            row["activity_category"] = ia.get("DC50") or ia.get("Dmax") or ""
                            row["activity_source"] = "image-ocr"
        except Exception as e:                          # noqa: BLE001
            log.warning("image-table activity failed for %s: %s", patent_number, e)
    return out


def analyze_many(http, patent_numbers, progress=None, reconstruct: bool = False,
                 pdfs: dict | None = None, out_dir=None,
                 image_ocr: bool = False, chembl: bool = False) -> list[dict]:
    pdfs = pdfs or {}
    out = []
    for i, pn in enumerate(patent_numbers):
        pdf = pdfs.get(pn)
        crop_dir = None
        if pdf and out_dir:
            from pathlib import Path
            safe = re.sub(r"[^A-Za-z0-9]+", "", pn) or "patent"
            crop_dir = str(Path(out_dir) / f"tables_{safe}")
        try:
            r = analyze(http, pn, reconstruct=reconstruct, pdf=pdf,
                        table_crop_dir=crop_dir, image_ocr=image_ocr, chembl=chembl)
        except Exception as e:                          # noqa: BLE001
            r = {"patent": pn, "error": f"{type(e).__name__}: {e}"[:200],
                 "flagged": False, "e3": [], "signatures": []}
        out.append(r)
        if progress:
            progress(i + 1, len(patent_numbers), "patent-scan", pn,
                     len(r.get("e3") or []), r.get("error", ""))
    return out


# ---------------------------------------------------------------- reporting ----

def to_markdown(results: list[dict]) -> str:
    """A Markdown report suitable for a GitHub Actions job summary."""
    n_flag = sum(1 for r in results if r.get("flagged"))
    out = ["## E3 recruiter-warhead patent scan", "",
           f"Scanned **{len(results)}** patent(s); **{n_flag}** carry a recognised "
           "E3 recruiter warhead. Each hit is a flag for manual verification, not a "
           "structural verdict.", "",
           "| Patent | Warhead E3 | Title | Assignee | Date | Source |",
           "|---|---|---|---|---|---|"]

    def esc(s):
        return (str(s or "")).replace("|", "\\|").replace("\n", " ")

    for r in results:
        e3 = ", ".join(r.get("e3") or []) or ("—" if not r.get("error") else "error")
        tag = "⚠️ " + e3 if r.get("e3") else (r.get("error") or r.get("note") or "none")
        out.append(f"| `{esc(r.get('patent'))}` | {esc(tag)} | {esc(r.get('title'))[:70]} "
                   f"| {esc(r.get('assignee'))[:40]} | {esc(r.get('date'))} | {esc(r.get('text_source'))} |")
    out.append("")
    # per-patent signature detail
    for r in results:
        if not r.get("signatures"):
            continue
        out += [f"### `{esc(r.get('patent'))}` — {', '.join(r.get('e3') or [])}", ""]
        for s in r["signatures"]:
            kind = "primary" if s["primary"] else "corroborating"
            out.append(f"- **{s['e3']}** · {s['label']} ({kind})")
        out.append("")
    return "\n".join(out)


def _pt_markdown(pt_module, patent: str, tbl: dict) -> str:
    """Markdown block summarising a PDF activity table for the job summary."""
    from collections import Counter
    rows = tbl.get("rows", [])
    out = [f"### Biological activity table — `{patent}`", "",
           f"Source: **{tbl.get('source', '?')}** · pages "
           f"{', '.join(str(p) for p in (tbl.get('pages') or [])) or '—'} · "
           f"**{len(rows)}** examples scored."]
    legend = tbl.get("legend") or {}
    if legend:
        out.append("")
        cnt = Counter(r.get("category") for r in rows if r.get("category"))
        out += ["| Grade | Definition | Count |", "|---|---|---|"]
        for g in sorted(legend):
            out.append(f"| {g} | {legend[g].get('desc', '')} | {cnt.get(g, 0)} |")
    out += ["", "| Example | Activity |", "|---|---|"]
    for r in rows[:12]:
        out.append(f"| {r['example']} | {pt_module.activity_label(r) or '—'} |")
    if len(rows) > 12:
        out.append(f"| … | ({len(rows) - 12} more) |")
    out.append("")
    return "\n".join(out)


def _print_console(results: list[dict]) -> None:
    for r in results:
        if r.get("error"):
            print(f"  {r['patent']:18s}  ERROR: {r['error']}")
            continue
        e3 = "/".join(r.get("e3") or []) or "—"
        flag = "⚠ " if r.get("flagged") else "  "
        print(f"{flag}{r['patent']:18s}  warhead E3: {e3:12s}  "
              f"[{r.get('text_source')}, {r.get('chars')} chars]  {(r.get('title') or '')[:54]}")
        for s in r.get("signatures", []):
            print(f"       - {s['e3']}: {s['label']} "
                  f"({'primary' if s['primary'] else 'corroborating'})")
        rc = r.get("reconstruction")
        if rc is not None:
            if not rc.get("available"):
                print(f"       reconstruction: not run ({rc.get('reason', 'unavailable')})")
            else:
                extra = (f", +{rc['with_table_activity']} activity from table"
                         if rc.get("with_table_activity") else "")
                print(f"       reconstruction: {rc['total']} examples, "
                      f"reconstructed {rc['parsed']}, mass-verified "
                      f"{rc['mass_verified']}/{rc['mass_checkable']}{extra}")
        tbl = r.get("tables")
        if tbl is not None:
            if not tbl.get("available") or not tbl.get("rows"):
                print(f"       activity table: none ({tbl.get('reason', 'unavailable')})")
            else:
                print(f"       activity table: {len(tbl['rows'])} examples "
                      f"[{tbl.get('source')}], {len(tbl.get('images') or [])} image(s)"
                      + (f", legend {'/'.join(sorted(tbl['legend']))}" if tbl.get("legend") else ""))


def main(argv=None) -> int:
    import argparse
    import json
    import logging as _logging
    from pathlib import Path

    from .http import Http

    p = argparse.ArgumentParser(
        prog="e3miner-patents",
        description="Scan patents for the E3 recruiter warhead(s) they disclose "
                    "(VHL, CRBN, MDM2, IAP, KLHDC2, DCAF1, DCAF15, DCAF16, RNF114), "
                    "from their full text; optionally reconstruct the examples.")
    p.add_argument("patents", nargs="*",
                   help="patent publication numbers, e.g. WO2026215237A1 US10787443B2 "
                        "(optional when --pdf-dir is given: then every PDF in that "
                        "folder is scanned, its number read from the filename)")
    p.add_argument("-o", "--out", help="output directory for patents.json + summary.md")
    p.add_argument("--cache", default=str(Path.home() / ".cache" / "e3miner"),
                   help="HTTP cache directory (default ~/.cache/e3miner)")
    p.add_argument("--reconstruct", action="store_true",
                   help="also reconstruct EXAMPLE structures from their names and "
                        "mass-verify them (optional; needs py2opsin + rdkit, "
                        "and OPSIN needs Java)")
    p.add_argument("--pdf", action="append", default=[], metavar="PATH",
                   help="path to a patent PDF to extract the per-example "
                        "biological-activity table from (repeatable; needs pymupdf, "
                        "+ tesseract only for scanned/raster tables). With a single "
                        "patent it is paired directly; otherwise paired by the "
                        "patent number appearing in the filename.")
    p.add_argument("--image-ocr", action="store_true",
                   help="also read structure DRAWINGS embedded in the --pdf as a "
                        "third reconstruction source via chemical-image recognition "
                        "(optional; needs `pip install decimer`). No effect on "
                        "patents whose examples are text-only / full-page scans.")
    p.add_argument("--chembl", action="store_true",
                   help="link each reconstructed structure to measured ChEMBL "
                        "bioactivity (ChEMBL id, potency, targets) by InChIKey "
                        "(needs network; only the InChIKey is sent).")
    p.add_argument("--pdf-dir", metavar="DIR",
                   help="folder of patent PDFs: each is paired to its patent by the "
                        "number in its filename, and (when no patents are named) all "
                        "of them are scanned. Lets you drop PDFs in a folder and scan "
                        "them without retyping numbers.")
    p.add_argument("--list-pdfs", action="store_true",
                   help="just list the PDFs discovered in --pdf-dir (number -> file) "
                        "and exit, without scanning")
    p.add_argument("-v", "--verbose", action="store_true")
    a = p.parse_args(argv)

    _logging.basicConfig(level=_logging.DEBUG if a.verbose else _logging.WARNING,
                         format="%(levelname)s %(name)s: %(message)s")
    # accept comma- or space-separated tokens
    pats = [tok for raw in a.patents for tok in raw.replace(",", " ").split() if tok]

    # discover PDFs in --pdf-dir (number read from each filename)
    discovered: list[tuple[str, str]] = []
    if a.pdf_dir:
        from . import patent_tables
        discovered = patent_tables.discover_pdfs(a.pdf_dir)
    if a.list_pdfs:
        if not discovered:
            print(f"no PDFs with a recognisable patent number in {a.pdf_dir!r}")
        else:
            print(f"{len(discovered)} patent PDF(s) in {a.pdf_dir!r}:")
            for pn, path in discovered:
                print(f"  {pn:18s}  {Path(path).name}")
        return 0

    # pair each named --pdf to a patent: single patent + single pdf -> direct;
    # else by the patent number appearing in the filename.
    pdfs: dict[str, str] = {}

    def _match_pdf(path: str):
        base = re.sub(r"[^A-Za-z0-9]+", "", Path(path).name).upper()
        for pn in pats:
            key = re.sub(r"[^A-Za-z0-9]+", "", pn).upper()
            if key and key in base:
                return pn
        return None

    if a.pdf:
        if len(pats) == 1 and len(a.pdf) == 1:
            pdfs[pats[0]] = a.pdf[0]
        else:
            for path in a.pdf:
                pn = _match_pdf(path)
                if pn:
                    pdfs[pn] = path
                else:
                    print(f"  (--pdf {path}: no patent number matched; ignored)")

    # fold in discovered PDFs: add their patents when none were named, and pair
    # any discovered file to a requested patent it matches.
    if discovered:
        if not pats:
            pats = [pn for pn, _ in discovered]
        for pn, path in discovered:
            pdfs.setdefault(pn, path)

    if not pats:
        p.error("no patents given and none discovered in --pdf-dir "
                "(name files like WO2026215237A1.pdf, or pass patent numbers)")

    http = Http(cache_dir=a.cache)

    def prog(i, n, stage, pn, c, err):
        print(f"[{i}/{n}] {pn} -> {c} E3{' ('+err+')' if err else ''}", flush=True)

    results = analyze_many(http, pats, progress=prog, reconstruct=a.reconstruct,
                           pdfs=pdfs, out_dir=a.out, image_ocr=a.image_ocr,
                           chembl=a.chembl)
    print()
    _print_console(results)

    if a.out:
        out = Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "patents.json").write_text(json.dumps(results, indent=1, ensure_ascii=False),
                                          encoding="utf-8")
        summary_md = to_markdown(results)
        if a.reconstruct:
            from . import reconstruct as _recon
            import csv as _csv
            md_parts = [_recon.to_markdown(r["reconstruction"], r.get("patent", ""))
                        for r in results if r.get("reconstruction") is not None]
            if md_parts:
                summary_md += "\n\n" + "\n".join(md_parts)
            rows = _recon.export_rows(
                [(r.get("patent", ""), r["reconstruction"]) for r in results
                 if r.get("reconstruction") is not None])
            cols = ["patent", "example", "source", "obs_mh", "calc_mh", "verified",
                    "stereo_kept", "recruiter_e3", "warhead", "warhead_tier",
                    "linker_length", "mw", "logp", "hbd", "hba", "tpsa",
                    # E3-binder-alone profile (the recruiter fragment on its own)
                    "warhead_smiles", "warhead_mw", "warhead_logp", "warhead_hbd",
                    "warhead_hba", "warhead_tpsa", "warhead_heavy", "warhead_inchikey",
                    "activity_str", "activity_category", "inchikey", "chembl_id",
                    "chembl_activity", "chembl_targets", "chembl_max_phase", "smiles"]
            with (out / "reconstructions.csv").open("w", newline="", encoding="utf-8") as fh:
                w = _csv.DictWriter(fh, fieldnames=cols)
                w.writeheader()
                w.writerows({k: row.get(k) for k in cols} for row in rows)
            print(f"wrote {out / 'reconstructions.csv'} ({len(rows)} structures)")
            # richer exports for downstream software (optional deps; don't fail the scan)
            for label, fn, fname in (
                    ("SDF", _recon.write_sdf, "reconstructions.sdf"),
                    ("Excel", _recon.write_xlsx, "reconstructions.xlsx"),
                    ("HTML viewer", _recon.write_html, "reconstructions.html")):
                try:
                    n = fn(rows, out / fname)
                    print(f"wrote {out / fname} ({n} structures)")
                except Exception as e:                      # noqa: BLE001
                    print(f"  ({label} not written: {type(e).__name__}: {e})")
        # PDF activity tables: one CSV per patent (all examples), plus a summary
        import csv as _csv2
        from . import patent_tables as _pt
        tbl_md = []
        for r in results:
            tbl = r.get("tables")
            if not tbl or not tbl.get("rows"):
                continue
            pn = re.sub(r"[^A-Za-z0-9]+", "", r.get("patent", "")) or "patent"
            keys = ["example", "category", "dc50_nM", "dmax_pct", "DC50", "IC50",
                    "EC50", "Dmax", "desc", "page"]
            present = [k for k in keys if any(k in row for row in tbl["rows"])]
            with (out / f"activity_{pn}.csv").open("w", newline="", encoding="utf-8") as fh:
                w = _csv2.DictWriter(fh, fieldnames=present, extrasaction="ignore")
                w.writeheader()
                w.writerows(tbl["rows"])
            print(f"wrote {out / f'activity_{pn}.csv'} ({len(tbl['rows'])} examples, "
                  f"{tbl.get('source')}, {len(tbl.get('images') or [])} table image(s))")
            tbl_md.append(_pt_markdown(_pt, r.get("patent", ""), tbl))
        if tbl_md:
            summary_md += "\n\n" + "\n".join(tbl_md)
        (out / "summary.md").write_text(summary_md, encoding="utf-8")
        print(f"\nwrote {out / 'patents.json'} and {out / 'summary.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
