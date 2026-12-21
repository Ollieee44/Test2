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
available. Yield is bounded by source OCR quality (~1 example in 6 on the
SureChEMBL text of WO2026215237A1), and the mass check is the trust gate.
"""

from __future__ import annotations

import logging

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


def fetch_patent_text(http, patent_number: str):
    """Return ``(text, meta)`` for a publication number. ``meta`` carries the
    patent id, resolved UCID, title, assignee, date, which source the text came
    from (``surechembl`` / ``google_patents`` / ``none``) and the character count.
    ``text`` is '' when neither source yields anything."""
    uc = ucid(patent_number)
    meta = {"patent": patent_number, "ucid": uc, "title": "", "assignee": "",
            "date": "", "text_source": "none", "chars": 0}

    if uc:
        try:
            d = http.json(_GET_PATENT.format(uc))
        except Exception as e:                          # noqa: BLE001
            log.debug("surechembl get_patent %s failed: %s", uc, e)
            d = None
        if isinstance(d, dict):
            text = " ".join(p for p in (_flat(d.get(k)) for k in _SECTION_KEYS) if p)
            if text.strip():
                meta.update(title=_title_of(d), assignee=_assignee_of(d),
                            date=_date_of(d), text_source="surechembl", chars=len(text))
                return text, meta

    # Fallback: Google Patents page (publication number without separators).
    from . import patent_text
    pn = (patent_number or "").replace("-", "").replace(" ", "").upper()
    text = patent_text.fetch_text(http, pn)
    if text.strip():
        meta.update(text_source="google_patents", chars=len(text))
        return text, meta
    return "", meta


def analyze(http, patent_number: str, reconstruct: bool = False) -> dict:
    """Scan one patent; return a flat result dict (see module docstring). With
    ``reconstruct=True`` also attempt to reconstruct the EXAMPLE structures from
    the same full text (optional, needs OPSIN+RDKit) under key ``reconstruction``."""
    text, meta = fetch_patent_text(http, patent_number)
    if not text:
        return {**meta, "flagged": False, "e3": [], "signatures": [],
                "example_counts": {},
                "note": "no full text available from SureChEMBL or Google Patents"}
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
            out["reconstruction"] = _recon.reconstruct_patent(text)
        except Exception as e:                          # noqa: BLE001
            log.warning("reconstruction failed for %s: %s", patent_number, e)
            out["reconstruction"] = {"available": False,
                                     "reason": f"{type(e).__name__}: {e}"[:200],
                                     "total": 0, "parsed": 0, "mass_checkable": 0,
                                     "mass_verified": 0, "with_activity": 0,
                                     "results": []}
    return out


def analyze_many(http, patent_numbers, progress=None, reconstruct: bool = False) -> list[dict]:
    out = []
    for i, pn in enumerate(patent_numbers):
        try:
            r = analyze(http, pn, reconstruct=reconstruct)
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
                print(f"       reconstruction: {rc['total']} examples, "
                      f"reconstructed {rc['parsed']}, mass-verified "
                      f"{rc['mass_verified']}/{rc['mass_checkable']}")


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
    p.add_argument("patents", nargs="+",
                   help="patent publication numbers, e.g. WO2026215237A1 US10787443B2")
    p.add_argument("-o", "--out", help="output directory for patents.json + summary.md")
    p.add_argument("--cache", default=str(Path.home() / ".cache" / "e3miner"),
                   help="HTTP cache directory (default ~/.cache/e3miner)")
    p.add_argument("--reconstruct", action="store_true",
                   help="also reconstruct EXAMPLE structures from their names and "
                        "mass-verify them (optional; needs py2opsin + rdkit, "
                        "and OPSIN needs Java)")
    p.add_argument("-v", "--verbose", action="store_true")
    a = p.parse_args(argv)

    _logging.basicConfig(level=_logging.DEBUG if a.verbose else _logging.WARNING,
                         format="%(levelname)s %(name)s: %(message)s")
    # accept comma- or space-separated tokens
    pats = [tok for raw in a.patents for tok in raw.replace(",", " ").split() if tok]
    http = Http(cache_dir=a.cache)

    def prog(i, n, stage, pn, c, err):
        print(f"[{i}/{n}] {pn} -> {c} E3{' ('+err+')' if err else ''}", flush=True)

    results = analyze_many(http, pats, progress=prog, reconstruct=a.reconstruct)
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
            cols = ["patent", "example", "obs_mh", "calc_mh", "verified",
                    "stereo_kept", "recruiter_e3", "mw", "activity_str", "smiles"]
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
        (out / "summary.md").write_text(summary_md, encoding="utf-8")
        print(f"\nwrote {out / 'patents.json'} and {out / 'summary.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
