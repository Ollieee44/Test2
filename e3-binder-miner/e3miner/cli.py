"""Command line interface.

Examples
  python -m e3miner -l TRIM21 -l NEDD4 -l VHL
  python -m e3miner -l all --since 2018 --max 300 -o runs/all_2018
  python -m e3miner -l TRIM21 --sources google_patents,europepmc --broad
  python -m e3miner -l RNF213 --term "mysterin" --term "RNF213"   # ad-hoc ligase
  python -m e3miner --list
"""

from __future__ import annotations

import argparse
import logging
import sys
from datetime import date
from pathlib import Path

from .ligases import BINDER_TERMS_CORE, BINDER_TERMS_EXTENDED, LIGASES, Ligase, resolve
from .report import meta_for, summary, write_all
from .runner import run
from .sources import ALL, Config


def parse(argv):
    p = argparse.ArgumentParser(prog="e3miner", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-l", "--ligase", action="append",
                   help="ligase key, gene or synonym (repeatable); 'all' for the full catalogue")
    p.add_argument("--term", action="append", default=[],
                   help="extra synonym(s) for a single --ligase (e.g. an ad-hoc ligase)")
    p.add_argument("--sources", default="default",
                   help="comma list of miners, 'default' or 'all'. See --list")
    p.add_argument("--since", type=int, help="earliest publication / priority year")
    p.add_argument("--max", type=int, default=500, help="max results per source per ligase")
    p.add_argument("--broad", action="store_true",
                   help="search full text instead of title/abstract/claims (more recall, more noise)")
    p.add_argument("--extended-terms", action="store_true",
                   help="use the extended binder vocabulary (covalent, fragment, DEL, peptide ...)")
    p.add_argument("--min-score", type=float, default=0.0,
                   help="drop results below this relevance score (0-10) from the outputs")
    p.add_argument("--no-compounds", action="store_true",
                   help="skip compound-level SMILES / property extraction (ChEMBL + BindingDB)")
    p.add_argument("--scan-patents", type=int, nargs="?", const=50, default=0, metavar="N",
                   help="full-text warhead-scan the top-N patent hits (by score; default 50) "
                        "and flag those that NAME a VHL/CRBN recruiter warhead only in their "
                        "description/examples. Adds one patent-page fetch each (throttled).")
    p.add_argument("--discover-warheads", type=int, nargs="?", const=25, default=0, metavar="N",
                   help="SureChEMBL warhead-substructure discovery: substructure-search "
                        "SureChEMBL for each E3's recruiter warhead core and surface the N "
                        "most recent patents that disclose it (default 25) as candidate hits, "
                        "even when the ligase is named in no searchable field (title/abstract/"
                        "claims) — e.g. degraders built on a VHL ligand. Flagged for review; "
                        "pairs well with --scan-patents, which then confirms the warhead.")
    p.add_argument("--no-seed-warheads", action="store_true",
                   help="with --discover-warheads, do NOT derive provisional warhead cores "
                        "from this run's own confirmed binders (Bemis-Murcko scaffolds / PDB "
                        "co-crystals). Seeding is on by default and is how discovery works for "
                        "novel E3s that have no curated warhead yet.")
    p.add_argument("--no-bridge-compounds", action="store_true",
                   help="with --discover-warheads, do NOT resolve the discovered patents' "
                        "SureChEMBL-extracted structures to SMILES and add them to the compound "
                        "tab. Bridging is on by default: it surfaces the warhead-bearing "
                        "structures from patents keyword search missed (e.g. STAT6 degrader "
                        "examples) as compounds, flagged as having no measured affinity.")
    p.add_argument("--role", choices=["any", "target", "not-handle"], default="any",
                   help="filter by the ligase's role: 'target' keeps only hits where the "
                        "ligase is the binder's target; 'not-handle' also drops handle/"
                        "boilerplate-list hits but keeps unclear ones; 'any' keeps all (default)")
    p.add_argument("-o", "--out", help="output directory (default runs/<date>_<ligases>)")
    p.add_argument("--cache", default=str(Path.home() / ".cache" / "e3miner"),
                   help="HTTP cache directory ('' to disable)")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--scan-patent", metavar="PATH",
                   help="Layer-0 warhead scan of a patent text/PDF file: flag which E3 "
                        "recruiter warheads it NAMES (obfuscation-tolerant), then exit. "
                        "Cheap triage for patents whose structures are too garbled to mine.")
    p.add_argument("--list", action="store_true", help="list ligases and miners, then exit")
    p.add_argument("-v", "--verbose", action="store_true")
    return p.parse_args(argv)


def _read_text(path: Path) -> str:
    """Text of a .txt/.md file, or text extracted from a PDF (PyMuPDF if present)."""
    raw = path.read_bytes()
    if raw[:5] == b"%PDF-":
        try:
            import fitz  # PyMuPDF
        except Exception:
            print("reading a PDF needs PyMuPDF (pip install pymupdf); "
                  "or pass an extracted .txt file", file=sys.stderr)
            return ""
        with fitz.open(stream=raw, filetype="pdf") as d:
            return "\n".join((d[i].get_text() or "") for i in range(d.page_count))
    return raw.decode("utf-8", "ignore")


def _scan_patent(path_str: str) -> int:
    from .warhead_scan import scan_document, split_examples
    path = Path(path_str)
    if not path.exists():
        print(f"no such file: {path}", file=sys.stderr)
        return 2
    text = _read_text(path)
    if not text.strip():
        print("no text to scan (empty, unreadable, or image-only PDF)", file=sys.stderr)
        return 1
    res = scan_document(text)
    n_examples = len(split_examples(text))
    print(f"{path.name}: {n_examples} example block(s) scanned")
    if not res["flagged"]:
        print("no E3 recruiter warhead named (Layer-0). "
              "Absence is not proof — names may be too garbled; verify structurally.")
        return 0
    print("FLAGGED — recruiter warhead(s) named:", ", ".join(res["e3"]))
    for e3, n in sorted(res.get("example_counts", {}).items()):
        idx = res.get("review_examples", {}).get(e3, [])
        preview = ", ".join(str(i + 1) for i in idx[:20]) + (" ..." if len(idx) > 20 else "")
        print(f"  {e3:5s} named in {n} example block(s); review #: {preview}")
    print("signatures:")
    for e3, label, primary in res["signatures"]:
        print(f"  {e3:5s} {'[core]' if primary else '[corrob]'} {label}")
    print("\nLayer-0 flag only: confirm by reconstructing + mass-checking the named "
          "examples and matching the tiered SMARTS in chem.recruiter_detail().")
    return 0


def main(argv=None):
    a = parse(argv if argv is not None else sys.argv[1:])
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.WARNING,
                        format="%(levelname)s %(name)s: %(message)s")
    if a.scan_patent:
        return _scan_patent(a.scan_patent)
    if a.list:
        print("Miners:")
        for m in ALL.values():
            print(f"  {m.NAME:16s} {'(default) ' if m.DEFAULT else '          '}{m.DESCRIPTION}")
        print("\nLigases:")
        for l in LIGASES.values():
            print(f"  {l.key:9s} {l.gene:9s} {l.family:32s} {', '.join(l.terms)}")
        return 0
    if not a.ligase:
        print("give at least one --ligase (or --list)", file=sys.stderr)
        return 2
    ligs = resolve(a.ligase)
    if a.term:
        if len(ligs) != 1:
            print("--term needs exactly one --ligase", file=sys.stderr)
            return 2
        l = ligs[0]
        ligs = [Ligase(l.key, l.gene, tuple(dict.fromkeys([*l.terms, *a.term])), l.family)]

    if a.sources == "default":
        srcs = [n for n, m in ALL.items() if m.DEFAULT]
    elif a.sources == "all":
        srcs = list(ALL)
    else:
        srcs = [s.strip() for s in a.sources.split(",") if s.strip()]
        bad = [s for s in srcs if s not in ALL]
        if bad:
            print(f"unknown source(s): {bad}; choose from {list(ALL)}", file=sys.stderr)
            return 2

    cfg = Config(since=a.since, max_results=a.max, broad=a.broad,
                 context_terms=tuple(BINDER_TERMS_EXTENDED if a.extended_terms else BINDER_TERMS_CORE),
                 scan_patents=a.scan_patents, discover_warheads=a.discover_warheads,
                 seed_warheads=not a.no_seed_warheads,
                 bridge_compounds=not a.no_bridge_compounds)
    out = Path(a.out or f"runs/{date.today().isoformat()}_" + "-".join(l.key for l in ligs)[:60]
               .replace("/", "_"))

    def prog(i, n, src, lk, hits, err):
        status = f"ERROR {err[:80]}" if err else f"{hits} hits"
        print(f"[{i:>3}/{n}] {src:16s} {lk:9s} {status}", file=sys.stderr, flush=True)

    res = run(ligs, srcs, cfg, cache_dir=a.cache or None, workers=a.workers,
              progress=prog, with_compounds=not a.no_compounds)
    recs, coverage, links, n_raw = res["records"], res["coverage"], res["links"], res["raw"]
    compounds = res["compounds"]
    if a.role != "any":
        drop = {"handle", "list"} if a.role == "not-handle" else {"handle", "list", "unclear"}
        recs = [r for r in recs if r.role not in drop]
    meta = meta_for(ligs, srcs, cfg, n_raw)
    meta["n_compounds"] = len(compounds)
    meta["role_filter"] = a.role
    kept = write_all(out, recs, coverage, links, meta, a.min_score, compounds=compounds)

    from collections import Counter
    roles = Counter(r.role for r in res["records"])
    print(f"\n{n_raw} raw hits -> {len(res['records'])} unique sources; "
          f"roles: " + ", ".join(f"{k} {v}" for k, v in roles.most_common()))
    print(f"{len(kept)} written" + (f" (role={a.role})" if a.role != "any" else ""))
    for (lk, kind), n in sorted(summary(kept).items()):
        print(f"  {lk:9s} {kind:30s} {n}")
    if compounds:
        from .chem import HAVE_RDKIT
        print(f"\n{len(compounds)} unique compounds with SMILES"
              + ("" if HAVE_RDKIT else " (install rdkit for full property triage)"))
    files = "report.html  links.md  results.csv  results.json" + \
            ("  compounds.csv  compounds.json" if compounds else "")
    print(f"\nOutputs in {out}/: {files}")
    fails = [c for c in coverage if c["error"]] + res["compound_errors"]
    if fails:
        print(f"{len(fails)} searches failed (see report.html coverage table)")
    return 0
