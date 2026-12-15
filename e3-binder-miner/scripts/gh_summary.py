"""Write a short Markdown summary of a run (for the GitHub Actions job page).

usage: python scripts/gh_summary.py RUN_DIR [TOP_N] >> "$GITHUB_STEP_SUMMARY"
"""

import json
import sys
from collections import Counter
from pathlib import Path


def esc(s):
    return (s or "").replace("|", "\\|").replace("\n", " ").replace("[", "(").replace("]", ")")


def main():
    run = Path(sys.argv[1])
    top_n = int(sys.argv[2]) if len(sys.argv) > 2 else 15
    d = json.loads((run / "results.json").read_text(encoding="utf-8"))
    meta, res = d["meta"], d["results"]
    out = [f"## E3 ligase binder search: {', '.join(meta['ligases'])}", "",
           f"{meta['raw_hits']} raw hits → **{len(res)} unique sources** "
           f"({sum(r['score'] >= 6 for r in res)} with score ≥ 6). "
           "Download the **e3-binder-results** artifact below for the full "
           "`report.html`, `links.md`, `results.csv` and `results.json`.", ""]
    fails = [c for c in d["coverage"] if c["error"]]
    if fails:
        out += [f"⚠️ {len(fails)} searches failed: " + "; ".join(
            f"{c['source']}/{c['ligase']}" for c in fails), ""]
    for lig in meta["ligases"]:
        rs = [r for r in res if r["ligase"] == lig]
        kinds = Counter(r["kind"] for r in rs)
        out += [f"### {lig}: {len(rs)} sources", "",
                " · ".join(f"{k}: {n}" for k, n in kinds.most_common()), "",
                "| score | type | date | source |", "|---|---|---|---|"]
        for r in rs[:top_n]:
            out.append(f"| {r['score']} | {r['kind']} | {(r['date'] or '')[:10]} | "
                       f"[{esc(r['title'])[:140] or r['url']}]({r['url']}) |")
        out.append("")
    print("\n".join(out))


if __name__ == "__main__":
    main()
