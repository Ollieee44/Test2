"""Write results as CSV, JSON, Markdown (link lists) and a self-contained,
filterable HTML report."""

from __future__ import annotations

import csv
import html
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from .models import Record

CSV_FIELDS = ["ligase", "score", "kind", "date", "title", "url", "doi", "pmid",
              "patent_number", "venue", "authors", "found_by", "extra_links", "snippet"]


def write_all(out: Path, records: list[Record], coverage, links, meta, min_score=0.0):
    out.mkdir(parents=True, exist_ok=True)
    recs = [r for r in records if r.score >= min_score]
    _csv(out / "results.csv", recs)
    (out / "results.json").write_text(json.dumps(
        {"meta": meta, "coverage": coverage, "browse_links": links,
         "results": [r.to_dict() for r in recs]}, indent=1, ensure_ascii=False), encoding="utf-8")
    _md(out / "links.md", recs, coverage, links, meta)
    _html(out / "report.html", recs, coverage, links, meta)
    return recs


def _csv(path, recs):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CSV_FIELDS)
        w.writeheader()
        for r in recs:
            d = r.to_dict()
            d["found_by"] = "; ".join(r.found_by)
            d["extra_links"] = " ".join(r.extra_links)
            w.writerow({k: d.get(k, "") for k in CSV_FIELDS})


def _md(path, recs, coverage, links, meta):
    by = defaultdict(lambda: defaultdict(list))
    for r in recs:
        by[r.ligase][r.kind].append(r)
    lines = [f"# E3 ligase binder sources", "",
             f"Generated {meta['generated']} · {len(recs)} unique sources · "
             f"sources searched: {', '.join(meta['sources'])}", ""]
    for lig in meta["ligases"]:
        kinds = by.get(lig, {})
        n = sum(len(v) for v in kinds.values())
        lines += [f"## {lig} ({n})", ""]
        if lig in links:
            lines.append("Browse: " + " · ".join(f"[{k}]({v})" for k, v in links[lig].items()))
            lines.append("")
        for kind in sorted(kinds, key=lambda k: -len(kinds[k])):
            lines += [f"### {kind} ({len(kinds[kind])})", ""]
            for r in kinds[kind]:
                ident = r.patent_number or (f"doi:{r.doi}" if r.doi else "") or (f"PMID {r.pmid}" if r.pmid else "")
                venue = f" — {r.venue}" if r.venue else ""
                lines.append(f"- [{_mdesc(r.title) or r.url}]({r.url}) ({r.date[:10] or 'n.d.'}{venue}"
                             f"{'; ' + ident if ident else ''}; score {r.score})")
            lines.append("")
    errs = [c for c in coverage if c["error"]]
    if errs:
        lines += ["## Searches that failed", ""]
        lines += [f"- {c['source']} / {c['ligase']}: {c['error']}" for c in errs]
    path.write_text("\n".join(lines), encoding="utf-8")


def _mdesc(s):
    return (s or "").replace("[", "(").replace("]", ")").replace("\n", " ")


def _html(path, recs, coverage, links, meta):
    data = [{"l": r.ligase, "s": r.score, "k": r.kind, "d": (r.date or "")[:10],
             "t": r.title, "u": r.url, "doi": r.doi, "pmid": r.pmid, "pn": r.patent_number,
             "v": r.venue, "a": r.authors, "f": r.found_by, "x": r.extra_links,
             "n": r.snippet[:600]} for r in recs]
    cov = defaultdict(dict)
    for c in coverage:
        cov[c["ligase"]][c["source"]] = c["hits"] if not c["error"] else -1
    page = TEMPLATE.replace("__DATA__", json.dumps(data, ensure_ascii=False).replace("</", "<\\/")) \
        .replace("__COV__", json.dumps(cov)).replace("__LINKS__", json.dumps(links)) \
        .replace("__META__", json.dumps(meta)) \
        .replace("__TITLE__", html.escape("E3 ligase binder sources: " + ", ".join(meta["ligases"][:8])
                                          + (" …" if len(meta["ligases"]) > 8 else "")))
    path.write_text(page, encoding="utf-8")


def meta_for(ligases, sources, cfg, n_raw):
    return {"generated": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
            "ligases": [l.key for l in ligases], "sources": sources,
            "since": cfg.since, "max_results": cfg.max_results, "broad": cfg.broad,
            "raw_hits": n_raw}


def summary(recs):
    return Counter((r.ligase, r.kind) for r in recs)


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
:root{--bg:#fbfbfa;--fg:#1d1d1b;--mut:#6b6b66;--line:#e4e3de;--acc:#2f5d8a;--chip:#efeee9}
@media (prefers-color-scheme:dark){:root{--bg:#171716;--fg:#ecebe6;--mut:#9c9b95;--line:#2e2e2b;--acc:#8db4dc;--chip:#262624}}
*{box-sizing:border-box}body{margin:0;font:14px/1.45 system-ui,-apple-system,Segoe UI,sans-serif;background:var(--bg);color:var(--fg)}
header{padding:20px 24px 8px}h1{font-size:20px;margin:0 0 4px}.mut{color:var(--mut)}
.bar{position:sticky;top:0;background:var(--bg);border-bottom:1px solid var(--line);padding:10px 24px;display:flex;flex-wrap:wrap;gap:8px;align-items:center;z-index:2}
select,input{font:inherit;padding:5px 8px;border:1px solid var(--line);border-radius:6px;background:var(--bg);color:var(--fg)}
input[type=search]{min-width:240px}
main{padding:8px 24px 40px}
table{border-collapse:collapse;width:100%}th,td{text-align:left;padding:8px 6px;border-bottom:1px solid var(--line);vertical-align:top}
th{font-weight:600;font-size:12px;color:var(--mut);cursor:pointer;user-select:none;white-space:nowrap}
td.t a{color:var(--acc);text-decoration:none;font-weight:500}td.t a:hover{text-decoration:underline}
.chip{display:inline-block;background:var(--chip);border-radius:10px;padding:1px 8px;font-size:12px;white-space:nowrap;margin:1px 2px 1px 0}
.sn{color:var(--mut);font-size:12.5px;margin-top:3px}.xl a{font-size:12px;color:var(--mut);margin-right:8px}
.num{font-variant-numeric:tabular-nums;text-align:right}
details{margin:6px 0 14px}summary{cursor:pointer;color:var(--mut)}
.cov td,.cov th{padding:3px 8px;font-size:12px}.cov .bad{color:#b3261e}
.links a{margin-right:12px;color:var(--acc)}
</style></head><body>
<header><h1>E3 ligase binder sources</h1>
<div class="mut" id="sub"></div>
<details><summary>Search coverage per source and browse links</summary><div id="cov"></div></details>
</header>
<div class="bar">
<select id="fl"><option value="">All ligases</option></select>
<select id="fk"><option value="">All source types</option></select>
<select id="fs"><option value="">All miners</option></select>
<label class="mut">Min score <input id="fm" type="number" min="0" max="10" step="0.5" value="3" style="width:64px"></label>
<input id="fq" type="search" placeholder="Filter text (title, assignee, snippet)">
<span class="mut" id="cnt"></span>
<a id="dl" href="#" class="mut">Download filtered CSV</a>
</div>
<main><table><thead><tr>
<th data-k="s">Score</th><th data-k="l">Ligase</th><th data-k="k">Type</th><th data-k="d">Date</th><th data-k="t">Source (link)</th><th data-k="v">Venue / assignee</th>
</tr></thead><tbody id="tb"></tbody></table></main>
<script>
const D=__DATA__,COV=__COV__,LINKS=__LINKS__,META=__META__;
const $=s=>document.querySelector(s),esc=s=>(s||"").replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
let sortK="s",sortD=-1;
$("#sub").textContent=`${D.length} unique sources · ${META.ligases.length} ligases · miners: ${META.sources.join(", ")} · generated ${META.generated}`+(META.since?` · since ${META.since}`:"");
const uniq=k=>[...new Set(D.flatMap(r=>Array.isArray(r[k])?r[k]:[r[k]]))].sort();
for(const [id,k] of [["#fl","l"],["#fk","k"],["#fs","f"]])for(const v of uniq(k))$(id).insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
// coverage table
const srcs=META.sources;let h=`<table class="cov"><tr><th>Ligase</th>${srcs.map(s=>`<th>${s}</th>`).join("")}<th>Browse</th></tr>`;
for(const l of META.ligases){h+=`<tr><td>${esc(l)}</td>`+srcs.map(s=>{const v=(COV[l]||{})[s];return v===-1?`<td class="bad">error</td>`:`<td class="num">${v??""}</td>`}).join("")+`<td class="links">${Object.entries(LINKS[l]||{}).map(([k,u])=>`<a href="${esc(u)}" target="_blank" rel="noopener">${esc(k)}</a>`).join("")}</td></tr>`}
$("#cov").innerHTML=h+"</table>";
function rows(){const l=$("#fl").value,k=$("#fk").value,s=$("#fs").value,m=+$("#fm").value||0,q=$("#fq").value.toLowerCase();
 return D.filter(r=>(!l||r.l===l)&&(!k||r.k===k)&&(!s||r.f.includes(s))&&r.s>=m&&(!q||(r.t+" "+r.v+" "+r.n+" "+r.pn+" "+r.a).toLowerCase().includes(q)))
 .sort((a,b)=>{const x=a[sortK],y=b[sortK];return (x>y?1:x<y?-1:0)*sortD||(b.d>a.d?1:-1)})}
function render(){const R=rows();$("#cnt").textContent=`${R.length} shown`;
 $("#tb").innerHTML=R.slice(0,3000).map(r=>{const id=r.pn||(r.doi?"doi:"+r.doi:"")||(r.pmid?"PMID "+r.pmid:"");
 const xl=r.x.map(u=>{let h;try{h=new URL(u).hostname.replace(/^www\./,"")}catch(e){h="link"}return `<a href="${esc(u)}" target="_blank" rel="noopener">${esc(h)}</a>`}).join("");
 return `<tr><td class="num">${r.s}</td><td><span class="chip">${esc(r.l)}</span></td><td>${esc(r.k)}</td><td style="white-space:nowrap">${esc(r.d)}</td>
 <td class="t"><a href="${esc(r.u)}" target="_blank" rel="noopener">${esc(r.t)||esc(r.u)}</a><div class="sn">${esc(id)} · via ${r.f.map(esc).join(", ")}</div>${r.n?`<div class="sn">${esc(r.n.slice(0,280))}${r.n.length>280?"…":""}</div>`:""}<div class="xl">${xl}</div></td>
 <td>${esc(r.v)}</td></tr>`}).join("")+(R.length>3000?`<tr><td colspan=6 class="mut">Showing first 3000 — narrow the filters or use results.csv.</td></tr>`:"")}
document.querySelectorAll("th[data-k]").forEach(th=>th.onclick=()=>{const k=th.dataset.k;sortD=k===sortK?-sortD:(k==="s"||k==="d"?-1:1);sortK=k;render()});
["#fl","#fk","#fs","#fm","#fq"].forEach(s=>$(s).addEventListener("input",render));
$("#dl").onclick=e=>{e.preventDefault();const R=rows(),c=["ligase","score","type","date","title","url","id","venue"];
 const q=v=>`"${String(v??"").replace(/"/g,'""')}"`;const csv=[c.join(",")].concat(R.map(r=>[r.l,r.s,r.k,r.d,r.t,r.u,r.pn||r.doi||r.pmid,r.v].map(q).join(","))).join("\n");
 const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([csv],{type:"text/csv"}));a.download="e3_binder_sources.csv";a.click()};
render();
</script></body></html>
"""
