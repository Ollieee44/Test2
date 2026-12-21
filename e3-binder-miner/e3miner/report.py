"""Write results as CSV, JSON, Markdown (link lists) and a self-contained,
filterable HTML report."""

from __future__ import annotations

import csv
import html
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from .chem import PROP_KEYS
from .models import Record

CSV_FIELDS = ["ligase", "role", "role_reason", "score", "kind", "date", "title", "url",
              "doi", "pmid", "patent_number", "venue", "authors", "found_by", "extra_links",
              "snippet"]
CMPD_FIELDS = (["ligase", "modality", "cns_mpo", "cns", "oral", "ionization",
                "class", "recruiter", "target", "smiles", "inchikey", "affinity_type",
                "affinity_nM", "pchembl", "assay", "assay_desc", "max_phase"] + PROP_KEYS +
               ["flags", "class_notes", "source", "chembl_id", "name", "source_url", "doc_url"])


def write_all(out: Path, records: list[Record], coverage, links, meta, min_score=0.0,
              compounds=None):
    out.mkdir(parents=True, exist_ok=True)
    compounds = compounds or []
    recs = [r for r in records if r.score >= min_score]
    _csv(out / "results.csv", recs)
    (out / "results.json").write_text(json.dumps(
        {"meta": meta, "coverage": coverage, "browse_links": links,
         "results": [r.to_dict() for r in recs]}, indent=1, ensure_ascii=False), encoding="utf-8")
    _md(out / "links.md", recs, coverage, links, meta)
    if compounds:
        _compounds_csv(out / "compounds.csv", compounds)
        (out / "compounds.json").write_text(json.dumps(
            [c.to_dict() for c in compounds], indent=1, ensure_ascii=False), encoding="utf-8")
    _html(out / "report.html", recs, coverage, links, meta, compounds)
    return recs


def _compounds_csv(path, compounds):
    from .compounds import modality_of
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CMPD_FIELDS)
        w.writeheader()
        for c in compounds:
            d = c.to_dict()
            d["modality"] = modality_of(c)
            d["class"] = d.pop("cls", "")
            d["class_notes"] = "; ".join(d.pop("cls_notes", None) or [])
            d["flags"] = "; ".join(d.get("flags") or [])
            w.writerow({k: d.get(k, "") for k in CMPD_FIELDS})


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
                if r.extra_links:
                    lines.append("  - also: " + " · ".join(f"[{_host(u)}]({u})" for u in r.extra_links))
            lines.append("")
    errs = [c for c in coverage if c["error"]]
    if errs:
        lines += ["## Searches that failed", ""]
        lines += [f"- {c['source']} / {c['ligase']}: {c['error']}" for c in errs]
    path.write_text("\n".join(lines), encoding="utf-8")


def _mdesc(s):
    return (s or "").replace("[", "(").replace("]", ")").replace("\n", " ")


def _host(u):
    from urllib.parse import urlparse
    try:
        return urlparse(u).hostname.replace("www.", "") or "link"
    except Exception:
        return "link"


def _html(path, recs, coverage, links, meta, compounds=None):
    data = [{"l": r.ligase, "s": r.score, "k": r.kind, "d": (r.date or "")[:10],
             "t": r.title, "u": r.url, "doi": r.doi, "pmid": r.pmid, "pn": r.patent_number,
             "v": r.venue, "a": r.authors, "f": r.found_by, "x": r.extra_links,
             "role": r.role or "", "rr": r.role_reason or "",
             "wh": r.extra.get("warhead_e3") or [],
             "n": r.snippet[:600]} for r in recs]
    from .compounds import modality_of
    cmpd = []
    for c in (compounds or []):
        d = c.to_dict()
        cmpd.append({"l": c.ligase, "sm": c.smiles, "ik": c.inchikey,
                     "at": c.affinity_type, "aff": c.affinity_nM, "pc": c.pchembl,
                     "cls": c.cls, "cn": c.cls_notes, "asy": c.assay, "ad": c.assay_desc,
                     "rec": c.recruiter, "tgt": c.target, "nm": c.name,
                     "ph": c.max_phase, "fl": c.flags, "src": c.source,
                     "u": c.source_url, "doc": c.doc_url, "id": c.chembl_id,
                     "mod": modality_of(c), "ion": c.ionization, "cmpo": c.cns_mpo,
                     "cns": c.cns, "oral": c.oral,
                     **{k: d.get(k) for k in PROP_KEYS}})
    cov = defaultdict(dict)
    for c in coverage:
        cov[c["ligase"]][c["source"]] = c["hits"] if not c["error"] else -1
    def J(x):
        return json.dumps(x, ensure_ascii=False).replace("</", "<\\/")
    page = TEMPLATE.replace("__DATA__", J(data)).replace("__CMPD__", J(cmpd)) \
        .replace("__PROPKEYS__", J(PROP_KEYS)) \
        .replace("__COV__", J(cov)).replace("__LINKS__", J(links)).replace("__META__", J(meta)) \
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
.tabs{display:flex;gap:4px;margin:10px 0 0}.tab{padding:6px 14px;border:1px solid var(--line);border-bottom:none;border-radius:8px 8px 0 0;cursor:pointer;background:var(--chip);color:var(--mut);font-weight:600}
.tab.on{background:var(--bg);color:var(--fg)}
.hide{display:none}
.rng{display:inline-flex;align-items:center;gap:3px}.rng input{width:58px}
.sm{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:11.5px;word-break:break-all;color:var(--fg)}
.fl{display:inline-block;background:var(--chip);border-radius:9px;padding:0 7px;font-size:11px;margin:1px 2px 0 0}
.fl.bro5{background:#e9d8b0;color:#5c4813}.fl.frag{background:#bfe0c6;color:#124a24}.fl.ro5{background:#cfe0f0;color:#123a5c}
@media (prefers-color-scheme:dark){.fl.bro5{background:#4a3a14;color:#f0dca8}.fl.frag{background:#1b3a24;color:#bfe8c8}.fl.ro5{background:#1b344c;color:#bcd8f0}}
.ro{display:inline-block;border-radius:9px;padding:1px 7px;font-size:11px;font-weight:600;white-space:nowrap;cursor:help}
.ro-t{background:#bfe0c6;color:#124a24}.ro-h{background:#eccaca;color:#6b1f1f}.ro-l{background:#e6e0cf;color:#5c5024}.ro-u{background:var(--chip);color:var(--mut)}
.fl.cl-protac{background:#e2cde8;color:#4a1f5c}.fl.cl-ligand{background:#bfe0c6;color:#124a24}.fl.cl-glue{background:#e9d8b0;color:#5c4813}.fl.cl-frag{background:#cfe0f0;color:#123a5c}.fl.cl-warhead{background:#f3d9c0;color:#7a3c12;font-weight:600}
@media (prefers-color-scheme:dark){.fl.cl-protac{background:#3a1f4a;color:#e6c8f0}.fl.cl-ligand{background:#1b3a24;color:#bfe8c8}.fl.cl-glue{background:#4a3a14;color:#f0dca8}.fl.cl-frag{background:#1b344c;color:#bcd8f0}.fl.cl-warhead{background:#4a2c12;color:#f3d2b0}}
tr.refrow{background:color-mix(in srgb,var(--acc) 7%,transparent)}.refnm{font-weight:600}
@media (prefers-color-scheme:dark){.ro-t{background:#1b3a24;color:#bfe8c8}.ro-h{background:#4a1f1f;color:#f0c4c4}.ro-l{background:#3a3418;color:#e6dcae}}
</style></head><body>
<header><h1>E3 ligase binder sources</h1>
<div class="mut" id="sub"></div>
<details><summary>Search coverage per source and browse links</summary><div id="cov"></div></details>
<div class="tabs"><div class="tab on" id="tab-s">Documents</div><div class="tab" id="tab-c">Compounds &amp; properties</div></div>
</header>

<div id="view-s">
<div class="bar">
<select id="fl"><option value="">All ligases</option></select>
<select id="fr" title="Is the ligase the target of the chemistry, a recruiter handle (degrader of another protein, carrying this E3's warhead), or just a boilerplate mention?">
<option value="warhead">Targets + recruiters (default)</option>
<option value="target">Targets only</option>
<option value="keep">Hide recruiters &amp; boilerplate</option>
<option value="">Show all roles</option>
<option value="handle">Recruiters only</option>
<option value="list">Boilerplate list only</option>
</select>
<select id="fk"><option value="">All source types</option></select>
<select id="fs"><option value="">All miners</option></select>
<label class="mut">Min score <input id="fm" type="number" min="0" max="10" step="0.5" value="0" style="width:64px"></label>
<input id="fq" type="search" placeholder="Filter text (title, assignee, snippet)">
<span class="mut" id="cnt"></span>
<a id="dl" href="#" class="mut">Download filtered CSV</a>
</div>
<main><table><thead><tr>
<th data-k="s">Score</th><th data-k="role">Role</th><th data-k="l">Ligase</th><th data-k="k">Type</th><th data-k="d">Date</th><th data-k="t">Source (link)</th><th data-k="v">Venue / assignee</th>
</tr></thead><tbody id="tb"></tbody></table></main>
</div>

<div id="view-c" class="hide">
<div class="bar">
<select id="cl"><option value="">All ligases</option></select>
<select id="cmod" title="standalone E3 ligand vs a warhead taken from a PROTAC/degrader vs a full bifunctional"><option value="">All modalities</option></select>
<select id="ccns" title="CNS-penetration potential (partial CNS MPO + ionization)"><option value="">Any CNS potential</option></select>
<select id="coral" title="oral-absorption potential (Lipinski Ro5 + Veber)"><option value="">Any oral potential</option></select>
<select id="cion" title="predominant ionization at pH 7.4"><option value="">Any ionization</option></select>
<select id="ccls" title="binder/ligand vs PROTAC/bifunctional vs fragment vs molecular glue"><option value="">All classes</option></select>
<select id="casy" title="binding assay (direct Kd/Ki) vs functional/cell-based readout"><option value="">All assay types</option></select>
<select id="crec" title="molecule contains a recognised E3-recruiter warhead (VHL / cereblon ...)"><option value="">Any / no recruiter</option><option value="__any">Has a recruiter warhead</option></select>
<select id="cfg"><option value="">All triage flags</option></select>
<span id="cranges"></span>
<input id="cq" type="search" placeholder="SMILES / InChIKey / ChEMBL id contains">
<span class="mut" id="ccnt"></span>
<a id="cdl" href="#" class="mut">Download filtered CSV</a>
</div>
<main><table><thead><tr id="chead"></tr></thead><tbody id="ctb"></tbody></table></main>
<p class="mut" style="padding:0 24px"><b>Affinity</b> is the strongest measured value per compound; hover <b>Assay</b> for the assay description. <b>Assay</b> = <span class="ro ro-t">binding</span> is a direct affinity (Kd/Ki); <span class="ro ro-u">functional</span> is a cell/activity readout, so an IC50 there is not a direct binding constant. <b>Class</b> splits <span class="fl cl-ligand">ligand / binder</span> (a conventional E3 ligand) from <span class="fl cl-protac">PROTAC / bifunctional</span> (a two-headed degrader that uses the ligase as a handle); hover it for notes such as a recognised recruiter warhead. <b>Recruiter</b> <span class="fl cl-warhead">VHL</span> flags a molecule that <i>contains</i> a known E3-recruiter warhead (so a degrader built on it is E3-relevant chemistry even when its primary target is something else) — filter on it to pull out warhead-bearing matter. Rows marked ★ with a tinted background are <b>curated reference</b> recruiters (VH032, pomalidomide, LCL161 …) injected as anchors, not measured hits, so their affinity is blank. Properties use RDKit when available. Flags are coarse developability buckets, not pass/fail. <b>Modality</b> flags how the molecule relates to E3 recruitment: <span class="fl cl-ligand">standalone E3 ligand</span> (a ligand of the E3 itself), <span class="fl cl-warhead">degrader warhead (vs POI)</span> (carries the recruiter warhead but was measured against another protein — i.e. a warhead taken from a PROTAC/degrader programme), <span class="fl cl-protac">PROTAC / bifunctional</span> (a full two-headed degrader), <span class="fl cl-glue">patent structure</span> (SureChEMBL-extracted, no assay), or a curated <span class="fl cl-warhead">reference warhead</span>. <b>CNS pot.</b> is a partial Pfizer <b>CNS MPO</b> (0–4: MW, cLogP, TPSA, HBD; it omits cLogD and most-basic pKa, which need a pKa model), read together with <b>Ion.</b> — an <span class="fl bro5">acid</span>/<span class="fl bro5">zwitterion</span> is anionic at pH 7.4 and downgraded regardless of score, since a carboxylate is a core brain-penetration liability the four computable axes flatter. <b>Oral pot.</b> is Lipinski Ro5 + Veber (friendly / borderline / unlikely; degrader-sized matter is called out as beyond-Ro5). These are computational potentials, not measured permeability or efflux.</p>
</div>

<script>
const D=__DATA__,CMPD=__CMPD__,PROPKEYS=__PROPKEYS__,COV=__COV__,LINKS=__LINKS__,META=__META__;
const $=s=>document.querySelector(s),esc=s=>(s||"").replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
let sortK="s",sortD=-1;
const RLAB={target:"target",handle:"recruiter",list:"list",unclear:"unclear"};
const rc={};for(const r of D)rc[r.role||"unclear"]=(rc[r.role||"unclear"]||0)+1;
const rcs=["target","unclear","handle","list"].filter(k=>rc[k]).map(k=>`${rc[k]} ${RLAB[k]}`).join(" · ");
$("#sub").innerHTML=`${D.length} unique sources · ${META.ligases.length} ligases · miners: ${esc(META.sources.join(", "))} · generated ${META.generated}`+(META.since?` · since ${META.since}`:"")+(rcs?`<br><span class="mut">role of the ligase in each: ${rcs} — default view shows targets and <b>recruiters</b> (this E3's warhead used to degrade another protein) and hides only <b>list</b> (named in a boilerplate E3 enumeration)</span>`:"");
const uniq=k=>[...new Set(D.flatMap(r=>Array.isArray(r[k])?r[k]:[r[k]]))].sort();
for(const [id,k] of [["#fl","l"],["#fk","k"],["#fs","f"]])for(const v of uniq(k))$(id).insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
// coverage table
const srcs=META.sources;let h=`<table class="cov"><tr><th>Ligase</th>${srcs.map(s=>`<th>${s}</th>`).join("")}<th>Browse</th></tr>`;
for(const l of META.ligases){h+=`<tr><td>${esc(l)}</td>`+srcs.map(s=>{const v=(COV[l]||{})[s];return v===-1?`<td class="bad">error</td>`:`<td class="num">${v??""}</td>`}).join("")+`<td class="links">${Object.entries(LINKS[l]||{}).map(([k,u])=>`<a href="${esc(u)}" target="_blank" rel="noopener">${esc(k)}</a>`).join("")}</td></tr>`}
$("#cov").innerHTML=h+"</table>";
const ROLECLS={target:"ro-t",handle:"ro-h",list:"ro-l",unclear:"ro-u"};
const ROLELAB={target:"target",handle:"recruiter",list:"list",unclear:"unclear"};
function roleOk(r){const v=$("#fr").value;if(v==="")return true;
 if(v==="warhead")return r.role!=="list";
 if(v==="keep")return r.role!=="handle"&&r.role!=="list";
 return (r.role||"unclear")===v}
function rows(){const l=$("#fl").value,k=$("#fk").value,s=$("#fs").value,m=+$("#fm").value||0,q=$("#fq").value.toLowerCase();
 return D.filter(r=>(!l||r.l===l)&&roleOk(r)&&(!k||r.k===k)&&(!s||r.f.includes(s))&&r.s>=m&&(!q||(r.t+" "+r.v+" "+r.n+" "+r.pn+" "+r.a+" "+((r.wh||[]).join(" ")+(r.wh&&r.wh.length?" warhead":""))).toLowerCase().includes(q)))
 .sort((a,b)=>{const x=a[sortK],y=b[sortK];return (x>y?1:x<y?-1:0)*sortD||(b.d>a.d?1:-1)})}
function render(){const R=rows();$("#cnt").textContent=`${R.length} shown`;
 $("#tb").innerHTML=R.slice(0,3000).map(r=>{const id=r.pn||(r.doi?"doi:"+r.doi:"")||(r.pmid?"PMID "+r.pmid:"");
 const xl=r.x.map(u=>{let h;try{h=new URL(u).hostname.replace(/^www\./,"")}catch(e){h="link"}return `<a href="${esc(u)}" target="_blank" rel="noopener">${esc(h)}</a>`}).join("");
 const ro=r.role?`<span class="ro ${ROLECLS[r.role]||""}" title="${esc(r.rr)}">${esc(ROLELAB[r.role]||r.role)}${r.role==="handle"?" "+esc(r.l):""}</span>`:"";
 const wh=(r.wh&&r.wh.length)?`<span class="ro ro-h" title="full-text scan found this E3 recruiter warhead named in the patent — review">⚠ ${esc(r.wh.join("/"))} warhead</span>`:"";
 return `<tr><td class="num">${r.s}</td><td>${ro}${wh}</td><td><span class="chip">${esc(r.l)}</span></td><td>${esc(r.k)}</td><td style="white-space:nowrap">${esc(r.d)}</td>
 <td class="t"><a href="${esc(r.u)}" target="_blank" rel="noopener">${esc(r.t)||esc(r.u)}</a><div class="sn">${esc(id)} · via ${r.f.map(esc).join(", ")}</div>${r.n?`<div class="sn">${esc(r.n.slice(0,280))}${r.n.length>280?"…":""}</div>`:""}<div class="xl">${xl}</div></td>
 <td>${esc(r.v)}</td></tr>`}).join("")+(R.length>3000?`<tr><td colspan=7 class="mut">Showing first 3000 — narrow the filters or use results.csv.</td></tr>`:"")}
document.querySelectorAll("#view-s th[data-k]").forEach(th=>th.onclick=()=>{const k=th.dataset.k;sortD=k===sortK?-sortD:(k==="s"||k==="d"?-1:1);sortK=k;render()});
["#fl","#fr","#fk","#fs","#fm","#fq"].forEach(s=>$(s).addEventListener("input",render));
$("#dl").onclick=e=>{e.preventDefault();const R=rows(),c=["ligase","role","role_reason","score","type","date","title","url","id","venue"];
 const q=v=>`"${String(v??"").replace(/"/g,'""')}"`;const csv=[c.join(",")].concat(R.map(r=>[r.l,r.role,r.rr,r.s,r.k,r.d,r.t,r.u,r.pn||r.doi||r.pmid,r.v].map(q).join(","))).join("\n");
 const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([csv],{type:"text/csv"}));a.download="e3_binder_sources.csv";a.click()};
render();

// ---- Compounds tab ----
const PLAB={mw:"MW",logp:"cLogP",hbd:"HBD",hba:"HBA",tpsa:"TPSA",rotb:"RotB",aromatic_rings:"ArR",heavy_atoms:"HAC",fsp3:"Fsp3",qed:"QED",ro5_violations:"Ro5v",cmpo:"CNS MPO⁴"};
const PTIP={aff:"strongest affinity Ki/Kd/IC50/EC50 (nM)",mw:"molecular weight",logp:"calculated logP",hbd:"H-bond donors",hba:"H-bond acceptors",tpsa:"topological polar surface area (Å²)",rotb:"rotatable bonds",aromatic_rings:"aromatic rings",heavy_atoms:"heavy-atom count",fsp3:"fraction sp3 carbons",qed:"quantitative estimate of drug-likeness (0–1)",ro5_violations:"Lipinski Ro5 violations",cmpo:"partial Pfizer CNS MPO, 0–4 (MW, cLogP, TPSA, HBD; excludes cLogD & pKa) — read with ionization"};
// one min–max range filter per numeric column: affinity, CNS MPO, then every property
const RNGKEYS=[["aff","Aff nM"],["cmpo","CNS MPO⁴"]].concat(PROPKEYS.map(k=>[k,PLAB[k]||k]));
function flClass(f){f=f.toLowerCase();return f.includes("fragment")?"frag":f.includes("bro5")||f.includes("protac")||f.includes("large")?"bro5":f.includes("ro5")||f.includes("veber")||f.includes("qed")?"ro5":""}
if(!CMPD.length){$("#tab-c").classList.add("hide")}
else{
 for(const v of [...new Set(CMPD.map(c=>c.l))].sort())$("#cl").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 for(const v of [...new Set(CMPD.map(c=>c.mod).filter(Boolean))].sort())$("#cmod").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 for(const v of ["promising","borderline","unlikely","unlikely (anionic)"].filter(v=>CMPD.some(c=>c.cns===v)))$("#ccns").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 for(const v of ["oral-friendly","oral-borderline","oral-unlikely","beyond-Ro5 (degrader space)"].filter(v=>CMPD.some(c=>c.oral===v)))$("#coral").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 for(const v of [...new Set(CMPD.map(c=>c.ion).filter(Boolean))].sort())$("#cion").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 for(const v of [...new Set(CMPD.map(c=>c.cls).filter(Boolean))].sort())$("#ccls").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 for(const v of [...new Set(CMPD.map(c=>c.asy).filter(Boolean))].sort())$("#casy").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 for(const v of [...new Set(CMPD.map(c=>c.rec).filter(Boolean))].sort())$("#crec").insertAdjacentHTML("beforeend",`<option value="${esc(v)}">recruits ${esc(v)}</option>`);
 for(const v of [...new Set(CMPD.flatMap(c=>c.fl||[]))].sort())$("#cfg").insertAdjacentHTML("beforeend",`<option>${esc(v)}</option>`);
 $("#cranges").innerHTML=RNGKEYS.map(([k,lab])=>`<span class="rng mut" title="${esc(PTIP[k]||lab)} (min–max)">${esc(lab)} <input id="rmin_${k}" type="number" step="any" placeholder="min"><span>–</span><input id="rmax_${k}" type="number" step="any" placeholder="max"></span>`).join("");
 const CLSCLS={"PROTAC / bifunctional":"cl-protac","ligand / binder":"cl-ligand","molecular glue?":"cl-glue","fragment":"cl-frag","recruiter warhead":"cl-warhead"};
 const MODCLS={"PROTAC / bifunctional":"cl-protac","degrader warhead (vs POI)":"cl-warhead","reference warhead":"cl-warhead","patent structure":"cl-glue","fragment":"cl-frag","standalone E3 ligand":"cl-ligand","ligand (vs other target)":"cl-ligand"};
 const CNSCLS={"promising":"ro-t","borderline":"ro-u","unlikely":"ro-l","unlikely (anionic)":"ro-l"};
 const ORALCLS={"oral-friendly":"ro-t","oral-borderline":"ro-u","oral-unlikely":"ro-l","beyond-Ro5 (degrader space)":"ro-l"};
 $("#chead").innerHTML=`<th data-c="aff">Affinity</th><th data-c="mod" title="standalone E3 ligand vs a warhead carried in a PROTAC/degrader vs a full bifunctional">Modality</th><th data-c="cmpo" title="${esc(PTIP.cmpo)}">CNS pot.</th><th data-c="oral" title="oral-absorption potential (Ro5 + Veber)">Oral pot.</th><th data-c="ion" title="predominant ionization at pH 7.4">Ion.</th><th data-c="asy">Assay</th><th data-c="cls">Class</th><th data-c="rec">Recruiter</th><th data-c="tgt">Measured vs</th><th data-c="l">Ligase</th><th data-c="nm">Name</th><th>SMILES</th>`+PROPKEYS.map(k=>`<th data-c="${k}">${PLAB[k]}</th>`).join("")+`<th>Flags</th><th>Links</th>`;
 let csK="aff",csD=1;
 const cnum=(x)=>x===null||x===undefined||x===""?null:+x;
 function crows(){const l=$("#cl").value,cls=$("#ccls").value,asy=$("#casy").value,rec=$("#crec").value,fg=$("#cfg").value,q=$("#cq").value.toLowerCase();
  const mod=$("#cmod").value,cns=$("#ccns").value,oral=$("#coral").value,ion=$("#cion").value;
  const rg=RNGKEYS.map(([k])=>[k,cnum($("#rmin_"+k).value),cnum($("#rmax_"+k).value)]).filter(r=>r[1]!==null||r[2]!==null);
  return CMPD.filter(c=>{
   if(l&&c.l!==l)return false;if(cls&&c.cls!==cls)return false;if(asy&&c.asy!==asy)return false;
   if(mod&&c.mod!==mod)return false;if(cns&&c.cns!==cns)return false;if(oral&&c.oral!==oral)return false;if(ion&&c.ion!==ion)return false;
   if(rec==="__any"){if(!c.rec)return false;}else if(rec&&c.rec!==rec)return false;
   if(fg&&!(c.fl||[]).includes(fg))return false;
   for(const [k,mn,mx] of rg){const v=c[k];
    if(mn!==null&&(v===null||v===undefined||v<mn))return false;
    if(mx!==null&&(v===null||v===undefined||v>mx))return false;}
   if(q&&!((c.sm||"")+" "+(c.ik||"")+" "+(c.id||"")+" "+(c.nm||"")+" "+(c.tgt||"")).toLowerCase().includes(q))return false;
   return true;})
  .sort((a,b)=>{let x=a[csK],y=b[csK];if(x===null||x===undefined)return 1;if(y===null||y===undefined)return -1;return (x>y?1:x<y?-1:0)*csD})}
 function crender(){const R=crows();$("#ccnt").textContent=`${R.length} compounds`;
  $("#ctb").innerHTML=R.slice(0,2000).map(c=>{
   const aff=c.aff!==null?`${c.at||""} ${c.aff>=1e4?(c.aff/1000).toFixed(0)+" µM":c.aff.toFixed(c.aff<10?2:0)+" nM"}`:(c.pc?"pChEMBL "+c.pc:"—");
   const mod=c.mod?`<span class="fl ${MODCLS[c.mod]||''}">${esc(c.mod)}</span>`:"";
   const cmpo=c.cmpo??null;
   const cns=c.cns?`<span class="ro ${CNSCLS[c.cns]||''}" title="partial CNS MPO ${cmpo??'?'}/4${c.ion?' · '+esc(c.ion):''}">${cmpo!==null?cmpo.toFixed(1)+" ":""}${esc(c.cns)}</span>`:(cmpo!==null?`<span class="num">${cmpo.toFixed(1)}</span>`:"");
   const oral=c.oral?`<span class="ro ${ORALCLS[c.oral]||''}">${esc(c.oral)}</span>`:"";
   const ion=c.ion?`<span class="fl ${c.ion==='acid'||c.ion==='zwitterion'?'bro5':''}" title="predominant ionization at pH 7.4">${esc(c.ion)}</span>`:"";
   const asy=c.asy?`<span class="ro ${c.asy==='binding'?'ro-t':'ro-u'}" title="${esc(c.ad||'')}">${esc(c.asy)}</span>`:"";
   const cls=c.cls?`<span class="fl ${CLSCLS[c.cls]||''}" title="${esc((c.cn||[]).join('; '))}">${esc(c.cls)}</span>`:"";
   const rec=c.rec?`<span class="fl cl-warhead" title="contains a ${esc(c.rec)} recruiter warhead">${esc(c.rec)}</span>`:"";
   const tgt=c.tgt?`<span class="chip" title="activity measured against this protein (the E3 is the handle here)">${esc(c.tgt.slice(0,34))}</span>`:"";
   const isref=c.src==="reference";
   const nm=c.nm?`<span${isref?' class="refnm" title="curated reference recruiter"':''}>${esc((c.nm||"").slice(0,28))}${isref?" ★":""}</span>`:"";
   const links=[c.u?`<a href="${esc(c.u)}" target="_blank" rel="noopener">${esc(c.src)}</a>`:(isref?'reference':''),c.doc?`<a href="${esc(c.doc)}" target="_blank" rel="noopener">doc</a>`:""].filter(Boolean).join(" ");
   const fl=(c.fl||[]).map(f=>`<span class="fl ${flClass(f)}">${esc(f)}</span>`).join("");
   const props=PROPKEYS.map(k=>`<td class="num">${c[k]??""}</td>`).join("");
   return `<tr${isref?' class="refrow"':''}><td class="num" style="white-space:nowrap">${esc(aff)}${c.ph&&c.ph!=="0"?` <span class="chip">Ph ${esc(c.ph)}</span>`:""}</td><td>${mod}</td><td>${cns}</td><td>${oral}</td><td>${ion}</td><td>${asy}</td><td>${cls}</td><td>${rec}</td><td>${tgt}</td><td><span class="chip">${esc(c.l)}</span></td><td>${nm}</td>
   <td class="sm" title="${esc(c.sm)}">${esc((c.sm||"").slice(0,48))}${(c.sm||"").length>48?"…":""}</td>${props}<td>${fl}</td><td class="xl">${links}</td></tr>`}).join("")
   +(R.length>2000?`<tr><td colspan="99" class="mut">First 2000 shown — narrow filters or use compounds.csv.</td></tr>`:"")}
 document.querySelectorAll("#chead th[data-c]").forEach(th=>th.onclick=()=>{const k=th.dataset.c;csD=k===csK?-csD:(k==="l"||k==="cls"||k==="asy"?1:1);csK=k;if(k==="aff"&&csD!==-1)csD=1;crender()});
 ["#cl","#cmod","#ccns","#coral","#cion","#ccls","#casy","#crec","#cfg","#cq"].forEach(s=>$(s).addEventListener("input",crender));
 $("#cranges").addEventListener("input",crender);
 $("#cdl").onclick=e=>{e.preventDefault();const R=crows();const cols=["ligase","modality","cns_mpo4","cns_potential","oral_potential","ionization","class","recruiter","measured_vs","name","affinity_type","affinity_nM","pchembl","assay","assay_desc","max_phase",...PROPKEYS,"flags","class_notes","source","smiles","inchikey","chembl_id","source_url","doc_url"];
  const q=v=>`"${String(v??"").replace(/"/g,'""')}"`;
  const csv=[cols.join(",")].concat(R.map(c=>[c.l,c.mod,c.cmpo,c.cns,c.oral,c.ion,c.cls,c.rec,c.tgt,c.nm,c.at,c.aff,c.pc,c.asy,c.ad,c.ph,...PROPKEYS.map(k=>c[k]),(c.fl||[]).join("; "),(c.cn||[]).join("; "),c.src,c.sm,c.ik,c.id,c.u,c.doc].map(q).join(","))).join("\n");
  const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([csv],{type:"text/csv"}));a.download="e3_binder_compounds.csv";a.click()};
 crender();
}
function tab(s){$("#view-s").classList.toggle("hide",!s);$("#view-c").classList.toggle("hide",s);$("#tab-s").classList.toggle("on",s);$("#tab-c").classList.toggle("on",!s)}
$("#tab-s").onclick=()=>tab(true);$("#tab-c").onclick=()=>tab(false);
</script></body></html>
"""
