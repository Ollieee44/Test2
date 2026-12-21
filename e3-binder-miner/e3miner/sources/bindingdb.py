"""BindingDB: measured affinities (Ki/Kd/IC50/EC50) for the ligase, grouped by
the article / patent / dataset they were curated from."""

from __future__ import annotations

from collections import defaultdict

from ..models import BIOACTIVITY, Record
from . import uniprot_accessions

NAME = "bindingdb"
DESCRIPTION = "BindingDB: measured affinities grouped by source paper/patent"
DEFAULT = True
API = "https://bindingdb.org/rest/getLigandsByUniprots"


def search(http, lig, cfg):
    accs = [a for g in [lig.gene, *lig.extra_genes] for a in uniprot_accessions(http, g)]
    if not accs:
        return
    data = http.json(API, params={"uniprot": ",".join(accs), "cutoff": 100000,
                                  "response": "application/json"})
    body = next(iter(data.values()), {}) if isinstance(data, dict) else {}
    rows = body.get("affinities") or []
    groups = defaultdict(list)
    for r in rows:
        key = r.get("pmid") or r.get("doi") or ""
        if key:
            groups[(r.get("pmid") or "", r.get("doi") or "")].append(r)
    ranked = sorted(groups.items(), key=lambda kv: -len(kv[1]))[: cfg.max_results]
    for (pmid, doi), rs in ranked:
        best = min(rs, key=lambda r: _num(r.get("affinity")))
        url = (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else f"https://doi.org/{doi}")
        yield Record(
            title=f"BindingDB curated set: {len(rs)} affinities vs {rs[0].get('query', lig.gene)}"
                  + (f" (PMID {pmid})" if pmid else f" (DOI {doi})"),
            url=url, source=NAME, kind=BIOACTIVITY, ligase=lig.key,
            pmid=pmid,
            # BindingDB's own 10.7270 DOIs are dataset DOIs, not the article's
            doi="" if doi.startswith("10.7270") else doi,
            snippet=(f"{len(rs)} measured binders; best {best.get('affinity_type')} = "
                     f"{best.get('affinity')} nM; e.g. SMILES {best.get('smile', '')[:200]}"),
            extra_links=[f"https://doi.org/{doi}"] if doi else [],
            extra={"n_compounds": len({r.get('monomerid') for r in rs}),
                   "best_affinity_nM": best.get("affinity")},
        )


def _num(x):
    try:
        return float(str(x).lstrip("<>~= "))
    except ValueError:
        return 1e12
