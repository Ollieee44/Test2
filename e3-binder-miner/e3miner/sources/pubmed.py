"""PubMed via NCBI E-utilities. Set NCBI_API_KEY to raise the rate limit."""

from __future__ import annotations

import os

from ..models import ABSTRACT, ARTICLE, PREPRINT, REVIEW, Record
from . import lig_terms

NAME = "pubmed"
DESCRIPTION = "PubMed / MEDLINE (incl. meeting abstracts in indexed supplements)"
DEFAULT = True
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def build_query(lig, cfg):
    f = "" if cfg.broad else "[tiab]"
    lt = " OR ".join(f'"{t}"{f}' for t in lig_terms(lig))
    ct = " OR ".join(f'"{t}"{f}' for t in cfg.context_terms)
    query = f"({lt}) AND ({ct})"
    if cfg.since:
        query += f" AND {cfg.since}:3000[dp]"
    return query


def _params(extra):
    p = {"db": "pubmed", "retmode": "json", "tool": "e3miner"}
    if os.environ.get("NCBI_API_KEY"):
        p["api_key"] = os.environ["NCBI_API_KEY"]
    p.update(extra)
    return p


def _kind(types):
    t = " ".join(types).lower()
    if "preprint" in t:
        return PREPRINT
    if "congress" in t or "meeting abstract" in t:
        return ABSTRACT
    if "review" in t:
        return REVIEW
    return ARTICLE


def search(http, lig, cfg):
    es = http.json(BASE + "esearch.fcgi", params=_params({
        "term": build_query(lig, cfg), "retmax": min(cfg.max_results, 9999), "sort": "relevance"}))
    ids = es.get("esearchresult", {}).get("idlist", [])
    for i in range(0, len(ids), 200):
        chunk = ids[i:i + 200]
        summ = http.json(BASE + "esummary.fcgi", params=_params({"id": ",".join(chunk)}),
                         method="GET")
        res = summ.get("result", {})
        for pmid in chunk:
            d = res.get(pmid)
            if not d:
                continue
            doi = next((a["value"] for a in d.get("articleids", []) if a.get("idtype") == "doi"), "")
            authors = ", ".join(a.get("name", "") for a in d.get("authors", [])[:6])
            yield Record(
                title=d.get("title", "").rstrip("."),
                url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                source=NAME, kind=_kind(d.get("pubtype", [])), ligase=lig.key,
                date=d.get("sortpubdate", "")[:10].replace("/", "-"),
                doi=doi, pmid=pmid, venue=d.get("fulljournalname", ""),
                authors=authors,
            )
