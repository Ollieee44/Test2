"""Semantic Scholar bulk search. Unauthenticated use is heavily rate limited;
set S2_API_KEY for reliable runs."""

from __future__ import annotations

import os

from ..models import ABSTRACT, ARTICLE, PREPRINT, REVIEW, Record
from . import lig_terms

NAME = "semanticscholar"
DESCRIPTION = "Semantic Scholar: articles, conference papers, preprints"
DEFAULT = True
API = "https://api.semanticscholar.org/graph/v1/paper/search/bulk"


def build_query(lig, cfg):
    lt = " | ".join(f'"{t}"' for t in lig_terms(lig))
    ct = " | ".join(f'"{t}"' for t in cfg.context_terms)
    return f"({lt}) + ({ct})"


def _kind(types, venue):
    t = " ".join(types or []).lower()
    if "review" in t:
        return REVIEW
    if "conference" in t and "abstract" in (venue or "").lower():
        return ABSTRACT
    if "rxiv" in (venue or "").lower():
        return PREPRINT
    return ARTICLE


def search(http, lig, cfg):
    headers = {"x-api-key": os.environ["S2_API_KEY"]} if os.environ.get("S2_API_KEY") else None
    params = {
        "query": build_query(lig, cfg),
        "fields": "title,abstract,year,publicationDate,externalIds,venue,url,"
                  "publicationTypes,authors,citationCount,openAccessPdf",
    }
    if cfg.since:
        params["year"] = f"{cfg.since}-"
    got = 0
    while got < cfg.max_results:
        data = http.json(API, params=params, headers=headers)
        for p in data.get("data") or []:
            got += 1
            ids = p.get("externalIds") or {}
            pdf = (p.get("openAccessPdf") or {}).get("url")
            yield Record(
                title=p.get("title") or "", url=p.get("url") or "", source=NAME,
                kind=_kind(p.get("publicationTypes"), p.get("venue")), ligase=lig.key,
                date=p.get("publicationDate") or str(p.get("year") or ""),
                snippet=(p.get("abstract") or "")[:1500], doi=ids.get("DOI", "") or "",
                pmid=str(ids.get("PubMed", "") or ""), venue=p.get("venue") or "",
                authors=", ".join(a.get("name", "") for a in (p.get("authors") or [])[:6]),
                extra_links=[pdf] if pdf else [],
                extra={"cited_by": p.get("citationCount", 0)},
            )
            if got >= cfg.max_results:
                return
        if not data.get("token"):
            break
        params["token"] = data["token"]
