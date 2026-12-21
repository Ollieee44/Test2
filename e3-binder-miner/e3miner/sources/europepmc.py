"""Europe PMC: journal articles (MEDLINE + PMC full text), preprints (bioRxiv,
medRxiv, ChemRxiv, Research Square ...), patents (EPO/WIPO, source PAT),
Agricola, theses, and meeting abstracts indexed by MEDLINE."""

from __future__ import annotations

from ..models import (ABSTRACT, ARTICLE, PATENT, PREPRINT, REVIEW, Record,
                      clean_doi, strip_tags)
from . import or_group, lig_terms

NAME = "europepmc"
DESCRIPTION = "Europe PMC: articles, preprints, patents (PAT), meeting abstracts"
DEFAULT = True
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def build_query(lig, cfg):
    lt = or_group(lig_terms(lig))
    ct = or_group(cfg.context_terms)
    if cfg.broad:
        query = f"{lt} AND {ct}"
    else:
        query = f"(TITLE_ABS:{lt}) AND (TITLE_ABS:{ct} OR KW:{ct})"
    if cfg.since:
        query += f" AND PUB_YEAR:[{cfg.since} TO 3000]"
    return query


def _kind(r):
    src = r.get("source")
    types = [t.lower() for t in (r.get("pubTypeList") or {}).get("pubType", [])]
    if src == "PAT":
        return PATENT
    if src == "PPR" or "preprint" in types:
        return PREPRINT
    if any("congress" in t or "meeting" in t or "abstract" in t for t in types):
        return ABSTRACT
    if any("review" in t for t in types):
        return REVIEW
    return ARTICLE


def _url(r):
    src, rid = r.get("source"), r.get("id")
    if src == "PAT":
        return f"https://europepmc.org/article/PAT/{rid}"
    return f"https://europepmc.org/article/{src}/{rid}"


def search(http, lig, cfg):
    query = build_query(lig, cfg)
    cursor, got = "*", 0
    while got < cfg.max_results:
        data = http.json(API, params={
            "query": query, "format": "json", "resultType": "core",
            "pageSize": min(1000, cfg.max_results - got), "cursorMark": cursor,
        })
        results = data.get("resultList", {}).get("result", [])
        if not results:
            break
        for r in results:
            got += 1
            kind = _kind(r)
            links = []
            for u in (r.get("fullTextUrlList") or {}).get("fullTextUrl", []):
                if u.get("url") and u["url"] not in links:
                    links.append(u["url"])
            yield Record(
                title=strip_tags(r.get("title")),
                url=_url(r),
                source=NAME,
                kind=kind,
                ligase=lig.key,
                date=r.get("firstPublicationDate") or r.get("pubYear", ""),
                snippet=strip_tags(r.get("abstractText"))[:1500],
                doi=clean_doi(r.get("doi")),
                pmid=r.get("pmid", "") or "",
                patent_number=r.get("id", "") if kind == PATENT else "",
                venue=((r.get("journalInfo") or {}).get("journal") or {}).get("title", "")
                or r.get("bookOrReportDetails", {}).get("publisher", "")
                or (r.get("source") if kind == PREPRINT else ""),
                authors=r.get("authorString", "")[:300],
                extra_links=links[:5],
                extra={"keywords": "; ".join((r.get("keywordList") or {}).get("keyword", [])),
                       "epmc_source": r.get("source"),
                       "cited_by": r.get("citedByCount", 0)},
            )
        nxt = data.get("nextCursorMark")
        if not nxt or nxt == cursor:
            break
        cursor = nxt
