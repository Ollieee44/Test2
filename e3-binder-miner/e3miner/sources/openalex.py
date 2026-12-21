"""OpenAlex: ~250M scholarly works incl. conference abstracts (e.g. AACR /
ACS / EFMC meeting supplements), posters with DOIs, theses, preprints and
book chapters.  Set OPENALEX_API_KEY if you have one."""

from __future__ import annotations

import os

from ..models import ABSTRACT, ARTICLE, PREPRINT, REVIEW, Record, clean_doi
from . import lig_terms

NAME = "openalex"
DESCRIPTION = "OpenAlex: articles, conference abstracts/posters, preprints, theses"
DEFAULT = True
API = "https://api.openalex.org/works"


def _abstract(inv):
    if not inv:
        return ""
    pos = []
    for w, idxs in inv.items():
        for i in idxs:
            pos.append((i, w))
    return " ".join(w for _, w in sorted(pos))


def build_filter(lig, cfg):
    lt = " OR ".join(f'"{t}"' for t in lig_terms(lig))
    ct = " OR ".join(f'"{t}"' for t in cfg.context_terms)
    field = "fulltext.search" if cfg.broad else "title_and_abstract.search"
    f = [f"{field}:({lt}) AND ({ct})"]
    if cfg.since:
        f.append(f"from_publication_date:{cfg.since}-01-01")
    return ",".join(f)


def _kind(w):
    t = (w.get("type") or "").lower()
    venue = (((w.get("primary_location") or {}).get("source") or {}).get("display_name") or "")
    if t == "preprint" or "rxiv" in venue.lower():
        return PREPRINT
    if t in ("review",):
        return REVIEW
    # meeting abstracts are often typed "article"/"paratext" but live in
    # supplements or have "Abstract" in the title
    title = (w.get("title") or "")
    if t in ("paratext", "other", "peer-review") or "abstract" in title.lower()[:20] \
            or "supplement" in venue.lower() or "poster" in title.lower():
        return ABSTRACT
    return ARTICLE


def search(http, lig, cfg):
    params = {
        # cursor paging needs an API key; plain page= paging works anonymously
        # for the first 10,000 results, which is plenty per ligase
        "filter": build_filter(lig, cfg), "per-page": 200, "page": 1,
        "select": "id,doi,title,publication_date,type,primary_location,authorships,"
                  "abstract_inverted_index,ids,cited_by_count,biblio",
    }
    if os.environ.get("OPENALEX_API_KEY"):
        params["api_key"] = os.environ["OPENALEX_API_KEY"]
    got = 0
    while got < cfg.max_results:
        data = http.json(API, params=params)
        results = data.get("results", [])
        if not results:
            break
        for w in results:
            got += 1
            loc = w.get("primary_location") or {}
            src = loc.get("source") or {}
            doi = clean_doi(w.get("doi"))
            url = loc.get("landing_page_url") or (f"https://doi.org/{doi}" if doi else w["id"])
            pmid = ((w.get("ids") or {}).get("pmid") or "").rsplit("/", 1)[-1]
            yield Record(
                title=w.get("title") or "", url=url, source=NAME, kind=_kind(w),
                ligase=lig.key, date=w.get("publication_date", ""),
                snippet=_abstract(w.get("abstract_inverted_index"))[:1500],
                doi=doi, pmid=pmid, venue=src.get("display_name", "") or "",
                authors=", ".join(a["author"]["display_name"] for a in (w.get("authorships") or [])[:6]),
                extra_links=[x for x in [loc.get("pdf_url"), w["id"]] if x],
                extra={"cited_by": w.get("cited_by_count", 0), "openalex_type": w.get("type")},
            )
            if got >= cfg.max_results:
                break
        if len(results) < params["per-page"] or params["page"] * params["per-page"] >= 10000:
            break
        params["page"] += 1
