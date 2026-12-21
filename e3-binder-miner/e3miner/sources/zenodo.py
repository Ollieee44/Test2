"""Zenodo: posters, slide decks, conference presentations, theses, datasets."""

from __future__ import annotations

from ..models import ABSTRACT, REPOSITORY, Record, clean_doi, strip_tags
from . import lig_terms

NAME = "zenodo"
DESCRIPTION = "Zenodo: posters, presentations, datasets"
DEFAULT = True
API = "https://zenodo.org/api/records"


def search(http, lig, cfg):
    lt = " OR ".join(f'"{t}"' for t in lig_terms(lig))
    ct = " OR ".join(f'"{t}"' for t in cfg.context_terms)
    query = f"({lt}) AND ({ct})"
    if cfg.since:
        query += f" AND publication_date:[{cfg.since}-01-01 TO *]"
    page, got = 1, 0
    while got < cfg.max_results:
        data = http.json(API, params={"q": query, "size": 25, "page": page, "sort": "mostrecent"})
        hits = (data.get("hits") or {}).get("hits") or []
        if not hits:
            break
        for h in hits:
            got += 1
            md = h.get("metadata") or {}
            rtype = (md.get("resource_type") or {}).get("type", "")
            yield Record(
                title=md.get("title", ""), source=NAME, ligase=lig.key,
                kind=ABSTRACT if rtype in ("poster", "presentation") else REPOSITORY,
                url=(h.get("links") or {}).get("self_html") or f"https://zenodo.org/records/{h.get('id')}",
                date=md.get("publication_date", ""), doi=clean_doi(h.get("doi")),
                snippet=strip_tags(md.get("description"))[:1500],
                authors=", ".join(c.get("name", "") for c in (md.get("creators") or [])[:6]),
                venue=f"Zenodo ({rtype})",
            )
            if got >= cfg.max_results:
                return
        page += 1
