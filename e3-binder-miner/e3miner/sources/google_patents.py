"""Google Patents (worldwide: US, EP, WO, CN, JP, KR, AU ...) through the JSON
endpoint the patents.google.com web UI uses.  Undocumented, so requests are
throttled (2 s/request) and results are cached.

Focused mode requires the ligase name in the *claims* (CL=) and a binder /
degrader term anywhere; broad mode searches the full text for both."""

from __future__ import annotations

from urllib.parse import quote_plus

from ..models import PATENT, Record, strip_tags
from . import lig_terms

NAME = "google_patents"
DESCRIPTION = "Google Patents: worldwide patents & applications"
DEFAULT = True
API = "https://patents.google.com/xhr/query"

PATENT_CONTEXT = ["ligand", "binder", "degrader", "PROTAC", "molecular glue",
                  "bifunctional", "degradation", "small molecule", "inhibitor", "recruit"]


def _term(t):
    return f'"{t}"' if (" " in t or "-" in t) else t


def build_url(lig, cfg, page, num):
    lt = " OR ".join(_term(t) for t in lig_terms(lig))
    ct = " OR ".join(_term(t) for t in PATENT_CONTEXT)
    parts = [f"q=CL=({lt})" if not cfg.broad else f"q=({lt})", f"q=({ct})",
             f"num={num}", f"page={page}", "sort=new"]
    if cfg.since:
        parts.append(f"after=priority:{cfg.since}0101")
    return "&".join(parts)


def search(http, lig, cfg):
    num, page, got = 100, 0, 0
    while got < cfg.max_results:
        inner = build_url(lig, cfg, page, num)
        data = http.json(API, params={"url": inner, "exp": ""})
        res = data.get("results") or {}
        rows = [r for c in res.get("cluster", []) for r in c.get("result", [])]
        if not rows:
            break
        for r in rows:
            p = r.get("patent") or {}
            pn = p.get("publication_number") or r.get("id", "").split("/")[1]
            got += 1
            pdf = p.get("pdf")
            yield Record(
                title=strip_tags(p.get("title")), source=NAME, kind=PATENT, ligase=lig.key,
                url=f"https://patents.google.com/patent/{pn}/en",
                date=p.get("priority_date") or p.get("publication_date") or "",
                snippet=strip_tags(p.get("snippet"))[:1500],
                patent_number=pn, venue=strip_tags(p.get("assignee")),
                authors=strip_tags(p.get("inventor")),
                extra_links=[f"https://patentimages.storage.googleapis.com/{pdf}"] if pdf else [],
                extra={"priority_date": p.get("priority_date"),
                       "publication_date": p.get("publication_date"),
                       "filing_date": p.get("filing_date")},
            )
            if got >= cfg.max_results:
                return
        page += 1
        if page >= (res.get("total_num_pages") or 0):
            break


def web_link(lig, cfg):
    """A link the user can open to see the same search in the browser."""
    inner = build_url(lig, cfg, 0, 100).replace("&num=100&page=0", "")
    return "https://patents.google.com/?" + "&".join(
        k + "=" + quote_plus(v) for k, v in (p.split("=", 1) for p in inner.split("&")))
