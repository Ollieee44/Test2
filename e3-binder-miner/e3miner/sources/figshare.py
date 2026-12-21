"""figshare: posters, presentations, figures and datasets (incl. supplementary
material deposited by ACS, RSC, Taylor & Francis, PLOS ...)."""

from __future__ import annotations

import re

from ..models import ABSTRACT, REPOSITORY, Record, clean_doi
from . import lig_terms

NAME = "figshare"
DESCRIPTION = "figshare: posters, presentations, supplementary data"
DEFAULT = True
API = "https://api.figshare.com/v2/articles/search"


CONTEXT_RE = re.compile(r"ligand|binder|degrad|protac|glue|inhibitor|small.molecule|recruit|"
                        r"covalent|fragment|bifunctional|chimera|compound|probe|crystal", re.I)


def search(http, lig, cfg):
    """figshare's search ignores boolean operators, so search each ligase term
    on its own and keep only items whose title names the ligase *and* a binder
    concept (posters / presentations only need the ligase)."""
    got, seen = 0, set()
    for term in lig_terms(lig):
        term_re = re.compile(r"(?<![A-Za-z0-9])" + re.escape(term) + r"(?![A-Za-z0-9])", re.I)
        body = {"search_for": f'"{term}"', "page_size": 100, "page": 1,
                "order": "published_date", "order_direction": "desc"}
        if cfg.since:
            body["published_since"] = f"{cfg.since}-01-01"
        for _ in range(10):  # up to 1000 raw hits per term
            rows = http.json(API, method="POST", json_body=body)
            if not rows:
                break
            for a in rows:
                title, dtype = a.get("title", ""), a.get("defined_type_name", "")
                if a.get("id") in seen or not term_re.search(title):
                    continue
                poster = dtype in ("poster", "presentation")
                if not poster and not CONTEXT_RE.search(title):
                    continue
                seen.add(a.get("id"))
                got += 1
                yield Record(
                    title=title, source=NAME, ligase=lig.key,
                    kind=ABSTRACT if poster else REPOSITORY,
                    url=a.get("url_public_html") or a.get("url", ""),
                    date=(a.get("published_date") or "")[:10], doi=clean_doi(a.get("doi")),
                    venue=f"figshare ({dtype})",
                )
                if got >= cfg.max_results:
                    return
            if len(rows) < 100:
                break
            body["page"] += 1
