"""Fetch a patent's full text (abstract + description + claims) from its
Google Patents page.

The Google Patents *search* XHR only matches a patent's title, abstract and
claims, so a patent that uses an E3 recruiter warhead but is titled/claimed
around its own target (e.g. a STAT6 degrader whose VHL ligand is only defined in
the description and drawn in the examples) is invisible to a ligase-name search.
The *page* for a known publication number, however, carries the whole
description. Fetching that and running `warhead_scan` over it is what lets the
pipeline tag which recruiter a patent actually carries, rather than only which
ligase it names in a searchable field.
"""

from __future__ import annotations

import re

from .models import strip_tags

_PAGE = "https://patents.google.com/patent/{}/en"
# The content-bearing regions of the page, in order. Restricting to these keeps
# out navigation, "similar documents" and citation lists (other patents' text).
_SECTIONS = [
    re.compile(r'<section[^>]+itemprop="abstract".*?</section>', re.I | re.S),
    re.compile(r'<section[^>]+itemprop="description".*?</section>', re.I | re.S),
    re.compile(r'<section[^>]+itemprop="claims".*?</section>', re.I | re.S),
]


def extract(html: str) -> str:
    """Plain text of a Google Patents page's abstract/description/claims.
    Falls back to the whole stripped page if the expected sections are absent."""
    parts = [m.group(0) for rx in _SECTIONS for m in [rx.search(html or "")] if m]
    chunk = "\n".join(parts) if parts else (html or "")
    return strip_tags(re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", chunk, flags=re.I | re.S))


def fetch_text(http, patent_number: str) -> str:
    """Full text for a publication number (e.g. 'WO2026215237A1'), or '' on
    failure. Uses the shared Http layer, so it is cached and throttled."""
    if not patent_number:
        return ""
    try:
        html = http.text(_PAGE.format(patent_number))
    except Exception:
        return ""
    return extract(html)
