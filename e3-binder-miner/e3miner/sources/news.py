"""Press releases and news: PR Newswire search, Google News RSS and Bing News
RSS.  News queries require the ligase name *and* a drug-discovery term, since
company press releases rarely use academic phrasing."""

from __future__ import annotations

import email.utils
import xml.etree.ElementTree as ET
from urllib.parse import urljoin

from ..models import PRESS, Record, strip_tags
from . import lig_terms

NAME = "news"
DESCRIPTION = "Press releases & news: PR Newswire, Google News, Bing News"
DEFAULT = True

NEWS_CONTEXT = ["degrader", "PROTAC", "molecular glue", "ligand", "binder", "E3 ligase"]


def _date(s):
    try:
        return email.utils.parsedate_to_datetime(s).date().isoformat()
    except Exception:
        return ""


def _rss(http, url, params, lig, outlet_default, since):
    try:
        root = ET.fromstring(http.text(url, params=params))
    except ET.ParseError:
        return
    for it in root.iter("item"):
        title = strip_tags(it.findtext("title"))
        src = it.find("source")
        outlet = (src.text if src is not None and src.text else outlet_default)
        date = _date(it.findtext("pubDate") or "")
        if since and date and int(date[:4]) < since:
            continue
        yield Record(title=title, url=it.findtext("link") or "", source=NAME, kind=PRESS,
                     ligase=lig.key, date=date, venue=outlet,
                     snippet=strip_tags(it.findtext("description"))[:800])


def _prnewswire(http, lig, cfg):
    try:
        from bs4 import BeautifulSoup
    except ImportError:  # optional dependency
        return
    for term in lig_terms(lig)[:3]:
        kw = f'{term} {"degrader"}' if len(term) > 3 else f"{term} E3 ligase"
        for page in range(1, 4):
            html = http.text("https://www.prnewswire.com/search/news/",
                             params={"keyword": kw, "page": page, "pagesize": 100})
            soup = BeautifulSoup(html, "html.parser")
            cards = soup.select("a.news-release")
            if not cards:
                break
            for a in cards:
                h3 = a.find_parent("h3")
                small = h3.find("small") if h3 else None
                p = h3.find_next_sibling("p") if h3 else None
                snippet = p.get_text(" ", strip=True) if p else ""
                title = a.get_text(" ", strip=True)
                text = f"{title} {snippet}".lower()
                if term.lower() not in text and not any(c.lower() in text for c in NEWS_CONTEXT):
                    continue
                yield Record(title=title, url=urljoin("https://www.prnewswire.com", a["href"]),
                             source=NAME, kind=PRESS, ligase=lig.key,
                             date=_date_prn(small.get_text(strip=True) if small else ""),
                             venue="PR Newswire", snippet=snippet)
            if len(cards) < 100:
                break


def _date_prn(s):
    from datetime import datetime
    for fmt in ("%b %d, %Y, %H:%M ET", "%b %d, %Y"):
        try:
            return datetime.strptime(s, fmt).date().isoformat()
        except ValueError:
            pass
    return ""


def search(http, lig, cfg):
    terms = lig_terms(lig)
    lt = " OR ".join(f'"{t}"' for t in terms)
    ct = " OR ".join(f'"{t}"' for t in NEWS_CONTEXT)
    query = f"({lt}) ({ct})"
    n = 0
    gen = [
        _rss(http, "https://news.google.com/rss/search",
             {"q": query, "hl": "en-US", "gl": "US", "ceid": "US:en"}, lig, "Google News", cfg.since),
        _rss(http, "https://www.bing.com/news/search",
             {"q": query, "format": "rss", "count": 100}, lig, "Bing News", cfg.since),
        _prnewswire(http, lig, cfg),
    ]
    for g in gen:
        for r in g:
            yield r
            n += 1
            if n >= cfg.max_results:
                return
