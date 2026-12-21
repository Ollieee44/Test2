"""SureChEMBL enrichment.

SureChEMBL (EBI) extracts chemical structures from the full text and images of
patents. Its public REST API does not currently support relevance-ranked
target-based text search (results come back date-sorted) or reliable per-patent
compound extraction (the LeadMine endpoint 500s), so e3miner does not query it as
a search source. What is reliable is the per-patent page, which lists every
compound SureChEMBL pulled out of that document with structures and SMILES.

So for every patent we find (via Google Patents, Europe PMC, ChEMBL ...), we add
a direct link to its SureChEMBL page — a one-click route from a patent hit to the
chemistry extracted from it, including compounds that never reach ChEMBL/BindingDB.
"""

from __future__ import annotations

import re

from .models import PATENT, normalize_patent

PATENT_URL = "https://www.surechembl.org/patent/{}"


def ucid(patent_number: str) -> str:
    """Patent publication number -> SureChEMBL UCID (e.g. US10787443B2 ->
    US-10787443-B2, WO2019107993A1 -> WO-2019107993-A1)."""
    n = re.sub(r"[\s/.-]", "", (patent_number or "").upper())
    m = re.match(r"^([A-Z]{2})(\d+)([A-Z]\d?)?$", n)
    if not m:
        return ""
    cc, num, kind = m.group(1), m.group(2), m.group(3) or ""
    return f"{cc}-{num}-{kind}" if kind else f"{cc}-{num}"


def patent_url(patent_number: str) -> str:
    u = ucid(patent_number)
    return PATENT_URL.format(u) if u else ""


def enrich(records) -> int:
    """Append a SureChEMBL extracted-chemistry link to every patent record.
    Returns how many records were enriched."""
    n = 0
    for r in records:
        pn = r.patent_number or (normalize_patent(r.patent_number) if r.patent_number else "")
        if r.kind != PATENT and not pn:
            continue
        url = patent_url(r.patent_number)
        if url and url not in r.extra_links and url != r.url:
            r.extra_links.append(url)
            r.extra["surechembl"] = url
            n += 1
    return n
