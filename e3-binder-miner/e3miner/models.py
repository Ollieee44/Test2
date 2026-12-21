"""Record model, de-duplication and relevance scoring."""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field

from .ligases import Ligase

# Source categories shown in the report
PATENT = "patent"
ARTICLE = "article"
PREPRINT = "preprint"
ABSTRACT = "conference abstract / poster"
REVIEW = "review"
STRUCTURE = "structure (PDB)"
BIOACTIVITY = "bioactivity dataset"
PRESS = "press release / news"
TRIAL = "clinical trial"
REPOSITORY = "poster / slides / dataset"


@dataclass
class Record:
    title: str
    url: str
    source: str                 # which miner found it (europepmc, google_patents ...)
    kind: str                   # one of the category constants above
    ligase: str                 # Ligase.key
    date: str = ""              # ISO date or year
    snippet: str = ""
    doi: str = ""
    pmid: str = ""
    patent_number: str = ""
    venue: str = ""             # journal / assignee / outlet / conference
    authors: str = ""
    extra_links: list[str] = field(default_factory=list)
    extra: dict = field(default_factory=dict)
    score: float = 0.0
    found_by: list[str] = field(default_factory=list)
    role: str = ""              # target / handle / unclear (set by role.annotate)
    role_reason: str = ""

    def __post_init__(self):
        self.title = re.sub(r"\s+", " ", strip_tags(self.title or "")).strip()

    def key(self) -> str:
        if self.doi:
            return "doi:" + self.doi.lower().strip()
        if self.pmid:
            return "pmid:" + self.pmid
        if self.patent_number:
            return "pat:" + normalize_patent(self.patent_number)
        return "url:" + re.sub(r"^https?://(www\.)?", "", self.url.lower()).rstrip("/")

    def to_dict(self):
        return asdict(self)


def normalize_patent(num: str) -> str:
    """WO2012010855A1 / WO-2012010855-A1 / WO2012010855 -> WO2012010855"""
    n = re.sub(r"[\s\-/,]", "", num.upper())
    m = re.match(r"^([A-Z]{2}\d+)([A-Z]\d?)?$", n)
    return m.group(1) if m else n


def clean_doi(doi: str | None) -> str:
    if not doi:
        return ""
    return re.sub(r"^https?://(dx\.)?doi\.org/", "", doi.strip(), flags=re.I)


TAG_RE = re.compile(r"<[^>]+>")


def strip_tags(s: str | None) -> str:
    if not s:
        return ""
    s = TAG_RE.sub("", s)
    s = s.replace("&hellip;", "…").replace("&amp;", "&").replace("&quot;", '"')
    s = s.replace("&#39;", "'").replace("&lt;", "<").replace("&gt;", ">").replace("&nbsp;", " ")
    return re.sub(r"\s+", " ", s).strip()


# ---------------------------------------------------------------- scoring
STRONG = [
    "protac", "degrader", "molecular glue", "ligand", "binder", "recruit",
    "handle", "small molecule", "small-molecule", "covalent", "fragment",
    "co-crystal", "cocrystal", "crystal structure", "kd", "ic50", "affinity",
    "bifunctional", "chimera", "targeted protein degradation", "inhibitor",
    "chemical probe", "hit", "compound", "e3 ligase ligand",
]
_STRONG_RE = [re.compile(r"\b" + re.escape(t) + r"s?\b", re.I) for t in STRONG]


def score(rec: Record, lig: Ligase) -> float:
    """0..10 heuristic relevance: is this about binding/drugging *this* ligase?"""
    title = rec.title or ""
    body = f"{rec.snippet} {rec.extra.get('keywords', '')}"
    s = 0.0
    lig_terms = [lig.gene, lig.key, *lig.terms, *lig.extra_genes]
    lig_res = [re.compile(r"(?<![A-Za-z0-9])" + re.escape(t) + r"(?![A-Za-z0-9])", re.I)
               for t in lig_terms if len(t) >= 3]
    if any(r.search(title) for r in lig_res):
        s += 4
    elif any(r.search(body) for r in lig_res):
        s += 2
    t_hits = sum(1 for r in _STRONG_RE if r.search(title))
    b_hits = sum(1 for r in _STRONG_RE if r.search(body))
    s += min(3, 1.5 * t_hits) + min(2, 0.5 * b_hits)
    # structured sources are inherently on-target
    if rec.kind in (STRUCTURE, BIOACTIVITY):
        s += 3
    if rec.kind == PATENT and re.search(r"degrad|ligand|binder|bifunctional|e3", title, re.I):
        s += 1
    return round(min(10.0, s), 1)


def merge(records: list[Record]) -> list[Record]:
    """De-duplicate across sources (same DOI / PMID / patent family / URL, per
    ligase), keeping the richest record and noting every source that found it."""
    out: dict[tuple[str, str], Record] = {}
    for r in records:
        k = (r.ligase, r.key())
        if k not in out:
            r.found_by = sorted(set(r.found_by or [r.source]))
            out[k] = r
            continue
        cur = out[k]
        cur.found_by = sorted(set(cur.found_by) | {r.source})
        if r.url and r.url != cur.url and r.url not in cur.extra_links:
            cur.extra_links.append(r.url)
        for f in ("snippet", "doi", "pmid", "patent_number", "venue", "authors", "date"):
            if len(getattr(r, f) or "") > len(getattr(cur, f) or ""):
                setattr(cur, f, getattr(r, f))
        cur.score = max(cur.score, r.score)
        for k2, v in r.extra.items():
            cur.extra.setdefault(k2, v)
    res = list(out.values())
    # bonus for being found by several independent sources
    for r in res:
        if len(r.found_by) > 1:
            r.score = round(min(10.0, r.score + 0.5 * (len(r.found_by) - 1)), 1)
    res.sort(key=lambda r: r.date or "", reverse=True)   # newest first ...
    res.sort(key=lambda r: -r.score)                     # ... within score
    return res
