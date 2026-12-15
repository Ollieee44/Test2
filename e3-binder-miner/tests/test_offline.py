"""Offline tests: query building, scoring, de-duplication and report writing.
Run with:  python -m pytest tests  (or python tests/test_offline.py)"""

import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from e3miner.ligases import resolve  # noqa: E402
from e3miner.models import PATENT, ARTICLE, Record, merge, normalize_patent, score  # noqa: E402
from e3miner.report import meta_for, write_all  # noqa: E402
from e3miner.sources import Config, europepmc, google_patents, pubmed  # noqa: E402


def test_resolve_synonyms_and_custom():
    ligs = resolve(["ro52", "VHL", "RNF213"])
    assert [l.key for l in ligs] == ["TRIM21", "VHL", "RNF213"]
    assert ligs[2].family == "custom"


def test_queries_contain_terms():
    lig = resolve(["TRIM21"])[0]
    cfg = Config(since=2018)
    q = europepmc.build_query(lig, cfg)
    assert '"TRIM21"' in q and "TITLE_ABS" in q and "PUB_YEAR:[2018" in q
    assert '"TRIM21"[tiab]' in pubmed.build_query(lig, cfg)
    assert "CL=(TRIM21 OR Ro52)" in google_patents.build_url(lig, cfg, 0, 100)
    assert google_patents.web_link(lig, cfg).startswith("https://patents.google.com/?q=")


def test_patent_normalisation():
    assert normalize_patent("WO2012010855A1") == "WO2012010855"
    assert normalize_patent("WO-2012010855-A1") == "WO2012010855"
    assert normalize_patent("US10787443B2") == "US10787443"


def test_score_and_merge():
    lig = resolve(["TRIM21"])[0]
    a = Record("Discovery of a TRIM21 ligand for PROTAC degraders", "https://x/1", "europepmc",
               ARTICLE, "TRIM21", doi="10.1/ABC")
    b = Record("Discovery of a TRIM21 ligand for PROTAC degraders", "https://y/1", "pubmed",
               ARTICLE, "TRIM21", doi="10.1/abc", pmid="123")
    c = Record("TRIM21 in lupus", "https://z", "pubmed", ARTICLE, "TRIM21", pmid="9")
    p1 = Record("TRIM21 binder", "https://p1", "google_patents", PATENT, "TRIM21",
                patent_number="WO2024123456A1")
    p2 = Record("TRIM21 binder", "https://p2", "europepmc", PATENT, "TRIM21",
                patent_number="WO2024123456")
    for r in (a, b, c, p1, p2):
        r.score = score(r, lig)
    assert a.score > c.score
    m = merge([a, b, c, p1, p2])
    assert len(m) == 3
    top = m[0]
    assert top.found_by == ["europepmc", "pubmed"] and top.pmid == "123"


def test_report_writes_all_formats():
    lig = resolve(["VHL"])[0]
    r = Record("VHL ligand <i>VH032</i>", "https://example.org", "europepmc", ARTICLE, "VHL")
    assert r.title == "VHL ligand VH032"
    r.score = score(r, lig)
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)
        write_all(out, [r], [{"source": "europepmc", "ligase": "VHL", "hits": 1, "error": "",
                              "seconds": 0}], {"VHL": {"PubMed": "https://pubmed"}},
                  meta_for([lig], ["europepmc"], Config(), 1))
        for f in ("report.html", "links.md", "results.csv", "results.json"):
            assert (out / f).stat().st_size > 0
        assert json.loads((out / "results.json").read_text())["results"][0]["url"] == "https://example.org"
        assert "https://example.org" in (out / "links.md").read_text()


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
