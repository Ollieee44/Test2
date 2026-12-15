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
    r.extra_links = ["https://www.surechembl.org/patent/US-10787443-B2"]
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)
        write_all(out, [r], [{"source": "europepmc", "ligase": "VHL", "hits": 1, "error": "",
                              "seconds": 0}], {"VHL": {"PubMed": "https://pubmed"}},
                  meta_for([lig], ["europepmc"], Config(), 1))
        for f in ("report.html", "links.md", "results.csv", "results.json"):
            assert (out / f).stat().st_size > 0
        assert json.loads((out / "results.json").read_text())["results"][0]["url"] == "https://example.org"
        md = (out / "links.md").read_text()
        assert "https://example.org" in md
        # extra_links (e.g. SureChEMBL enrichment) must also appear in the link list
        assert "surechembl.org/patent/US-10787443-B2" in md


def test_chem_properties_and_triage():
    from e3miner import chem
    # VH032-like VHL ligand: beyond rule of 5 by MW
    p = chem.from_smiles("Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)"
                         "C(NC(=O)c2ccccc2)C(C)(C)C)cc1")
    if chem.HAVE_RDKIT:
        assert 500 < p.mw < 560 and p.hbd == 3 and p.inchikey
        assert "bRo5" in p.flags
        frag = chem.from_smiles("Cc1cc(CC(=O)NC(C)C)on1")
        assert "fragment (Ro3)" in frag.flags and "Lipinski Ro5" in frag.flags
    # fallback path: source-supplied props, no RDKit needed
    fb = chem.from_smiles("", {"mw": 300, "logp": 2, "hbd": 1, "hba": 3, "rotb": 2})
    assert fb.mw == 300 and "fragment (Ro3)" in fb.flags


def test_compound_dedup_keeps_strongest():
    from e3miner.compounds import Compound, dedup
    a = Compound("VHL", "CCO", "chembl", "u1", "d1", affinity_nM=500, inchikey="K1")
    b = Compound("VHL", "CCO", "bindingdb", "u2", "", affinity_nM=50, inchikey="K1")
    m = dedup([a, b])
    assert len(m) == 1 and m[0].affinity_nM == 50
    assert "chembl" in m[0].source and "bindingdb" in m[0].source
    assert m[0].doc_url == "d1"   # merged from the weaker record


def test_report_with_compounds():
    from e3miner.compounds import Compound
    lig = resolve(["VHL"])[0]
    r = Record("VHL ligand", "https://example.org", "europepmc", ARTICLE, "VHL")
    r.score = score(r, lig)
    c = Compound("VHL", "CCO", "chembl", "https://chembl/1", "https://doi/1",
                 affinity_type="IC50", affinity_nM=12.0,
                 props={"mw": 450, "logp": 3.1, "qed": 0.6}, flags=["Lipinski Ro5"])
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)
        write_all(out, [r], [], {}, meta_for([lig], ["chembl"], Config(), 1), compounds=[c])
        assert (out / "compounds.csv").stat().st_size > 0
        cj = json.loads((out / "compounds.json").read_text())
        assert cj[0]["mw"] == 450 and cj[0]["affinity_nM"] == 12.0
        assert "Compounds &amp; properties" in (out / "report.html").read_text()
    # round-trip: to_dict() flattens props, from_dict() must re-nest them
    c2 = Compound.from_dict(c.to_dict())
    assert c2.props.get("mw") == 450 and c2.props.get("qed") == 0.6
    assert "mw" not in c2.__dict__ or "mw" not in Compound.__dataclass_fields__
    assert c2.to_dict()["logp"] == 3.1 and c2.affinity_nM == 12.0




def test_role_classification():
    from e3miner.role import classify, TARGET, HANDLE, LIST, UNCLEAR
    from e3miner.models import ARTICLE, PATENT, STRUCTURE
    vhl = resolve(["VHL"])[0]
    trim = resolve(["TRIM21"])[0]
    # target: a new VHL ligand
    r = Record("Discovery of novel VHL ligands by fragment screening", "u", "europepmc", ARTICLE, "VHL")
    assert classify(r, vhl)[0] == TARGET
    # handle: VHL used to degrade BRD4
    r = Record("Bifunctional PROTAC degraders of BRD4 using a VHL ligand", "u", "google_patents", PATENT, "VHL",
               snippet="comprising a BRD4-binding moiety and an E3 ligase binding moiety (VHL ligand VH032)")
    assert classify(r, vhl)[0] == HANDLE
    # boilerplate list: TRIM21 only named in a generic enumeration
    r = Record("Compounds for targeted protein degradation", "u", "google_patents", PATENT, "TRIM21",
               snippet="The E3 ligase binding moiety may be selected from cereblon, VHL, MDM2, "
                       "cIAP1, KEAP1, TRIM21, NEDD4 and DCAF15.")
    assert classify(r, trim)[0] == LIST
    # structured source is always target
    r = Record("9GTE: TRIM21 PRY-SPRY bound to suramin", "u", "pdb", STRUCTURE, "TRIM21")
    assert classify(r, trim)[0] == TARGET
    # established handle used to degrade another named protein -> handle
    for t in ["Novel VHL ligand-based PROTACs targeting JNK1: design and synthesis",
              "Developing MYC Degraders Bearing the Von Hippel-Lindau Ligand",
              "Selective Degradation of MLK3 by a Novel CEP1347-VHL-02 PROTAC"]:
        assert classify(Record(t, "u", "google_patents", PATENT, "VHL"), vhl)[0] == HANDLE, t
    # a genuine VHL ligand paper survives as target even amid PROTAC language
    r = Record("Discovery of a Series of Covalent Ligands That Bind to Cys77 of VHL",
               "u", "europepmc", ARTICLE, "VHL", snippet="covalent hit targeting VHL for protein degradation")
    assert classify(r, vhl)[0] == TARGET
    # emerging-E3 glue/ligand discovery stays target (title wins over body)
    for t in ["Selective degradation of multimeric proteins by TRIM21-based molecular glue and PROTAC degrader",
              "Elaboration of molecular glues that target TRIM21 into TRIMTACs",
              "Crystallographic fragment screening reveals ligand hotspots in TRIM21"]:
        assert classify(Record(t, "u", "europepmc", ARTICLE, "TRIM21"), trim)[0] == TARGET, t




def test_compound_classification_and_assay():
    from e3miner import chem
    # a VHL-based PROTAC (big, flexible) vs a small VHL ligand
    protac = "Cc1ncsc1-c1ccc(CNC(=O)C2CC(O)CN2C(=O)C(NC(=O)COCCOCCOCCOc2ccc(-c3csc(n3)N3CCNCC3)cc2)C(C)(C)C)cc1"
    p = chem.from_smiles(protac)
    if chem.HAVE_RDKIT:
        cls, notes = chem.classify_compound(p, protac)
        assert cls == "PROTAC / bifunctional"
    small = chem.from_smiles("Cc1ncsc1-c1ccc(CNC(=O)C2CC(O)CN2C(=O)C(N)C(C)(C)C)cc1")
    cls2, _ = chem.classify_compound(small, "Cc1ncsc1-c1ccc(CNC(=O)C2CC(O)CN2C(=O)C(N)C(C)(C)C)cc1")
    if chem.HAVE_RDKIT:
        assert cls2 in ("ligand / binder", "fragment")
    # functional assay on a small molecule -> possible glue
    gsmi = "O=C1CCC(N2Cc3ccc(Oc4ccccc4)cc3C2=O)C(=O)N1"  # IMiD-sized (MW ~336)
    glue = chem.from_smiles(gsmi)
    cls3, notes3 = chem.classify_compound(glue, gsmi, assay_type="F")
    if chem.HAVE_RDKIT:
        assert cls3 == "molecular glue?"


def test_recruiter_warhead_detection():
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    vh032 = "CC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C"
    pom = "Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O"
    assert chem.recruiter_e3(vh032) == "VHL"
    assert chem.recruiter_e3(pom) == "CRBN"
    assert chem.recruiter_e3("CC(=O)Oc1ccccc1C(=O)O") == ""   # aspirin: none


def test_reference_warheads():
    from e3miner import warheads
    from e3miner.compounds import Compound
    refs = warheads.reference_compounds(["VHL", "CRBN"])
    names = {c.name for c in refs}
    assert "VH032" in names and "pomalidomide" in names
    vh = next(c for c in refs if c.name == "VH032")
    assert vh.recruiter == "VHL" and vh.source == "reference"
    assert vh.cls == warheads.REF_CLASS
    assert vh.props.get("hbd") is not None   # properties computed
    # case-insensitive ligase match, and no spurious recruiters for an unqueried E3
    assert warheads.reference_compounds(["vhl"]) and not warheads.reference_compounds(["BRCA1"])
    # recruiter survives the JSON round-trip
    c2 = Compound.from_dict(vh.to_dict())
    assert c2.recruiter == "VHL" and c2.props.get("mw") == vh.props.get("mw")


def test_report_has_recruiter_column():
    from e3miner.compounds import Compound
    lig = resolve(["VHL"])[0]
    r = Record("VHL ligand", "https://example.org", "europepmc", ARTICLE, "VHL")
    r.score = score(r, lig)
    c = Compound("VHL", "CCO", "reference", "https://chembl/x", name="VH032",
                 cls="recruiter warhead", recruiter="VHL",
                 props={"mw": 472.6, "hbd": 3}, flags=[])
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)
        write_all(out, [r], [], {}, meta_for([lig], ["chembl"], Config(), 1), compounds=[c])
        h = (out / "report.html").read_text()
        assert "Recruiter" in h and "cl-warhead" in h and "Measured vs" in h
        cj = json.loads((out / "compounds.json").read_text())
        assert cj[0]["recruiter"] == "VHL"


def test_warhead_crosstarget_plumbing():
    # the "measured vs" target field round-trips and the warhead substructure
    # queries are defined for the established handles
    from e3miner.compounds import Compound
    from e3miner import warheads
    assert "VHL" in warheads.WARHEAD_SUBSTRUCTURE and "CRBN" in warheads.WARHEAD_SUBSTRUCTURE
    c = Compound("VHL", "CCO", "chembl-warhead", "u", recruiter="VHL",
                 target="Estrogen receptor", cls="PROTAC / bifunctional",
                 affinity_type="IC50", affinity_nM=0.5, props={"mw": 1000})
    c2 = Compound.from_dict(c.to_dict())
    assert c2.target == "Estrogen receptor" and c2.recruiter == "VHL"
    assert c2.to_dict()["target"] == "Estrogen receptor"


def test_surechembl_ucid():
    from e3miner.surechembl import ucid, patent_url
    assert ucid("US10787443B2") == "US-10787443-B2"
    assert ucid("WO2019107993A1") == "WO-2019107993-A1"
    assert ucid("CN113292658B") == "CN-113292658-B"
    assert ucid("not-a-patent") == ""
    assert patent_url("US10787443B2") == "https://www.surechembl.org/patent/US-10787443-B2"


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
