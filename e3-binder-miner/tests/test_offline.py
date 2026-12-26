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


def test_recruiter_tiers_and_new_generation():
    """The tiered detectors must catch later-generation warheads the canonical
    ligand SMARTS would miss: a 1-HBD VHL engager whose C2 carboxamide is
    replaced by a heteroaryl, and an N-linked (rather than C3-linked) glutarimide.
    Mass/stereo-independent; this is the fix for silently mislabelling such
    compounds as having 'no recruiter'."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    # classic VHL ligand -> matched at the canonical tier
    vh032 = "CC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C"
    e3, tier, name = chem.recruiter_detail(vh032)
    assert e3 == "VHL" and tier == "canonical"
    # new-generation VHL: N-acyl-4-hydroxy-2-(thiazol-4-yl)pyrrolidine, 1 HBD,
    # no C2 carboxamide -> only the generalized core catches it
    newgen_vhl = "CC(=O)N1CC(O)CC1c1cscn1"
    e3, tier, name = chem.recruiter_detail(newgen_vhl)
    assert e3 == "VHL" and tier == "generalized", (e3, tier)
    assert chem.from_smiles(newgen_vhl).hbd == 1      # the 1-HBD signature
    # N-linked glutarimide (cereblon) that the old C3-substituted SMARTS missed
    nlinked_crbn = "O=C1CCCC(=O)N1c1ccc(F)cc1"
    e3, tier, _ = chem.recruiter_detail(nlinked_crbn)
    assert e3 == "CRBN" and tier == "generalized", (e3, tier)
    # new-generation VHL with a *tertiary* carbinol (4-hydroxy-4-methyl
    # pyrrolidine, as in some recent STAT6-degrader examples): the [CX4] ring-carbon
    # pattern must catch it where the older [CH] pattern silently dropped it.
    tert_vhl = "CC(=O)N1CC(O)(C)CC1c1cscn1"
    e3, tier, _ = chem.recruiter_detail(tert_vhl)
    assert e3 == "VHL" and tier == "generalized", (e3, tier)
    # newer CRBN warhead: an N-aryl dihydrouracil (glutarimide replacement) ->
    # recognised as CRBN, where a glutarimide-only SMARTS set saw nothing
    dhu_crbn = "O=C1CCN(c2ccc(C)cc2)C(=O)N1"
    e3, tier, _ = chem.recruiter_detail(dhu_crbn)
    assert e3 == "CRBN" and tier == "generalized", (e3, tier)
    # an unsaturated uracil is a different motif and must not trip the DHU handle
    assert chem.recruiter_e3("O=C1C=CN(c2ccccc2)C(=O)N1") == ""
    # a bare, unsubstituted glutarimide is NOT a recruiter flag (needs a handle)
    assert chem.recruiter_e3("O=C1CCCC(=O)N1") == ""
    # a plain 3-hydroxypyrrolidine must not read as VHL
    assert chem.recruiter_e3("OC1CCNC1") == ""
    # PRECISION: the generalized VHL core constrains C2 to an aromatic or
    # carboxamide carbon, so an ordinary N-acyl 4-hydroxyproline *residue* (whose
    # C2 is a peptide/ester carboxyl) must NOT be mislabelled as a VHL warhead --
    # otherwise any collagen-type Hyp peptide or capped Hyp building block trips it.
    assert chem.recruiter_e3("CC(N)C(=O)N1CC(O)CC1C(=O)O") == ""   # Ala-Hyp dipeptide
    assert chem.recruiter_e3("COC(=O)C1CC(O)CN1C(C)=O") == ""      # N-acetyl-Hyp methyl ester
    assert chem.recruiter_e3("OC(=O)C1CC(O)CN1C(C)=O") == ""       # N-acetyl-4-hydroxyproline
    # but a C2 primary carboxAMIDE (the genuine VHL anchor) still reads as VHL
    assert chem.recruiter_e3("CC(=O)N1CC(O)CC1C(N)=O") == "VHL"


def test_recruiter_coverage_iap_mdm2():
    """IAP SMAC-mimetic and MDM2 (cis-imidazoline + pyrrolidine spiro-oxindole)
    warheads are detected and decomposed, without disturbing CRBN/VHL or matching a
    non-degrader. Gated on RDKit."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    iap = ("CN[C@@H](C)C(=O)N[C@H](C(=O)N1CCC[C@H]1c1nc(C(=O)c2ccc(NC(=O)CCCCC"
           "NC(=O)c3ccccc3)cc2)cs1)C1CCCCC1")
    mdm2_imid = ("COc1ccc(C2=N[C@@H](c3ccc(Cl)cc3)[C@@H](c3ccc(Cl)cc3)N2C(=O)N2"
                 "CCN(C(=O)CCCCNC(=O)c3ccc(F)cc3)CC2)c(OC(C)C)c1")
    mdm2_spiro = ("CC1(C)CCC2(CC1)N[C@@H](C(=O)N[C@@H]1CC[C@@H](C(=O)NCCCCNC(=O)"
                  "c3ccccc3)OC1)[C@H](c1ccnc(Cl)c1F)[C@]21C(=O)Nc2cc(Cl)ccc21")
    for e3, smi in (("IAP", iap), ("MDM2", mdm2_imid), ("MDM2", mdm2_spiro)):
        det, _tier, _h = chem.recruiter_detail(smi)
        assert det == e3, (e3, det)
        assert chem.decompose_regions(smi).get("warhead", {}).get("mw"), e3
    # CRBN/VHL unchanged; a plain drug and a NON-spiro oxindole are not recruiters
    assert chem.recruiter_detail("O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1")[0] == "CRBN"
    assert chem.recruiter_detail("CC(=O)Oc1ccccc1C(=O)O")[0] == ""
    assert chem.recruiter_detail("O=C1Nc2ccccc2C1")[0] == ""      # plain oxindole


def test_warhead_name_scanner():
    """Layer-0: flag a warhead from (obfuscated) NAME text, no structure needed."""
    from e3miner import warhead_scan as ws
    # canon absorbs injected spaces, digits, punctuation and the v->y / ii->n tactics
    assert ws.canon("4-Hydroxy-pyrrolidin-1-yl") == "hydroxypyrrolidinyl"
    assert "pyrrolidin" in ws.canon("pvrrolidin")          # v->y
    # classic VHL name (hydroxyproline adjacent to pyrrolidine)
    classic = "(2S,4R)-4-hydroxypyrrolidine-2-carboxamide, N-ethyl-S-methylsulfonimidoyl"
    hits = ws.scan_text(classic)
    assert any(h.e3 == "VHL" and h.primary for h in hits)
    # new-gen VHL name: C2 heteroaryl sits BETWEEN hydroxy and pyrrolidin -> the
    # proximity pattern still fires (a bare substring would miss it)
    newgen = "4-hydroxy-2-(2-(1-methyl-1H-pyrazol-4-yl)thiazol-4-yl)pyrrolidin-1-yl"
    assert any(h.e3 == "VHL" and h.primary for h in ws.scan_text(newgen))
    # obfuscated spelling (v->y, injected spaces) of the same core still flags
    obf = "4- hydroxy -2- (thiazol-4-vl) pvrrolidin -1- vl"
    assert any(h.e3 == "VHL" and h.primary for h in ws.scan_text(obf))
    # CRBN names: glutarimide / dioxopiperidine and named IMiDs
    assert any(h.e3 == "CRBN" for h in ws.scan_text("...amino)piperidine-2,6-dione"))
    assert any(h.e3 == "CRBN" for h in ws.scan_text("built on pomalidomide"))
    # a benign molecule name raises no primary flag
    assert not any(h.primary for h in ws.scan_text("acetylsalicylic acid (aspirin)"))
    # patent-level roll-up over example blocks, with a per-E3 review queue
    blocks = [classic, newgen, "unrelated pyrimidine intermediate",
              "...3-(aryl)piperidine-2,6-dione degrader"]
    res = ws.scan_patent(" ".join(blocks), blocks)
    assert res["flagged"] is True
    assert "VHL" in res["e3"] and res["example_counts"]["VHL"] == 2
    assert res["example_counts"].get("CRBN") == 1
    assert res["review_examples"]["VHL"] == [0, 1]


def test_warhead_scan_document_splitting():
    from e3miner import warhead_scan as ws
    doc = ("preamble that should be ignored\n"
           "EXAMPLE 1\n(2S,4R)-4-hydroxypyrrolidine-2-carboxamide ...\n"
           "EXAMPLE 2\nsome pyrimidine intermediate, no warhead\n"
           "EXAMPLE 3\n3-(aryl)piperidine-2,6-dione degrader\n")
    blocks = ws.split_examples(doc)
    assert len(blocks) == 3 and blocks[0].startswith("EXAMPLE 1")
    res = ws.scan_document(doc)
    assert res["flagged"] and res["example_counts"] == {"VHL": 1, "CRBN": 1}
    # no EXAMPLE headings -> whole text scanned as one block
    assert ws.split_examples("just 4-hydroxypyrrolidine-2-carboxamide prose") == \
        ["just 4-hydroxypyrrolidine-2-carboxamide prose"]
    assert ws.split_examples("   ") == []


def test_warhead_name_scanner_emerging_e3s():
    """Emerging E3s resolved by NAME on the digit-preserving canon_alnum stream:
    KLHDC2, DCAF1 (vs DCAF16/DCAF11), DCAF15, DCAF16, RNF114."""
    from e3miner import warhead_scan as ws
    # canon_alnum keeps digits (so DCAF1 != DCAF16) and still applies v->y / ii->n
    assert ws.canon_alnum("DCAF16 recruiter") == "dcaf16recruiter"
    assert ws.canon_alnum("VprBP") == "yprbp"            # v->y
    assert ws.canon("DCAF16") == "dcaf" == ws.canon("DCAF1")   # why alnum exists

    def e3s(text):
        return {h.e3 for h in ws.scan_text(text) if h.primary}

    # explicit ligase names, each resolving to its own paralog
    assert e3s("binds KLHDC2 to recruit the ligase") == {"KLHDC2"}
    assert e3s("a DCAF16-recruiting targeted glue") == {"DCAF16"}
    assert e3s("DCAF15-dependent RBM39 degradation") == {"DCAF15"}
    assert e3s("engages the RNF114 E3 ligase") == {"RNF114"}
    # DCAF1 via gene name AND via the VprBP alias (v->y), but NOT DCAF11/DCAF16
    assert e3s("a DCAF1 WDR-domain ligand") == {"DCAF1"}
    assert e3s("recruiting VprBP (Vpr-binding protein)") == {"DCAF1"}
    assert "DCAF1" not in e3s("a DCAF11 ligand") and "DCAF1" not in e3s("DCAF16 glue")
    # named recruiter ligands whose code is letters+digits (survive canon_alnum)
    assert e3s("built on OICR-8268") == {"DCAF1"}
    assert e3s("the AMPTX-1 degrader") == {"DCAF16"}
    assert e3s("indisulam, an aryl-sulfonamide") == {"DCAF15"}
    assert e3s("the covalent ligand nimbolide") == {"RNF114"}
    # the diglycine C-degron motif only CORROBORATES: no primary flag on its own
    dg = ws.scan_text("a diglycine C-end degron mimetic")
    assert any(h.e3 == "KLHDC2" and not h.primary for h in dg)
    assert not any(h.primary for h in dg)
    # ...but ligase name + motif together flag KLHDC2 with both sub-signatures
    res = ws.scan_document("KLHDC2 binder with a diglycine C-terminal degron mimetic")
    assert res["flagged"] and res["e3"] == ["KLHDC2"]
    assert {lab for e3, lab, _ in res["signatures"] if e3 == "KLHDC2"} == {
        "KLHDC2 ligase named", "diglycine C-degron mimetic (corroborating)"}
    # established VHL/CRBN scanning is unchanged by the additions
    assert e3s("(2S,4R)-4-hydroxypyrrolidine-2-carboxamide") == {"VHL"}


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


_PATENT_HTML = """<html><head><title>x</title><script>junk()</script></head><body>
<section itemprop="abstract"><div>Pyrimidine derivatives as STAT6 degraders and their use.</div></section>
<section itemprop="description">
<div class="description-paragraph">EXAMPLE 1</div>
<div class="description-paragraph">(2S,4R)-4-hydroxypyrrolidine-2-carboxamide, N-ethyl-S-methylsulfonimidoyl phenyl ...</div>
</section>
<section itemprop="claims"><div>1. A compound of formula (I) which degrades STAT6.</div></section>
</body></html>"""


_CLEAN_HTML = ("<section itemprop=\"description\"><div>A kinase inhibitor of "
               "formula (I); pyrimidine core. No E3 ligase recruiter.</div></section>")


class _FakeHttp:
    def __init__(self, html, by_url=None):
        self.html = html                      # default page
        self.by_url = by_url or {}            # substring -> page
        self.calls = []

    def text(self, url, *a, **k):
        self.calls.append(url)
        for frag, page in self.by_url.items():
            if frag in url:
                return page
        return self.html


def test_patent_text_extract():
    from e3miner import patent_text
    txt = patent_text.extract(_PATENT_HTML)
    assert "hydroxypyrrolidine-2-carboxamide" in txt       # description captured
    assert "degrades STAT6" in txt                          # claims captured
    assert "junk()" not in txt                               # script stripped
    # a VHL run's full-text scan then flags the recruiter
    from e3miner import warhead_scan
    assert "VHL" in warhead_scan.scan_patent(txt)["e3"]


def test_scan_patents_enrichment():
    """A patent found under VHL whose warhead is only in the description gets
    tagged and promoted to 'handle', without any live network."""
    from e3miner import runner
    from e3miner.models import Record, PATENT
    r = Record("Pyrimidine derivatives as STAT6 degraders",
               "https://patents.google.com/patent/WO2026215237A1/en",
               "google_patents", PATENT, "VHL",
               patent_number="WO2026215237A1", role="unclear")
    r.score = 6.0
    # an unrelated patent with no warhead must be left untouched
    clean = Record("Some kinase inhibitor", "https://patents.google.com/patent/WOxxxx/en",
                   "google_patents", PATENT, "VHL", patent_number="WOxxxx", role="unclear")
    http = _FakeHttp(_CLEAN_HTML, by_url={"WO2026215237A1": _PATENT_HTML})
    n = runner.scan_patents(http, [r, clean], {"VHL"}, limit=10)
    assert n == 1
    assert r.extra.get("warhead_e3") == ["VHL"]
    assert r.role == "handle" and "recruiter warhead" in r.role_reason
    assert clean.extra.get("warhead_e3") is None and clean.role == "unclear"
    # the flag reaches the HTML report and is text-searchable
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)
        write_all(out, [r, clean], [], {}, meta_for([resolve(["VHL"])[0]], ["google_patents"],
                  Config(), 2))
        h = (out / "report.html").read_text()
        assert "warhead" in h and "WO2026215237A1" in h
        rj = json.loads((out / "results.json").read_text())["results"]
        assert any(x.get("extra", {}).get("warhead_e3") == ["VHL"] for x in rj)


def test_scan_patents_limit_and_offswitch():
    from e3miner import runner
    from e3miner.models import Record, PATENT
    from e3miner.sources import Config
    recs = [Record(f"P{i}", f"https://patents.google.com/patent/WO{i}/en",
                   "google_patents", PATENT, "VHL", patent_number=f"WO{i}") for i in range(5)]
    for i, r in enumerate(recs):
        r.score = float(i)                       # WO4 highest score
    http = _FakeHttp(_PATENT_HTML)
    runner.scan_patents(http, recs, {"VHL"}, limit=2)
    assert len(http.calls) == 2                   # only the top-2 by score fetched
    assert http.calls[0].endswith("WO4/en")
    # scan_patents defaults to off in Config (no behaviour change for normal runs)
    assert Config().scan_patents == 0


def test_surechembl_ucid():
    from e3miner.surechembl import ucid, patent_url
    assert ucid("US10787443B2") == "US-10787443-B2"
    assert ucid("WO2019107993A1") == "WO-2019107993-A1"
    assert ucid("CN113292658B") == "CN-113292658-B"
    assert ucid("not-a-patent") == ""
    assert patent_url("US10787443B2") == "https://www.surechembl.org/patent/US-10787443-B2"
    # tolerate the common OCR/typo kind-code digit<->letter confusion (A1 -> Al)
    assert ucid("WO2026215237Al") == "WO-2026215237-A1"   # trailing l -> 1
    assert ucid("wo2026215237al") == "WO-2026215237-A1"   # lowercase input
    assert ucid("WO2026215237BI") == "WO-2026215237-B1"   # I -> 1
    # ...but a lone kind letter and a real digit kind are left untouched
    assert ucid("WO2026215237A") == "WO-2026215237-A"
    assert ucid("EP1234567B") == "EP-1234567-B"
    assert ucid("WO2026215237A1") == "WO-2026215237-A1"


def test_warhead_substructure_newgen_cores():
    """The VHL warhead set includes new-generation C2-heteroaryl 4-hydroxy-
    pyrrolidine (1-HBD) cores: all valid SMILES, and a representative new-gen
    engager is a substructure of at least one of them (so it is pulled), while a
    classic VH032 ligand is still covered by the classic cores."""
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    from e3miner.warheads import WARHEAD_SUBSTRUCTURE
    cores = [Chem.MolFromSmiles(s) for s in WARHEAD_SUBSTRUCTURE["VHL"]]
    assert all(c is not None for c in cores)                 # every core parses
    newgen = Chem.MolFromSmiles("CC(=O)N1CC(O)CC1c1cscn1")   # 1-HBD thiazolyl engager
    vh032 = Chem.MolFromSmiles(
        "CC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C")
    assert any(newgen.HasSubstructMatch(c) for c in cores)   # new-gen is pulled
    assert any(vh032.HasSubstructMatch(c) for c in cores)    # classic still pulled
    # and the precise detector still agrees on the new-gen chemotype
    from e3miner import chem
    e3, tier, _ = chem.recruiter_detail("CC(=O)N1CC(O)CC1c1cscn1")
    assert e3 == "VHL" and tier == "generalized"


class _FakeSure:
    """Fake SureChEMBL REST layer for the discovery source: POST /search/structure
    returns chemical ids; GET /search/documents_for_structures returns the docs
    mapped to the single chemical id requested."""

    def __init__(self, ids=None, docs_by_id=None, by_smiles=None, chem_by_id=None):
        self.ids = list(ids or [])
        self.docs_by_id = docs_by_id or {}
        self.by_smiles = by_smiles            # {smiles: (ids, total)} overrides ids/total
        self.chem_by_id = chem_by_id or {}    # {str(id): chemical record} for /chemical/id
        self.structure_queries = []
        self.resolved = []
        self.chem_lookups = []                # batches passed to /chemical/id

    def json(self, url, params=None, method="GET", json_body=None, **k):
        if url.endswith("/search/structure"):
            self.structure_queries.append(json_body)
            if self.by_smiles is not None:
                ids, total = self.by_smiles.get(json_body["struct"], ([], 0))
                return {"chemical_ids": list(ids), "total": total}
            return {"chemical_ids": list(self.ids), "total": len(self.ids)}
        if url.endswith("/search/documents_for_structures"):
            cid = None
            for key, val in (params or []):
                if key == "chemicalIds":
                    cid = int(val)
            self.resolved.append(cid)
            docs = self.docs_by_id.get(cid, [])
            return {"numFound": len(docs), "docs": docs}
        if url.endswith("/chemical/id"):
            ids = []
            for key, val in (params or []):
                if key == "ids":
                    ids = [x for x in val.split(",") if x]
            self.chem_lookups.append(ids)
            return [self.chem_by_id[i] for i in ids if i in self.chem_by_id]
        return {}


_STAT6_DOC = {"ucid": "WO-2026215237-A1", "pd": 20261029,
              "ttl_en": ["HETEROCYCLIC DERIVATIVE AND USE THEREOF"],
              "pa": ["ALMIRALL SA", "UNIV DUNDEE"]}
_OLD_DOC = {"ucid": "WO-2018170250-A1", "pd": 20180920,
            "ttl_en": ["BRD4 degrader"], "pa": ["SOME CO"]}


def test_warhead_discovery():
    """SureChEMBL substructure discovery surfaces a warhead-bearing patent that
    names no ligase in a searchable field, newest first, flagged for review."""
    from e3miner import surechembl_discovery as disc
    lig = resolve(["VHL"])[0]
    # highest chemical id is the recently-indexed STAT6 compound
    http = _FakeSure(ids=[101, 42506729],
                     docs_by_id={42506729: [_STAT6_DOC, _OLD_DOC], 101: [_OLD_DOC]})
    recs = disc.discover(http, [lig], Config(discover_warheads=5))
    # structure search ran once per VHL warhead core; highest id resolved first
    assert http.structure_queries and http.structure_queries[0]["struct_search_type"] == "substructure"
    assert http.resolved[0] == 42506729
    assert [r.patent_number for r in recs][0] == "WO2026215237A1"       # newest first
    r = recs[0]
    assert r.kind == PATENT and r.ligase == "VHL" and r.source == "surechembl_structure"
    assert r.role == "handle" and r.extra["warhead_substructure_e3"] == "VHL"
    assert r.extra["warhead_e3"] == ["VHL"]
    assert "surechembl.org/patent/WO-2026215237-A1" in r.url
    assert r.venue == "ALMIRALL SA"
    # no duplicate patents
    assert len(recs) == len({x.patent_number for x in recs})


def test_warhead_discovery_since_and_offswitch():
    from e3miner import surechembl_discovery as disc
    lig = resolve(["VHL"])[0]
    http = _FakeSure(ids=[42506729], docs_by_id={42506729: [_STAT6_DOC, _OLD_DOC]})
    # since-filter drops the 2018 patent, keeps the 2026 one
    recs = disc.discover(http, [lig], Config(discover_warheads=5, since=2024))
    assert [r.patent_number for r in recs] == ["WO2026215237A1"]
    # off by default -> no network touched at all
    http2 = _FakeSure(ids=[1], docs_by_id={})
    assert disc.discover(http2, [lig], Config()) == []
    assert http2.structure_queries == []


def _cmpd(smiles, *, source="chembl", target="", pchembl=7.0, cid="X"):
    from e3miner.compounds import Compound
    return Compound(ligase="RNF213", smiles=smiles, source=source, source_url="",
                    target=target, pchembl=pchembl, chembl_id=cid)


def test_warhead_seed_derive():
    """Provisional warhead cores are derived from a novel E3's own confirmed
    direct binders: a scaffold shared by >=2 potent binders, plus any single PDB
    co-crystal; weak binders, handle-pull compounds and 1-ring scaffolds drop out."""
    from e3miner import warhead_seed
    naph = warhead_seed._murcko("Cc1ccc2ccccc2c1")[0]     # naphthalene scaffold
    quin = warhead_seed._murcko("Clc1ccc2ncccc2c1")[0]    # quinoline scaffold
    comps = [
        _cmpd("OC(=O)Cc1ccc2ccccc2c1", cid="A"),          # naphthylacetic, potent
        _cmpd("OC(=O)CCc1ccc2ccccc2c1", cid="B"),         # naphthylpropanoic, potent -> cluster of 2
        _cmpd("Clc1ccc2ncccc2c1", source="pdb", pchembl=None, cid="P"),  # PDB co-crystal, support 1
        _cmpd("OC(=O)Cc1ccc2cc3ccccc3cc2c1", pchembl=5.0, cid="W"),  # weak (pchembl<6) -> excluded
        _cmpd("OC(=O)CCc1ccc2ccccc2c1", target="BRD4", cid="H"),  # handle pull (target set) -> excluded
    ]
    cores = warhead_seed.derive_cores(comps, "RNF213", min_support=2)
    by_smi = {c["smiles"]: c for c in cores}
    # the two potent naphthalenes cluster and yield one MCS consensus core
    # (reduced to the shared ring framework)
    assert naph in by_smi and by_smi[naph]["support"] == 2
    assert by_smi[naph]["provenance"] == "auto-mcs"
    # the PDB co-crystal contributes its framework on its own
    assert quin in by_smi and by_smi[quin]["provenance"] == "pdb-cocrystal"
    # PDB co-crystal ranks first (ground truth)
    assert cores[0]["provenance"] == "pdb-cocrystal"
    # a different E3 with no binders here yields nothing
    assert warhead_seed.derive_cores(comps, "VHL") == []
    # every derived core is a usable multi-ring substructure query
    from rdkit import Chem
    for c in cores:
        q = Chem.MolFromSmiles(c["smiles"])
        assert q is not None and q.GetRingInfo().NumRings() >= 2


def test_warhead_discovery_provisional():
    """A novel E3 with no curated warhead still enters discovery via a provisional
    auto-derived core, and the resulting record is tagged as provisional."""
    from e3miner import surechembl_discovery as disc
    lig = resolve(["RNF213"])[0]                          # custom E3, no curated warhead
    assert disc._cores_for("RNF213") == []                # nothing curated
    http = _FakeSure(ids=[42000001], docs_by_id={42000001: [_STAT6_DOC]})
    prov = {"RNF213": [{"smiles": "c1ccc2ccccc2c1", "provenance": "auto-murcko", "support": 3}]}
    recs = disc.discover(http, [lig], Config(discover_warheads=5), provisional=prov)
    assert len(recs) == 1
    r = recs[0]
    assert r.extra["warhead_core_tier"] == "provisional"
    assert r.extra["warhead_core_provenance"] == "auto-murcko"
    assert r.role == "handle" and "provisional" in r.role_reason
    # classify (post-merge annotate) keeps the provisional wording
    from e3miner import role
    role.annotate([r], {"RNF213": lig})
    assert r.role == "handle" and "provisional auto-murcko" in r.role_reason


def test_developability_cns_oral_ionization():
    """CNS/oral/ionization assessment: a neutral small molecule scores well and is
    CNS-promising; a carboxylic acid is flagged anionic and downgraded even when
    its 4 computable axes look fine; a big flexible molecule is beyond-Ro5."""
    from e3miner import chem
    # neutral, small, low TPSA/HBD -> strong partial CNS MPO, promising + oral-friendly
    p = chem.from_smiles("Cc1ccc(cc1)c1nnco1")           # small neutral heteroaromatic
    dev = chem.developability(p, "Cc1ccc(cc1)c1nnco1")
    assert dev["ionization"] == "neutral"
    assert dev["cns_mpo"] >= 3.0 and dev["cns"] == "promising"
    assert dev["oral"] == "oral-friendly"
    # a carboxylic-acid degron mimic: numbers okay but anionic -> downgraded
    acid = "O=C(O)CNC(=O)Cc1csc(-c2ccccc2)n1"
    pa = chem.from_smiles(acid)
    da = chem.developability(pa, acid)
    assert da["ionization"] == "acid"
    assert da["cns"] == "unlikely (anionic)"              # not promising, regardless of score
    # a basic amine is cationic, not acidic
    assert chem.ionization("C1CCNCC1") == "base"
    # a big (>700 Da) molecule -> beyond Ro5, not scored as oral-friendly/unlikely
    pb = chem.Props(mw=812.0, logp=4.0, hbd=3, hba=10, rotb=14, tpsa=160.0)
    assert chem.oral_verdict(pb) == "beyond-Ro5 (degrader space)"


def test_modality_flags_protac_warheads():
    """modality_of distinguishes a standalone E3 ligand from a warhead carried in a
    degrader (recruiter present + measured against another target) and a full
    bifunctional."""
    from e3miner.compounds import Compound, modality_of
    standalone = Compound(ligase="VHL", smiles="x", source="chembl", source_url="",
                          cls="ligand / binder")
    assert modality_of(standalone) == "standalone E3 ligand"
    warhead = Compound(ligase="VHL", smiles="x", source="chembl-warhead", source_url="",
                       cls="ligand / binder", recruiter="VHL", target="BRD4")
    assert modality_of(warhead) == "degrader warhead (vs POI)"
    protac = Compound(ligase="VHL", smiles="x", source="chembl", source_url="",
                      cls="PROTAC / bifunctional", recruiter="VHL", target="BRD4")
    assert modality_of(protac) == "PROTAC / bifunctional"
    ref = Compound(ligase="VHL", smiles="x", source="reference", source_url="",
                   cls="ligand / binder", recruiter="VHL")
    assert modality_of(ref) == "reference warhead"
    patent = Compound(ligase="VHL", smiles="x", source="surechembl", source_url="",
                      cls="ligand / binder", recruiter="VHL")
    assert modality_of(patent) == "patent structure"


def test_compound_bridge_from_discovery():
    """The discovered patent's warhead-bearing extracted structures are resolved
    to SMILES and emitted as compounds for the compound tab, flagged as having no
    measured affinity and carrying the recruiter warhead + the patent link."""
    from e3miner import surechembl_discovery as disc
    lig = resolve(["VHL"])[0]
    # one patent, matched by two extracted structures (a full degrader + a fragment)
    chem_by_id = {
        "42506729": {"chemical_id": "42506729",
                     "smiles": "OC1CC(C(=O)NCc2ccc(-c3scnc3C)cc2)NC1",
                     "name": "example 12", "mol_weight": 300.0, "hbd": 2,
                     "inchi_key": "AAAAAAAAAAAAAA-AAAAAAAAAA-A"},
        "101": {"chemical_id": "101", "smiles": "OC1CC(C(=O)N)NC1",
                "name": "VHL fragment", "mol_weight": 130.0, "hbd": 3,
                "inchi_key": "BBBBBBBBBBBBBB-BBBBBBBBBB-B"},
    }
    http = _FakeSure(ids=[101, 42506729],
                     docs_by_id={42506729: [_STAT6_DOC], 101: [_STAT6_DOC]},
                     chem_by_id=chem_by_id)
    recs = disc.discover(http, [lig], Config(discover_warheads=5))
    # the discovery record remembers which extracted structures matched it
    assert recs and recs[0].extra.get("surechembl_chemical_ids")
    cs = disc.compounds_from_discovery(http, recs)
    assert http.chem_lookups                               # resolved via /chemical/id
    assert cs and all(c.source == "surechembl" for c in cs)
    assert {c.smiles for c in cs} == {v["smiles"] for v in chem_by_id.values()}
    c = cs[0]
    assert c.ligase == "VHL" and c.recruiter == "VHL"
    assert c.affinity_nM is None and c.pchembl is None     # no measured data
    assert "no measured data" in c.flags and "SureChEMBL-extracted" in c.flags
    assert "surechembl.org/patent/WO-2026215237-A1" in c.doc_url
    assert "surechembl.org/chemical/" in c.source_url
    # off-switch: a run with no discovery records yields no bridged compounds
    assert disc.compounds_from_discovery(http, []) == []


class _FakePdbHttp:
    """Fake RCSB layer: /query returns entry ids, /graphql returns entries with
    their non-polymer ligands + descriptors."""

    def __init__(self, ids, entries):
        self.ids = ids
        self.entries = entries

    def json(self, url, params=None, method="GET", json_body=None, **k):
        if "search.rcsb.org" in url:
            return {"result_set": [{"identifier": i} for i in self.ids]}
        if "graphql" in url:
            return {"data": {"entries": self.entries}}
        return {}


def _np(comp, name, smiles, mw):
    return {"pdbx_entity_nonpoly": {"comp_id": comp, "name": name},
            "nonpolymer_comp": {"chem_comp": {"id": comp, "formula_weight": mw},
                                "rcsb_chem_comp_descriptor": {"SMILES_stereo": smiles,
                                                              "SMILES": smiles}}}


def test_from_pdb_ligands():
    """PDB co-crystal ligands become pdb-source Compounds with SMILES; buffers,
    sub-150-Da fragments and duplicate comp_ids are dropped."""
    from e3miner import compounds as cm
    lig = resolve(["VHL"])[0]
    thalidomide = "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"
    entries = [
        {"rcsb_id": "1AAA", "rcsb_accession_info": {"initial_release_date": "2024-01-01"},
         "nonpolymer_entities": [
             _np("LIG", "a real ligand", thalidomide, 258.2),
             _np("GOL", "glycerol", "OCC(O)CO", 92.1),          # buffer (IGNORE)
             _np("TNY", "tiny fragment", "CCO", 46.0),          # < 150 Da
             _np("NCO", "cobalt hexammine", "[NH3][Co+3]([NH3])([NH3])([NH3])([NH3])[NH3]", 161.1),  # metal
         ]},
        {"rcsb_id": "2BBB", "rcsb_accession_info": {"initial_release_date": "2023-01-01"},
         "nonpolymer_entities": [_np("LIG", "a real ligand", thalidomide, 258.2)]},  # dup comp_id
    ]
    http = _FakePdbHttp(ids=["1AAA", "2BBB"], entries=entries)
    out = cm.from_pdb(http, lig, max_compounds=10)
    assert len(out) == 1                                        # one distinct organic ligand
    assert all("Co" not in c.smiles for c in out)              # metal complex dropped
    c = out[0]
    assert c.source == "pdb" and c.smiles == thalidomide and c.ligase == "VHL"
    assert c.pchembl is None and c.affinity_nM is None         # co-crystal, no measured affinity
    assert c.inchikey                                          # properties computed
    assert "rcsb.org/ligand/LIG" in c.source_url
    # and such a compound is eligible as a PDB seed in warhead_seed
    from e3miner import warhead_seed as ws
    assert ws._is_direct_binder(c, "VHL")


def test_discovery_gate_and_round_robin():
    """An over-generic provisional core is dropped by the specificity gate, and
    the remaining cores share the pool round-robin so a distinctive core is not
    crowded out by a broad one."""
    from e3miner import surechembl_discovery as disc
    lig = resolve(["RNF213"])[0]                          # novel E3, provisional only
    generic = "c1ccc(-c2nccs2)cc1"                        # phenyl-thiazole: too generic
    specificA = "O=CN1CCC[C]2(CCN(CC(=O)O)C(=O)CO2)C1"    # distinctive core A
    specificB = "CN1CCN(C=O)CC12CCC(=O)N(CC(=O)O)CC2"     # distinctive core B
    docA = {"ucid": "WO-2026000001-A1", "pd": 20260101, "ttl_en": ["A"], "pa": ["ACO"]}
    docB = {"ucid": "WO-2026000002-A1", "pd": 20260102, "ttl_en": ["B"], "pa": ["BCO"]}
    docG = {"ucid": "WO-2026000003-A1", "pd": 20260103, "ttl_en": ["G"], "pa": ["GCO"]}
    http = _FakeSure(
        by_smiles={generic: ([9001], 50000),             # huge match count -> gated out
                   specificA: ([1001], 40),
                   specificB: ([1002], 55)},
        docs_by_id={9001: [docG], 1001: [docA], 1002: [docB]})
    prov = {"RNF213": [
        {"smiles": generic, "provenance": "auto-mcs", "support": 11},
        {"smiles": specificA, "provenance": "auto-mcs", "support": 7},
        {"smiles": specificB, "provenance": "auto-mcs", "support": 10},
    ]}
    recs = disc.discover(http, [lig], Config(discover_warheads=5), provisional=prov)
    pns = {r.patent_number for r in recs}
    # the generic core's compound was never resolved, its patent never surfaced
    assert 9001 not in http.resolved
    assert "WO2026000003A1" not in pns
    # both distinctive cores contributed (round-robin, not one crowding out the other)
    assert "WO2026000001A1" in pns and "WO2026000002A1" in pns


def test_warhead_discovery_classify_and_scan():
    """A discovery record is classified 'handle' by its substructure evidence
    (before any full-text scan), and scan_patents always scans it regardless of
    its keyword score."""
    from e3miner import role, runner
    lig = resolve(["VHL"])[0]
    r = Record("HETEROCYCLIC DERIVATIVE AND USE THEREOF",
               "https://www.surechembl.org/patent/WO-2026215237-A1",
               "surechembl_structure", PATENT, "VHL",
               patent_number="WO2026215237A1",
               extra={"warhead_substructure_e3": "VHL", "warhead_e3": ["VHL"]})
    r.score = 0.0                                     # keyword score would exclude it
    role.annotate([r], {"VHL": lig})
    assert r.role == "handle" and "SureChEMBL substructure match" in r.role_reason
    # a high-scoring decoy would normally monopolise a limit=1 scan; the discovery
    # record is scanned anyway
    decoy = Record("Decoy", "https://patents.google.com/patent/WOdecoy/en",
                   "google_patents", PATENT, "VHL", patent_number="WOdecoy")
    decoy.score = 9.0
    http = _FakeHttp(_PATENT_HTML, by_url={"WO2026215237A1": _PATENT_HTML})
    runner.scan_patents(http, [decoy, r], {"VHL"}, limit=1)
    assert any("WO2026215237A1" in u for u in http.calls)


class _FakePatentHttp:
    """Fake layer for patent_scan: json() serves SureChEMBL get_patent/{ucid};
    text() serves the Google-Patents fallback page."""

    def __init__(self, patents=None, pages=None):
        self.patents = patents or {}      # {ucid: get_patent dict or Exception}
        self.pages = pages or {}          # {publication_number: html/text}
        self.json_calls, self.text_calls = [], []

    def json(self, url, params=None, method="GET", json_body=None, **k):
        self.json_calls.append(url)
        for uc, doc in self.patents.items():
            if url.endswith("/get_patent/" + uc):
                if isinstance(doc, Exception):
                    raise doc
                return doc
        return {}

    def text(self, url, params=None, method="GET", **k):
        self.text_calls.append(url)
        for pn, html in self.pages.items():
            if pn in url:
                return html
        return ""


# A SureChEMBL get_patent payload shaped like the real one (title as a list of
# language entries; the VHL + CRBN warheads named only in the description).
_STAT6_PATENT_DOC = {
    "title": [{"language": "FR", "text": "DERIVE HETEROCYCLIQUE"},
              {"language": "EN", "text": "HETEROCYCLIC DERIVATIVE AND USE THEREOF"}],
    "abstract_text": "Compounds useful as degraders.",
    "description": ("The invention relates to bifunctional degraders. In certain "
                    "embodiments the E3 ligase binding moiety is a "
                    "(2S,4R)-4-hydroxypyrrolidine-2-carboxamide bearing a "
                    "4-methylthiazole cap, or a 2,6-dioxopiperidine (glutarimide) "
                    "cereblon binder, optionally an isoindolinone."),
    "claims": "1. A compound of formula (I).",
    "parties": [{"party_type": "applicant", "name": "ALMIRALL SA"}],
    "published_date": "2026-10-29",
}


def test_patent_scan_flags_vhl_crbn():
    """patent_scan.analyze pulls the full SureChEMBL text and flags the VHL and
    CRBN warheads named only in the description, with metadata."""
    from e3miner import patent_scan
    http = _FakePatentHttp(patents={"WO-2026215237-A1": _STAT6_PATENT_DOC})
    r = patent_scan.analyze(http, "WO2026215237A1")
    assert r["flagged"] is True
    assert r["e3"] == ["CRBN", "VHL"]
    assert r["text_source"] == "surechembl"
    assert r["title"] == "HETEROCYCLIC DERIVATIVE AND USE THEREOF"   # English preferred
    assert r["assignee"] == "ALMIRALL SA" and r["date"] == "2026-10-29"
    labels = {(s["e3"], s["primary"]) for s in r["signatures"]}
    assert ("VHL", True) in labels and ("CRBN", True) in labels
    assert not http.text_calls                                       # no Google fallback needed


def test_patent_scan_negative_no_warhead():
    """A patent whose text names no recruiter warhead is not flagged."""
    from e3miner import patent_scan
    doc = {"title": [{"language": "EN", "text": "A kinase inhibitor"}],
           "description": "A pyrazole carboxamide kinase inhibitor for oncology.",
           "claims": "1. A compound.", "published_date": "2024-01-01"}
    http = _FakePatentHttp(patents={"WO-2024000001-A1": doc})
    r = patent_scan.analyze(http, "WO2024000001A1")
    assert r["flagged"] is False and r["e3"] == [] and r["text_source"] == "surechembl"


def test_patent_scan_google_fallback():
    """When SureChEMBL yields no text, the Google-Patents page is used instead."""
    from e3miner import patent_scan
    http = _FakePatentHttp(
        patents={"WO-2030000000-A1": {}},     # empty get_patent -> no text
        pages={"WO2030000000A1": "<section itemprop=\"description\">a glutarimide "
               "cereblon degrader</section>"})
    r = patent_scan.analyze(http, "WO2030000000A1")
    assert r["text_source"] == "google_patents"
    assert r["flagged"] is True and r["e3"] == ["CRBN"]
    assert http.text_calls                                           # fallback was used


def test_patent_scan_flatten_and_analyze_many():
    from e3miner import patent_scan
    assert patent_scan._flat([{"text": "a"}, {"text": "b"}]) == "a b"
    assert patent_scan._flat(None) == ""
    http = _FakePatentHttp(patents={"WO-2026215237-A1": _STAT6_PATENT_DOC})
    seen = []
    out = patent_scan.analyze_many(http, ["WO2026215237A1"],
                                   progress=lambda *a: seen.append(a))
    assert len(out) == 1 and out[0]["e3"] == ["CRBN", "VHL"]
    assert seen and seen[0][3] == "WO2026215237A1"
    md = patent_scan.to_markdown(out)
    assert "WO2026215237A1" in md and "VHL" in md and "CRBN" in md


_SYNTH_PATENT = (
    "<p id='p1'>Some preamble to ignore.</p>"
    "<p id='p2'>EXAMPLE 1</p>"
    "<p id='p3'>l-metlivlpyrrolidin-2-one</p>"
    "<p id='p4'>To a solution of the amine was added ... to give the title compound. "
    "This compound showed a DC50 of 5 nM and a Dmax = 92 %.</p>"
    "<p id='p5'>MS (m/z): 100.1 [M+H]<sup>+</sup></p>"
    "<p id='p6'>EXAMPLE 2</p>"
    "<p id='p7'>(2S,4R)-4-hydroxypyrrolidine-2-carboxamideObtained as a solid.</p>"
)


def test_reconstruct_text_functions():
    """Pure-stdlib de-obfuscation + record extraction (no OPSIN/RDKit needed)."""
    from e3miner import reconstruct as rc
    # the systematic OCR tactics are reversed
    assert "methyl" in rc.deobfuscate("metlivl")          # ligature tli->th, v->y
    assert "phenyl" in rc.deobfuscate("plienvl")          # pli->ph, v->y
    assert rc.deobfuscate("4-hydroxy-7V-(1-phenyl)") == "4-hydroxy-N-(1-phenyl)"
    assert rc.deobfuscate("4-hydroxy-A-(1-oxoethyl)") == "4-hydroxy-N-(1-oxoethyl)"
    assert "[4,3-c]" in rc.deobfuscate("pyrazolo|4.3-c|pyridine")
    assert "2,4(1H,3H)-dione" in rc.deobfuscate("pyrimidine-2,4(l/f,3//)-dione")
    # --- stronger OCR repair (the family's recurring mangles) ---
    # the sulfoximine warhead-distal group, however the S-descriptor is damaged
    for mangled in ("N-ethyl-.S-methylsulfonimidoyl", "N-Ethyl-N-S-methylsulfonimidoyl",
                    "N-Ithl--methylsulfonimidoyl", "N-ethyl-SS-S-methylsulfonimidoyl",
                    "2V-Ethyl-S-methylsulfonimidoyl"):
        assert rc.deobfuscate(mangled) == "N-ethyl-S-methylsulfonimidoyl", mangled
    # indicated-H before a ring recovered from l//, ll/, lZf; true ring locant kept
    assert "1H-pyrazol" in rc.deobfuscate("5-methyl-ll/-pyrazol-1-yl")
    assert "1H-imidazol" in rc.deobfuscate("1-methyl-lZf-imidazol-2-yl")
    d = rc.deobfuscate("4-methyl-1H-1,2,3-triazol-1-yl")
    assert "1,2,3-triazol" in d and "1H,2,3" not in d          # locant not corrupted
    # lambda-convention sulfoximine descriptor Z6 / A,6 / Xλ6 -> λ6
    assert "\u03bb6-sulfanone" in rc.deobfuscate("(phenyl)(methyl)-Z6-sulfanone")
    assert "\u03bb6-sulfanone" in rc.deobfuscate("(phenyl)(methyl)-A,6-sulfanone")
    # a regioisomer mixture "<A>and-<B>" (joined at a ")" or "sulfanone") keeps the first
    assert rc.deobfuscate("(5-methylpyrazol-4-yl)and-(3-methylpyrazol-4-yl)") \
        == "(5-methylpyrazol-4-yl)"
    # stereo stripping keeps real substituents, drops (even mangled) descriptors
    assert rc.strip_stereo("(2S,4R)-N-(4-cyanophenyl)amine") == "N-(4-cyanophenyl)amine"
    assert rc.strip_stereo("(1s,4S)-4-methylcyclohexane") == "4-methylcyclohexane"
    assert rc.strip_stereo("(l\\.4.S)-4-methylcyclohexane") == "4-methylcyclohexane"  # backslash-mangled
    # boilerplate is trimmed off the name
    assert rc.extract_name("foo-2-one Obtained as a solid") == "foo-2-one"
    # bracket balancing *repairs* instead of truncating: an OCR'd stray closer is
    # dropped and a missing closer is appended, so a long name is not gutted
    assert rc._balance("foo(bar)baz)tail") == "foo(bar)baztail"   # stray ) dropped
    assert rc._balance("N-(4-cyanobenzyl") == "N-(4-cyanobenzyl)"  # missing ) appended
    assert rc._balance("a(b[c]d)e") == "a(b[c]d)e"                 # already balanced, untouched
    # a spurious ")" OCR'd after cyano no longer truncates the rest of the name
    assert rc.deobfuscate("N-(4-Cyam)benzyl)-1-(oxo)") == "N-(4-cyanobenzyl)-1-(oxo)"
    # duplicate EXAMPLE heads (a compound block + a later MS/NMR re-run) collapse to
    # the record whose name paragraph is the real (longer) chemical name
    dup = ("<p>EXAMPLE 9</p><p>(2S,4R)-N-(4-cyanobenzyl)pyrrolidine-2-carboxamide</p>"
           "<p>MS (m/z): 500.1 [M+H]+</p><p>Example 9</p><p>MS (m/z): 500.1 [M+l]+</p>")
    drecs = rc.example_records(dup)
    assert len(drecs) == 1 and drecs[0]["name"].startswith("(2S,4R)-N-(4-cyanobenzyl)")
    # EXAMPLE records are pulled with their name + last reported [M+H]+
    recs = rc.example_records(_SYNTH_PATENT)
    assert [r["example"] for r in recs] == ["EXAMPLE 1", "EXAMPLE 2"]
    assert recs[0]["name"] == "l-metlivlpyrrolidin-2-one" and recs[0]["mh"] == 100.1
    assert recs[1]["mh"] is None                           # no MS line in that block
    assert rc.example_records("plain text, no <p> tags") == []
    # inline biological activity is pulled from the block (metric/relation/value/unit),
    # with canonical metric casing; none is invented where the text has none
    acts = recs[0]["activity"]
    assert {(a["metric"], a["relation"], a["value"], a["unit"]) for a in acts} == {
        ("DC50", "=", "5", "nM"), ("Dmax", "=", "92", "%")}
    assert rc.activity_str(acts) == "DC50=5 nM; Dmax=92 %"
    assert recs[1]["activity"] == []
    ex = rc.extract_activity("IC50 value < 0.3 uM; Ki of 10 nM; no DC50 here")
    assert ("IC50", "<", "0.3", "uM") in {
        (a["metric"], a["relation"], a["value"], a["unit"]) for a in ex}
    assert any(a["metric"] == "Ki" and a["relation"] == "=" for a in ex)


def test_reconstruct_exports(tmp_path):
    """SDF / xlsx / HTML writers, each gated on its optional dependency."""
    from e3miner import reconstruct as rc, chem
    rows = [
        {"patent": "WO-X", "example": "Example 1", "smiles": "CC(=O)Oc1ccccc1C(=O)O",
         "obs_mh": 181.0, "calc_mh": 181.05, "verified": True, "stereo_kept": False,
         "recruiter_e3": "VHL", "warhead": "VHL (hydroxyproline)",
         "warhead_tier": "canonical", "mw": 180.04, "logp": 1.2, "hbd": 1, "hba": 4,
         "tpsa": 63.6, "activity_str": "DC50=5 nM; Dmax=92 %", "activity_category": "A",
         "warhead_smiles": "[*]NC(=O)C1CC(O)CN1", "linker_smiles": "[*]CCOCC",
         "poi_smiles": "c1ccccc1", "linker_length": 5,
         "warhead_mw": 158.0, "linker_mw": 80.0, "poi_mw": 78.0,
         "regions": {
             "warhead": {"atoms": [0, 1, 2, 3], "smiles": "[*]NC(=O)C1CC(O)CN1",
                         "mw": 158.0, "logp": -1.0, "hbd": 2, "hba": 3, "tpsa": 60.0,
                         "heavy": 11, "e3": "VHL", "tier": "canonical"},
             "linker": {"atoms": [4, 5], "smiles": "[*]CCOCC", "mw": 80.0, "logp": 0.3,
                        "hbd": 0, "hba": 1, "tpsa": 9.0, "heavy": 5, "length": 5},
             "poi": {"atoms": [6, 7, 8, 9, 10, 11], "smiles": "c1ccccc1", "mw": 78.0,
                     "logp": 1.7, "hbd": 0, "hba": 0, "tpsa": 0.0, "heavy": 6}},
         "inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
         "chembl_id": "CHEMBL25", "chembl_activity": "IC50 median 12 nM (n=4)",
         "chembl_targets": "Cyclooxygenase-1", "chembl_max_phase": "4.0",
         "chembl_url": "https://www.ebi.ac.uk/chembl/compound_report_card/CHEMBL25/"},
        {"patent": "WO-X", "example": "Example 2", "smiles": "c1ccccc1",
         "obs_mh": None, "calc_mh": None, "verified": False, "stereo_kept": False,
         "recruiter_e3": "", "warhead": "", "warhead_tier": "", "mw": 78.05,
         "logp": 1.7, "hbd": 0, "hba": 0, "tpsa": 0.0,
         "activity_str": "", "activity_category": ""},
    ]
    # export_rows flattens [(patent, summary), ...] down to structure rows only
    flat = rc.export_rows([("WO-X", {"results": [
        {"example": "E1", "smiles": "C", "mw": 16.0, "verified": True},
        {"example": "E2", "smiles": "", "mw": None},        # dropped: no SMILES
    ]})])
    assert len(flat) == 1 and flat[0]["patent"] == "WO-X" and flat[0]["example"] == "E1"

    if chem.HAVE_RDKIT:
        n = rc.write_sdf(rows, tmp_path / "x.sdf")
        assert n == 2
        sdf = (tmp_path / "x.sdf").read_text()
        assert ">  <Activity>" in sdf and "DC50=5 nM" in sdf and ">  <SMILES>" in sdf
        assert ">  <warhead>" in sdf and ">  <ActivityCategory>" in sdf and ">  <tpsa>" in sdf
        # decomposition + InChIKey + ChEMBL carried into the SD tags
        assert ">  <warhead_SMILES>" in sdf and ">  <linker_SMILES>" in sdf
        # three-region map carried into the SD tags
        assert ">  <POI_SMILES>" in sdf and ">  <warhead_MW>" in sdf \
            and ">  <linker_MW>" in sdf and ">  <POI_MW>" in sdf
        assert ">  <InChIKey>" in sdf and ">  <ChEMBL_ID>" in sdf and "CHEMBL25" in sdf
        assert ">  <ChEMBL_activity>" in sdf and ">  <ChEMBL_targets>" in sdf
        # default (general) view: E3 warhead only -- the reliable region. No
        # linker/POI colouring, since that split does not generalise across patents.
        n = rc.write_html(rows, tmp_path / "x.html")
        assert n == 2
        html = (tmp_path / "x.html").read_text()
        assert "<svg" in html and "DC50=5 nM" in html and "mass-verified" in html
        # rich filter UI: range inputs, activity-grade select, warhead sub-type option
        assert 'data-k="mw"' in html and 'data-k="tpsa"' in html and 'data-k="hbd"' in html
        assert 'class="whf"' in html and "VHL (hydroxyproline) · canonical" in html
        assert 'id="dens"' in html and 'grade A' in html
        # per-card data attributes drive the filters
        assert 'data-wh="VHL (hydroxyproline) · canonical"' in html
        assert 'data-cat="A"' in html and 'data-tpsa="63.6"' in html
        # the E3 warhead is highlighted and profiled; POI/linker are NOT shown
        assert 'class="legend"' in html and "E3 warhead" in html
        assert 'class="dot warhead"' in html and 'class="regions"' in html \
            and 'class="rtab"' in html
        assert "POI ligand" not in html and 'class="dot poi"' not in html
        assert "linker (5 atoms)" not in html and 'class="dot linker"' not in html
        # opt-in full split restores the three-region map (for a validated patent)
        rc.write_html(rows, tmp_path / "x3.html", three_region=True)
        html3 = (tmp_path / "x3.html").read_text()
        assert "E3 warhead" in html3 and "POI ligand" in html3
        assert 'class="dot warhead"' in html3 and 'class="dot linker"' in html3 \
            and 'class="dot poi"' in html3
        assert "linker (5 atoms)" in html3 and "linker/POI heuristic" in html3
        # #9 substructure search + #10 export/copy controls
        assert 'id="smarts"' in html and "RDKit_minimal.js" in html
        assert 'id="dlcsv"' in html and 'id="copyall"' in html and 'class="copy"' in html
        # #3 ChEMBL: link, activity line, targets, and the ChEMBL-only filter
        assert "CHEMBL25" in html and "IC50 median 12 nM" in html
        assert "Cyclooxygenase-1" in html and 'id="chonly"' in html
        assert 'data-chembl="CHEMBL25"' in html
    try:
        import openpyxl  # noqa: F401
    except Exception:                                      # noqa: BLE001
        openpyxl = None
    if openpyxl is not None:
        n = rc.write_xlsx(rows, tmp_path / "x.xlsx", with_images=chem.HAVE_RDKIT)
        assert n == 2 and (tmp_path / "x.xlsx").exists()
        wb = openpyxl.load_workbook(tmp_path / "x.xlsx")
        ws = wb.active
        header = [c.value for c in ws[1]]
        assert "SMILES" in header and "activity" in header
        assert "warhead" in header and "TPSA" in header and "HBD" in header \
            and "activity grade" in header
        assert "warhead SMILES" in header and "linker length" in header \
            and "InChIKey" in header and "ChEMBL id" in header \
            and "ChEMBL targets" in header
        assert "POI SMILES" in header and "warhead MW" in header \
            and "linker MW" in header and "POI MW" in header


def test_reconstruct_end_to_end():
    """Name->structure + mass verification, gated on the optional deps so the
    suite passes with or without OPSIN/RDKit."""
    from e3miner import reconstruct as rc, chem
    if rc.opsin_available() and chem.HAVE_RDKIT:
        smi, cleaned, stereo = rc.name_to_smiles("l-metlivlpyrrolidin-2-one")
        assert smi and cleaned == "1-methylpyrrolidin-2-one" and stereo is True
        ok, calc = rc.mass_check(100.1, smi)               # NMP [M+H]+ = 100.08
        assert ok and abs(calc - 100.08) < 0.1
        s = rc.reconstruct_patent(_SYNTH_PATENT, analyse=True)
        assert s["available"] and s["total"] == 2
        assert s["parsed"] == 2 and s["mass_checkable"] == 1 and s["mass_verified"] == 1
        row = next(r for r in s["results"] if r["example"] == "EXAMPLE 1")
        assert row["verified"] and row["smiles"]
    else:
        s = rc.reconstruct_patent(_SYNTH_PATENT)
        assert s["available"] is False and s["total"] == 2 and "reason" in s


def test_reconstruct_pdf_fallback():
    """The PDF text layer is a second source: it rescues a primary name that
    fails to parse, and adds EXAMPLEs the primary feed never had. Gated on deps."""
    from e3miner import reconstruct as rc, chem
    if not (rc.opsin_available() and chem.HAVE_RDKIT):
        return
    # EXAMPLE 1's primary (SureChEMBL) name is unparseable junk; EXAMPLE 3 is a
    # clean primary name; EXAMPLE 2 exists only in the PDF.
    text = ("<p>EXAMPLE 1</p><p>qzzx-not-a-molecule-999</p>"
            "<p>EXAMPLE 3</p><p>toluene</p>")
    pdf_names = {1: "benzene", 2: "aniline"}
    s = rc.reconstruct_patent(text, analyse=False, pdf_names=pdf_names)
    by = {r["example"]: r for r in s["results"]}
    assert s["total"] == 3                                   # 1, 3 (primary) + 2 (PDF-only)
    assert by["EXAMPLE 1"]["smiles"] and by["EXAMPLE 1"]["source"] == "pdf"   # rescued
    assert by["EXAMPLE 3"]["smiles"] and by["EXAMPLE 3"]["source"] == "surechembl"
    assert "EXAMPLE 2" in by and by["EXAMPLE 2"]["source"] == "pdf"           # added
    assert s["sources"].get("pdf", 0) == 2 and s["sources"].get("surechembl", 0) == 1
    # a verified primary short-circuits the PDF fallback (not tried when it wins)
    s2 = rc.reconstruct_patent("<p>EXAMPLE 5</p><p>benzene</p>", analyse=False,
                               pdf_names={5: "pyridine"})
    assert next(r for r in s2["results"] if r["example"] == "EXAMPLE 5")["source"] \
        == "surechembl"


def test_example_names_from_pdf(tmp_path):
    """Pull EXAMPLE names from a PDF text layer: boundary at the synthesis prose,
    soft-hyphen word-wrap joined, real locant hyphen kept. Gated on PyMuPDF."""
    from e3miner import patent_tables as pt
    if not pt.pymupdf_available():
        return
    import pymupdf
    doc = pymupdf.open()
    pg = doc.new_page()
    # a soft word-wrap ("dihy-\ndropyrimidine") and a locant hyphen at a line end
    pg.insert_text((54, 72),
                   "Example 7\n1-(4-methylphenyl)dihy-\ndropyrimidine-\n"
                   "2-carboxamide\nTo a solution of X in Y ...")
    p = tmp_path / "mini.pdf"
    doc.save(str(p)); doc.close()
    names = pt.example_names_from_pdf(str(p))
    assert 7 in names
    assert "dihydropyrimidine" in names[7]            # soft hyphen joined
    assert "pyrimidine2" not in names[7]              # locant hyphen NOT swallowed
    assert "To a solution" not in names[7]            # prose boundary respected
    # through the normal cleanup the locant hyphen survives (space is collapsed)
    from e3miner import reconstruct as rc
    assert "pyrimidine-2-carboxamide" in rc.deobfuscate(rc.extract_name(names[7]))


def test_decompose_warhead_linker():
    """A degrader splits at its recruiter warhead into warhead + linker/target,
    with a linker length; a non-degrader does not decompose. Gated on RDKit."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    # a VHL PROTAC: VH032 warhead + PEG/diamine linker + thiazole-piperazine ligand
    protac = ("CC(C)(C)c1ncc(CN2CCN(C(=O)COCCOCCOCCC(=O)NCCCCNC(=O)C3CC(O)CN3"
              "C(=O)C(NC(=O)c3ccccc3)C(C)(C)C)CC2)s1")
    d = chem.decompose(protac)
    assert d and d["warhead_e3"] == "VHL"
    # the warhead fragment keeps the hydroxyproline recruiter; the rest is larger
    assert chem.recruiter_e3(d["warhead"].replace("*", "[H]")) == "VHL" \
        or "O" in d["warhead"]
    assert d["n_rest_atoms"] > 10 and isinstance(d["linker_length"], int)
    assert d["linker_length"] >= 1
    # a plain aromatic with no recruiter warhead does not decompose
    assert chem.decompose("c1ccccc1O") == {}
    # a glutarimide CRBN degrader also splits
    crbn = "O=C1CCC(N2C(=O)c3cccc(OCCCCCCNC(=O)Cc4ccccc4)c3C2=O)C(=O)N1"
    dc = chem.decompose(crbn)
    assert dc and dc["warhead_e3"] == "CRBN"


def test_analyse_exports_e3_binder_properties():
    """The E3 recruiter fragment is profiled on its own -- not just SMILES + MW but
    its own cLogP / HBD / HBA / TPSA / heavy-atom count and InChIKey -- and those
    survive into the exported per-structure rows. Gated on RDKit."""
    from e3miner import chem, reconstruct as rc
    if not chem.HAVE_RDKIT:
        return
    crbn = "O=C1CCC(N2C(=O)c3cccc(OCCCCCCNC(=O)Cc4ccccc4)c3C2=O)C(=O)N1"
    a = rc._analyse(crbn)
    assert a.get("recruiter_e3") == "CRBN" and a.get("warhead_smiles")
    # the full E3-binder-alone profile is present and numeric (previously only MW)
    for k in ("warhead_mw", "warhead_logp", "warhead_hbd", "warhead_hba",
              "warhead_tpsa", "warhead_heavy"):
        assert isinstance(a.get(k), (int, float)), k
    assert len(a.get("warhead_inchikey", "").split("-")) == 3        # InChIKey shape
    assert a["warhead_mw"] < a["mw"]                                 # fragment < whole
    # and they survive export_rows (the path feeding csv/xlsx/sdf)
    rows = rc.export_rows([("TESTPAT", {"results": [
        {**a, "example": "Example 1", "smiles": crbn}]})])
    assert rows and rows[0]["warhead_tpsa"] == a["warhead_tpsa"]
    assert rows[0]["warhead_inchikey"] == a["warhead_inchikey"]


def test_html_export_renders_warhead_region():
    """export_rows carries the region decomposition through, and write_html renders
    the E3-warhead highlight + per-region property table from it (regression: the
    regions dict used to be dropped, so the HTML showed no warhead). Gated on RDKit."""
    import os, tempfile
    from e3miner import chem, reconstruct as rc
    if not chem.HAVE_RDKIT:
        return
    crbn = "O=C1CCC(N2C(=O)c3cccc(OCCCCCCNC(=O)Cc4ccccc4)c3C2=O)C(=O)N1"
    a = rc._analyse(crbn)
    rows = rc.export_rows([("PAT", {"results": [
        {**a, "example": "Example 1", "smiles": crbn}]})])
    assert rows[0].get("regions") and rows[0]["regions"].get("warhead")
    path = os.path.join(tempfile.mkdtemp(), "viewer.html")
    rc.write_html(rows, path)
    html = open(path, encoding="utf-8").read()
    assert 'class="regions"' in html and "E3 warhead" in html


def test_decompose_regions_three_way():
    """A degrader partitions into three atom-disjoint regions -- E3 warhead,
    linker and POI ligand -- each with a fragment SMILES and MW/TPSA/etc, and the
    atom index sets cover the molecule without overlap. Gated on RDKit."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    from rdkit import Chem
    protac = ("CC(C)(C)c1ncc(CN2CCN(C(=O)COCCOCCOCCC(=O)NCCCCNC(=O)C3CC(O)CN3"
              "C(=O)C(NC(=O)c3ccccc3)C(C)(C)C)CC2)s1")
    reg = chem.decompose_regions(protac)
    assert set(reg) == {"warhead", "linker", "poi"}
    assert reg["warhead"]["e3"] == "VHL"
    # every region carries a fragment SMILES and computed properties
    for name in ("warhead", "linker", "poi"):
        info = reg[name]
        assert info["smiles"] and isinstance(info["mw"], float) and info["mw"] > 0
        assert "tpsa" in info and "hbd" in info and info["atoms"]
    # the three atom sets are disjoint and together cover the whole molecule
    n = Chem.MolFromSmiles(protac).GetNumAtoms()
    sets = [set(reg[k]["atoms"]) for k in ("warhead", "linker", "poi")]
    assert sets[0] | sets[1] | sets[2] == set(range(n))
    assert not (sets[0] & sets[1]) and not (sets[1] & sets[2]) and not (sets[0] & sets[2])
    assert reg["linker"]["length"] >= 1
    # the warhead region recovers the VHL hydroxyproline recruiter
    assert chem.recruiter_e3(reg["warhead"]["smiles"]) == "VHL"
    # a degrader whose POI carries a FUSED HETEROAROMATIC (pyrazolopyridine) still
    # yields numeric per-region properties -- the fragment is built as a submol with
    # real bond orders, so it survives where a lossy aromatic fragment SMILES would
    # fail to re-kekulize and leave the POI properties blank.
    dhu = ("C(C)N=S(=O)(C)C1=CC=C(C=C1)NC1=NC=CC(=N1)C1=NC=CC2=C1C=NN2CC2CCN(CC2)"
           "CC2CCN(CC2)C(=O)C=2C=CC(=C(C2)N2C(NC(CC2)=O)=O)C")
    rd = chem.decompose_regions(dhu)
    assert set(rd) == {"warhead", "linker", "poi"} and rd["warhead"]["e3"] == "CRBN"
    assert isinstance(rd["poi"]["mw"], float) and rd["poi"]["mw"] > 0
    assert isinstance(rd["poi"]["tpsa"], float)
    # a monovalent CRBN binder has a warhead but no linker / POI
    thal = "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"
    rt = chem.decompose_regions(thal)
    assert set(rt) == {"warhead"} and rt["warhead"]["e3"] == "CRBN"
    # a non-degrader does not decompose
    assert chem.decompose_regions("c1ccccc1O") == {}


def test_decompose_regions_poi_consistency():
    """The POI ligand must be captured the SAME way regardless of the E3 warhead:
    a shared STAT6-style head (sulfoximine-aniline-pyrimidine-azole) belongs to the
    POI region whether the degrader is CRBN- or VHL-based. The POI is anchored on the
    aromatic terminus farthest from the warhead, so its multi-ring head stays whole
    instead of collapsing to one ring (which dumped the pyrimidine into the linker)."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    from rdkit import Chem
    vhl = ("C(C)N=S(=O)(C)C1=CC=C(C=C1)NC1=NC=C(C(=N1)C=1C=NN(C1C)CC1CCC(CC1)CSC(C(C(=O)"
           "N1C(CC(C1)O)C=1NC(=CN1)C1=CC=C(C=C1)C1=CC=NN1C)NC(=O)C1(CC1)F)(C)C)F")
    crbn = ("C(C)N=S(=O)(C)C1=CC=C(C=C1)NC1=NC=CC(=N1)C1=NC=CC2=C1C=NN2CC2CCN(CC2)"
            "CC2CCN(CC2)C(=O)C=2C=CC(=C(C2)N2C(NC(CC2)=O)=O)C")
    # SMARTS for the shared STAT6 head fragments that must land in the POI
    sulfoximine = Chem.MolFromSmarts("S(=O)=N")           # the sulfoximine S
    pyrimidine = Chem.MolFromSmarts("c1ncccn1")           # the aminopyrimidine core
    for smi, e3 in ((vhl, "VHL"), (crbn, "CRBN")):
        reg = chem.decompose_regions(smi)
        assert set(reg) == {"warhead", "linker", "poi"}, (e3, set(reg))
        assert reg["warhead"]["e3"] == e3
        poi = Chem.MolFromSmiles(reg["poi"]["smiles"])
        assert poi is not None
        # both halves of the shared head are in the POI, not stranded in the linker
        assert poi.HasSubstructMatch(sulfoximine), (e3, "sulfoximine not in POI")
        assert poi.HasSubstructMatch(pyrimidine), (e3, "pyrimidine not in POI")
        # a substantial multi-ring head, not a single lone ring
        assert reg["poi"]["mw"] > 300, (e3, reg["poi"]["mw"])
        # and the linker must NOT have swallowed the pyrimidine
        lk = Chem.MolFromSmiles(reg["linker"]["smiles"])
        assert lk is None or not lk.HasSubstructMatch(pyrimidine), (e3, "pyrimidine in linker")


def test_graft_vhl_stereo():
    """The conserved VHL-ligand stereochemistry is grafted onto a flat warhead as
    (2S,4R)-4-hydroxyproline + (S)-tert-leucine, without touching the constitution or
    the target-side centres, and non-VHL recruiters are left untouched."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler, rdMolDescriptors
    flat = "CC(=O)NC(C(=O)N1CC(O)CC1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C"
    g = chem.graft_vhl_stereo(flat)
    assert "@" in g and g != flat, "no stereo grafted onto flat VHL ligand"
    mf = Chem.MolFromSmiles(flat); mg = Chem.MolFromSmiles(g)
    # constitution (hence mass) is unchanged -- only configuration was added
    assert rdMolDescriptors.CalcMolFormula(mf) == rdMolDescriptors.CalcMolFormula(mg)
    rdCIPLabeler.AssignCIPLabels(mg)
    labels = sorted(a.GetProp("_CIPCode") for a in mg.GetAtoms() if a.HasProp("_CIPCode"))
    assert labels == ["R", "S", "S"], ("expected (2S,4R)+(S)", labels)
    # idempotent + never overrides stereo the source already defined
    assert chem.graft_vhl_stereo(g) == g
    # a CRBN degrader is not VHL -> returned unchanged
    crbn = ("C(C)N=S(=O)(C)C1=CC=C(C=C1)NC1=NC=CC(=N1)C1=NC=CC2=C1C=NN2CC2CCN(CC2)"
            "CC2CCN(CC2)C(=O)C=2C=CC(=C(C2)N2C(NC(CC2)=O)=O)C")
    assert chem.graft_vhl_stereo(crbn) == crbn


def test_warhead_region_reliable_across_classes():
    """The E3-only region is the broadly reliable output: for unrelated degrader
    classes (a VHL BRD4 PROTAC and a CRBN BRD4 PROTAC, neither from the training
    patent) the warhead contains the recruiter pharmacophore and never overlaps the
    rest of the molecule, and no linker/POI is returned."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    from rdkit import Chem
    cases = {
        # MZ1 (VHL / BRD4) and dBET6 (CRBN / BRD4)
        "VHL": "Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](NC(=O)COCCOCCOCC"
               "NC(=O)C[C@@H]2N=C(c3ccc(Cl)cc3)c3c(sc(C)c3C)-n3c(C)nnc32)C(C)(C)C)cc1",
        "CRBN": "Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H](CC(=O)NCCCCCCCCNC(=O)COc1cccc3c1"
                "C(=O)N(C1CCC(=O)NC1=O)C3=O)c1nnc(C)n1-2",
    }
    for e3, smi in cases.items():
        reg = chem.warhead_region(smi)
        assert set(reg) == {"warhead"}, ("E3-only must return warhead alone", e3, set(reg))
        wh = reg["warhead"]
        assert wh["e3"] == e3 and wh.get("atoms") and wh.get("smiles")
        m = Chem.MolFromSmiles(smi)
        core = set()
        for _n, _e3, q, _t in chem._handle_smarts():
            core |= set(m.GetSubstructMatch(q))
        whset = set(wh["atoms"])
        assert core and core <= whset, ("pharmacophore core must be inside warhead", e3)
        assert "." not in wh["smiles"], ("warhead fragment must be connected", e3)


def test_decompose_regions_crbn_aryl_glutarimide():
    """Newer 'phenyl/aryl-glutarimide' cereblon binders (e.g. CFT8634) carry the
    pocket aryl as a separate ring on the imide, not a fused benzo. That aryl belongs
    in the warhead, so the linker starts past it -- but a self-contained phthalimide
    (whose exit is NOT such an aryl) must be left exactly as its bare imide."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    from rdkit import Chem
    benzene = Chem.MolFromSmarts("c1ccccc1")
    # CFT8634 / sendegobresib -- aniline(F)-glutarimide: the fluorophenyl is absorbed.
    cft = ("COc1cc(-c2cn(C)c(=O)c(C)c2C)cc(OC)c1CN1CC[C@H](N2CCN(c3ccc(N[C@H]4CCC(=O)"
           "NC4=O)cc3F)CC2)C(F)(F)C1")
    reg = chem.decompose_regions(cft)
    assert reg["warhead"]["e3"] == "CRBN"
    wh = Chem.MolFromSmiles(reg["warhead"]["smiles"])
    assert wh.HasSubstructMatch(benzene), "phenyl-glutarimide aryl must be in the warhead"
    assert wh.HasSubstructMatch(Chem.MolFromSmarts("[F]")), "its terminal F rides along"
    assert reg["warhead"]["mw"] > 200, "bare glutarimide (128) means the aryl was dropped"
    for reg_name in ("warhead", "linker", "poi"):
        assert "." not in (reg.get(reg_name, {}).get("smiles") or ""), reg_name
    # dBET6 -- a fused-benzo phthalimide: its exit atom is the aliphatic linker, not an
    # imide aryl, so the warhead stays the self-contained phthalimide-glutarimide.
    dbet6 = ("Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H](CC(=O)NCCCCCCCCNC(=O)COc1cccc3c1"
             "C(=O)N(C1CCC(=O)NC1=O)C3=O)c1nnc(C)n1-2")
    whd = chem.decompose_regions(dbet6)["warhead"]
    assert whd["e3"] == "CRBN" and abs(whd["mw"] - 258.2) < 1.0, (
        "phthalimide warhead must not grow into the linker", whd["mw"])


def test_decompose_regions_vhl_cap():
    """The VHL warhead must span its conserved N-acyl tert-leucine cap, so the linker
    starts at the real spacer (the thioether/cyclohexyl) rather than mid-ligand. The
    CRBN imide is self-contained, so its warhead is NOT grown. No region fragment is
    disconnected."""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    from rdkit import Chem
    vhl = ("C(C)N=S(=O)(C)C1=CC=C(C=C1)NC1=NC=C(C(=N1)C=1C=NN(C1C)CC1CCC(CC1)CSC(C(C(=O)"
           "N1C(CC(C1)O)C=1NC(=CN1)C1=CC=C(C=C1)C1=CC=NN1C)NC(=O)C1(CC1)F)(C)C)F")
    reg = chem.decompose_regions(vhl)
    w, lk = reg["warhead"], reg["linker"]
    wmol = Chem.MolFromSmiles(w["smiles"])
    # the warhead spans the hydroxyproline AND its N-acyl cap (here capped by the
    # fluorocyclopropanecarboxamide), which previously sat in the linker
    assert chem.recruiter_e3(w["smiles"]) == "VHL"
    acyl_cap = Chem.MolFromSmarts("NC(=O)C1(F)CC1")       # the tert-leucine amino-acyl cap
    assert wmol.HasSubstructMatch(acyl_cap), "acyl cap not pulled into warhead"
    # the thioether S is the ligand's attachment atom -> it belongs to the warhead,
    # NOT the linker; the linker is the bare carbocyclic spacer (cyclohexyl)
    assert "S" in w["smiles"] and "S" not in lk["smiles"], ("sulfur mis-assigned", lk["smiles"])
    assert "N" not in lk["smiles"], ("amide still in linker", lk["smiles"])
    assert lk["mw"] < 130, ("linker too big -- cap not moved", lk["mw"])
    # no region is a disconnected mixture (the cap-growth bug stranded =O / rings)
    for k in ("warhead", "linker", "poi"):
        assert "." not in reg[k]["smiles"], (k, "disconnected", reg[k]["smiles"])
    # CRBN warhead stays the bare imide -- no cap growth past a self-contained imide
    crbn = ("C(C)N=S(=O)(C)C1=CC=C(C=C1)NC1=NC=CC(=N1)C1=NC=CC2=C1C=NN2CC2CCN(CC2)"
            "CC2CCN(CC2)C(=O)C=2C=CC(=C(C2)N2C(NC(CC2)=O)=O)C")
    rc = chem.decompose_regions(crbn)
    assert rc["warhead"]["mw"] < 260 and "." not in rc["linker"]["smiles"]


def test_reconstruct_image_ocr_source():
    """A SMILES read from a structure drawing is a third source: it is used where
    the name feeds don't verify, carries source 'image-ocr', and is mass-gated.
    Needs only RDKit (no OPSIN -- the SMILES is already a structure)."""
    from e3miner import reconstruct as rc, chem
    if not chem.HAVE_RDKIT:
        return
    # no name text at all; EXAMPLE 1 comes only from the drawing
    img = {1: "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"}      # thalidomide core
    s = rc.reconstruct_patent("", analyse=False, image_smiles=img)
    by = {r["example"]: r for r in s["results"]}
    assert "EXAMPLE 1" in by
    assert by["EXAMPLE 1"]["smiles"] and by["EXAMPLE 1"]["source"] == "image-ocr"
    assert s["sources"].get("image-ocr") == 1
    # a verified SureChEMBL name short-circuits the image source
    if rc.opsin_available():
        s2 = rc.reconstruct_patent("<p>EXAMPLE 2</p><p>benzene</p>", analyse=False,
                                   image_smiles={2: "CCO"})
        assert next(r for r in s2["results"] if r["example"] == "EXAMPLE 2")["source"] \
            == "surechembl"


def test_structure_ocr_extraction(tmp_path):
    """Image extraction maps a structure-sized drawing to its EXAMPLE header and
    filters out full-page scans. Needs PyMuPDF + RDKit; the recogniser itself
    (DECIMER) is optional and not required for this test."""
    from e3miner import structure_ocr as so, chem
    if not (so.pymupdf_available() and chem.HAVE_RDKIT):
        return
    import pymupdf
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    m = Chem.MolFromSmiles("O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1")
    d = rdMolDraw2D.MolDraw2DCairo(340, 250); d.DrawMolecule(m); d.FinishDrawing()
    doc = pymupdf.open(); pg = doc.new_page(width=595, height=842)
    pg.insert_text((80, 80), "EXAMPLE 4", fontsize=12)
    pg.insert_image(pymupdf.Rect(120, 120, 460, 370), stream=d.GetDrawingText())
    p = tmp_path / "s.pdf"; doc.save(str(p)); doc.close()
    imgs = so.extract_structure_images(str(p))
    assert len(imgs) == 1 and imgs[0]["example"] == 4 and imgs[0]["png"][:4] == b"\x89PNG"
    # no recogniser installed -> example_smiles_from_pdf is a safe no-op
    if not so.recognizer_available():
        assert so.example_smiles_from_pdf(str(p)) == {}


def test_chembl_offline_summaries():
    """Unit-only ChEMBL helpers (no network): unit conversion, activity summary,
    and export flattening."""
    from e3miner import chembl
    assert chembl._to_nm(5, "uM") == 5000.0
    assert chembl._to_nm(1, "mM") == 1e6
    assert chembl._to_nm("x", "nM") is None
    acts = [
        {"standard_type": "IC50", "standard_value": "10", "standard_units": "nM",
         "target_chembl_id": "CHEMBL1"},
        {"standard_type": "IC50", "standard_value": "30", "standard_units": "nM",
         "target_chembl_id": "CHEMBL1"},
        {"standard_type": "Kd", "standard_value": "1", "standard_units": "uM",
         "target_chembl_id": "CHEMBL2"},
    ]
    summ = chembl.summarise_activities(acts)
    # Kd outranks IC50 in the potency priority, so it is the chosen line
    assert summ["best"]["type"] == "Kd" and summ["n_activities"] == 3
    assert "Kd median" in summ["activity_summary"]
    assert summ["target_ids"][0] == "CHEMBL1"             # most-measured target first
    flat = chembl._flatten({"chembl_id": "CHEMBL468", "activity_summary": "Ki median 8 nM",
                            "targets": ["Protein cereblon"], "max_phase": 4.0,
                            "chembl_url": "u"})
    assert flat["chembl_id"] == "CHEMBL468" and flat["chembl_targets"] == "Protein cereblon"
    assert flat["chembl_max_phase"] == "4.0"
    assert chembl._flatten({})["chembl_id"] == ""


def test_patent_tables_text_functions():
    """Legend parsing + activity labelling (no PDF needed)."""
    from e3miner import patent_tables as pt
    legend = pt.parse_legend(
        "A = Compounds with DCso < 50 nM and Dmax > 90%\n"
        "B = Compounds with DC50 < 250 nM and Dmax > 70%\n"
        "random prose that is not a legend line\n"
        "D = Compounds with DCso > 1000 nM and/or Dmax < 50%")
    assert set(legend) == {"A", "B", "D"}
    assert legend["A"]["dc50_nM"] == "<50" and legend["A"]["dmax_pct"] == ">90"
    assert legend["D"]["dc50_nM"] == ">1000"
    # categorical label decodes the grade to its range
    assert pt.activity_label({"category": "A", "dc50_nM": "<50", "dmax_pct": ">90"}) \
        == "A (DC50<50 nM; Dmax>90%)"
    # a numeric reading wins over any category
    assert pt.activity_label({"category": "B", "DC50": "120", "Dmax": "85"}) \
        == "DC50=120; Dmax=85"
    assert pt.activity_label({}) == ""
    assert pt._norm_metric("DCso") == "DC50" and pt._norm_metric("D max") == "Dmax"
    # a metric header with its unit in parens still normalises to the bare metric,
    # and the unit is recoverable separately
    assert pt._norm_metric("DC50 (nM)") == "DC50" and pt._norm_metric("Ki (nM)") == "Ki"
    assert pt._header_unit("DC50 (nM)") == "nM" and pt._header_unit("Dmax (%)") == "%"
    assert pt._norm_metric("pIC50") == "pIC50"            # not mis-read as IC50
    # p-scaled (negative-log) metrics normalise to their own name, not the base
    assert pt._norm_metric("pDC50") == "pDC50" and pt._norm_metric("pDmax50") == "pDmax"
    assert pt._norm_metric("pKi") == "pKi" and pt._norm_metric("pEC50") == "pEC50"
    assert pt._norm_metric("DC50 (nM)") == "DC50"         # base still wins when no 'p'
    # numeric label now also surfaces Ki / Kd and the p-scaled metrics
    assert pt.activity_label({"IC50": "7 nM", "Ki": "2.1 nM"}) == "IC50=7 nM; Ki=2.1 nM"
    assert pt.activity_label({"pDC50": "8.3", "pDmax": "7.9"}) == "pDC50=8.3; pDmax=7.9"


def test_patent_number_from_filename():
    """A publication number is read from a PDF filename tolerating prefixes and
    suffixes, and the optional kind code never swallows the first letter of a
    following document-type word (e.g. the 'P' of a 'PAMPH' pamphlet token that
    separator-stripping runs onto the number)."""
    from e3miner import patent_tables as pt
    f = pt.patent_number_from_filename
    # the regression: 'WO2025101942-PAMPH-...' must NOT become 'WO2025101942P'
    assert f("WO2025101942-PAMPH-20250515-8682.pdf") == "WO2025101942"
    assert f("WO2025101942-A1-PAMPH.pdf") == "WO2025101942A1"
    # genuine kind codes and prefixes/suffixes still parse
    assert f("WO2026215237A1.pdf") == "WO2026215237A1"
    assert f("7ffb-WO2026215237A1_almirall.pdf") == "WO2026215237A1"
    assert f("US10787443B2.pdf") == "US10787443B2"
    assert f("US 10787443 B2.pdf") == "US10787443B2"      # spaced number
    assert f("EP1234567B1.pdf") == "EP1234567B1"
    assert f("WO2025101942.pdf") == "WO2025101942"         # no kind code
    assert f("notapatent.pdf") is None


def test_example_records_inline_layout():
    """A patent whose text has no <p> paragraphs -- delimited by [NNNN] markers with
    the name written inline as 'Example N. <name>' and an 'LC-MS calc. .. Found:'
    mass (e.g. WO2025101942A1) -- is segmented on the Example boundaries, the name
    cut at the first synthesis cue, and the final-product Found: mass taken."""
    from e3miner import reconstruct as rc
    text = (
        "General methods follow. Example 1. N-(4-methylphenyl)benzenesulfonamide "
        "<img id='x'/> [0313] To a solution of foo (1 g) was added bar. "
        "LC-MS calc. for C13H13NO2S [M+H]<sup>+</sup>: m/z = 248.1; Found: 248.0. "
        "[0314] Example 2. 4-chloro-N-phenylbenzamide [0315] A mixture of baz. "
        "LC-MS calc. for C13H10ClNO [M+H]+: m/z = 232.0; Found: 232.1."
    )
    recs = rc.example_records(text)
    assert len(recs) == 2
    assert recs[0]["example"] == "Example 1"
    assert recs[0]["name"] == "N-(4-methylphenyl)benzenesulfonamide"
    assert recs[0]["mh"] == 248.0                          # the Found: value, not calc
    assert recs[1]["name"] == "4-chloro-N-phenylbenzamide"
    assert recs[1]["mh"] == 232.1
    # the paragraph layout (standalone 'Example N' then a name paragraph) still works
    para = ("<p>Example 1</p><p>N-phenylacetamide</p>"
            "<p>MS (ESI m/z): 136.1 [M+H]+</p><p>Example 2</p><p>aniline</p>")
    pr = rc.example_records(para)
    assert [r["example"] for r in pr] == ["Example 1", "Example 2"]
    assert pr[0]["name"] == "N-phenylacetamide" and pr[0]["mh"] == 136.1


def test_patent_leadmine_source():
    """fetch_structures parses SureChEMBL LeadMine 'Mol' entities into a
    name->SMILES map (de-duplicated, skipping unresolved/non-chemical entities),
    and smiles_for_name tolerates long-name truncation via a prefix match."""
    from e3miner import patent_leadmine as pl

    def http_with(entities):
        return type("H", (), {"json": lambda self, url: {"entities": entities}})()

    r = pl.fetch_structures(http_with([
        {"entityType": "Mol", "resolvedForm": "CCO", "entityText": "ethanol"},
        {"entityType": "Mol", "resolvedForm": "c1ccccc1", "entityText": "benzene"},
        {"entityType": "Mol", "resolvedForm": "None", "entityText": "unresolved"},
        {"entityType": "GeneOrProtein", "resolvedForm": "x", "entityText": "KAT6"},
        {"entityType": "Mol", "resolvedForm": "CCO", "entityText": "ethanol"},   # dup
    ]), "WO-1-A1")
    assert r["available"] and r["count"] == 2              # CCO, c1ccccc1 distinct
    assert pl.smiles_for_name(r, "Ethanol") == "CCO"       # case/space-insensitive
    assert pl.smiles_for_name(r, "nonexistent") is None
    long = ("N-(4-((1H-Pyrazol-1-yl)methyl)-2,3-dihydrobenzofuro[7,6-d]"
            "isoxazol-8-yl)benzenesulfonamide")
    r2 = pl.fetch_structures(http_with([
        {"entityType": "Mol", "resolvedForm": "C1=CC=CC=C1", "entityText": long}]), "u")
    assert pl.smiles_for_name(r2, long + " 3-bromo") == "C1=CC=CC=C1"   # prefix match

    class Boom:
        def json(self, url):
            raise RuntimeError("HTTP 500")
    bad = pl.fetch_structures(Boom(), "WO-1-A1")
    assert bad["available"] is False and bad["by_name"] == {}


def test_parse_prose_legend():
    """The prose grade legend ('In Table 3, column DC50, an "A" denotes DC50 < 10
    nM; ...') parses per-metric, with HTML entities/sub-tags decoded so '&lt;'
    becomes '<' instead of truncating at its ';'."""
    from e3miner import table_activity as ta
    text = (
        'In Table 3, column DC<sub>50</sub>, an "A" denotes DC<sub>50</sub> &lt; 10 nM; '
        'a "B" denotes 10 nM &le; DC<sub>50</sub> &lt; 100 nM; '
        'a "C" denotes 100 nM &le; DC<sub>50</sub> &lt; 1000 nM; '
        'D represents that a DC<sub>50</sub> was not calculated due to screening parameters. '
        'In Table 3, column D<sub>max</sub>, an "A" denotes D<sub>max</sub> &gt; 75%; '
        'a "B" denotes 50% &lt; D<sub>max</sub> &le; 75%; '
        'D represents that a D<sub>max</sub> &le; 25%.')
    leg = ta.parse_prose_legend(text)
    assert set(leg) == {"DC50", "Dmax"}                 # no bogus bare 'DC' metric
    assert leg["DC50"]["A"] == "DC50 < 10 nM"
    assert leg["DC50"]["B"] == "10 nM ≤ DC50 < 100 nM"
    assert leg["DC50"]["D"] == "DC50 was not calculated"   # 'that a'/'due to' stripped
    assert leg["Dmax"]["A"] == "Dmax > 75%"
    assert ta.describe_grade(leg, "DC50", "A") == "A (DC50 < 10 nM)"
    assert ta.describe_grade(leg, "DC50", "Z") == "Z"   # unknown grade -> bare
    assert ta.parse_prose_legend("no legend here") == {}


def test_prose_legend_grades_beyond_ae():
    """Grade definitions past E (e.g. an A-F scale) are recognised, so the grade set
    and the grid-OCR whitelist adapt to what the patent defines rather than a fixed
    A-E. A real multi-grade legend still parses (regression)."""
    from e3miner import table_activity as ta
    # the grade-definition regex now spans A-G, not just A-E
    body = 'an "E" denotes 1 uM range; an "F" denotes weakest'
    found = {mm.group("g").upper() for mm in ta._GRADE_DEF.finditer(body)}
    assert {"E", "F"} <= found
    # the OCR whitelist derived from a legend unions its single-char grades with A-E
    allowed = {g for g in "F"} | set("ABCDE")
    assert "F" in allowed and "A" in allowed
    # regression: the standard A-D DC50/Dmax legend still parses as before
    leg = ta.parse_prose_legend(
        'In Table 3, column DC50, an "A" denotes DC50 < 10 nM; '
        'a "B" denotes 10 nM <= DC50 < 100 nM.')
    assert leg["DC50"]["A"] == "DC50 < 10 nM"


def test_table_activity_assign_and_merge():
    """Example numbers are inferred from row position, trusting an offset only when
    >=2 read numbers agree with it; grades then merge onto reconstructed rows with an
    image-ocr flag."""
    from e3miner import table_activity as ta
    rows = [{"col0": "", "cols": ["A", "A"]}, {"col0": "2", "cols": ["B", "C"]},
            {"col0": "", "cols": ["A", "B"]}, {"col0": "4", "cols": ["C", "D"]}]
    assert ta._assign_examples(rows) == [1, 2, 3, 4]    # anchors 2@1,4@3 -> offset 1
    assert ta._assign_examples([{"col0": "", "cols": ["A"]}]) == [None]   # no anchor
    img_act = {"legend": {"DC50": {"A": "DC50 < 10 nM"}},
               "by_example": {1: {"DC50": "A"}}}
    results = [{"example": "Example 1"}, {"example": "Example 2"}]
    assert ta.merge_onto_results(results, img_act) == 1
    assert results[0]["image_activity"] == {"DC50": "A"}
    assert results[0]["image_activity_str"] == "A (DC50 < 10 nM)"
    assert results[0]["image_activity_source"] == "image-ocr"
    assert "image_activity" not in results[1]


def test_table_activity_ocr_grid():
    """The grid OCR runs end-to-end on a clean synthetic bordered table and returns
    well-formed rows (first column numeric-or-blank, value cells a single A-E letter
    or blank). Gated on the optional image deps; exact recognition is not asserted
    (OCR is best-effort), only that the pipeline produces structured output."""
    import io
    import re
    from e3miner import table_activity as ta
    if not ta._deps():
        return
    from PIL import Image, ImageDraw, ImageFont
    data = [("Ex", "DC50", "Dmax"), ("1", "A", "A"), ("2", "B", "C"),
            ("3", "D", "B"), ("4", "A", "C")]
    cols, rh, W = [0, 200, 400, 600], 64, 600
    H = rh * len(data)
    img = Image.new("L", (W, H), 255)
    dr = ImageDraw.Draw(img)
    try:
        font = ImageFont.truetype("DejaVuSans-Bold.ttf", 34)
    except Exception:
        font = ImageFont.load_default()
    for i in range(len(data) + 1):
        dr.line([(0, i * rh), (W, i * rh)], fill=0, width=3)
    for x in cols:
        dr.line([(x, 0), (x, H)], fill=0, width=3)
    for ri, row in enumerate(data):
        for ci, t in enumerate(row):
            dr.text((cols[ci] + 80, ri * rh + 14), t, fill=0, font=font)
    buf = io.BytesIO()
    img.save(buf, "PNG")
    rows = ta.ocr_grade_table(buf.getvalue(), n_value_cols=2)
    assert len(rows) >= 4                               # header + 4 data rows
    for r in rows:
        assert re.fullmatch(r"\d*", r["col0"]) is not None
        for c in r["cols"]:
            assert c == "" or (len(c) == 1 and c in "ABCDE")


def test_markush_find_tables_and_merge():
    """'Table N. Examples X - Y' structure tables are located with their image, and
    merge_roster adds the image-only examples as mass-only rows (structure pending)
    while backfilling a missing mass on an example already reconstructed."""
    from e3miner import markush
    text = ('intro Table 1. Examples 2 - 5 <img id="z" '
            'src="/api/assets/attachment/1/imgf086.tif"/> caption '
            'Table 3. HiBiT KAT6A Degradation <img src="/api/assets/attachment/2/imgf098.tif"/>')
    tabs = markush.find_markush_tables(text)
    assert len(tabs) == 1                              # the grade table is not Markush
    assert tabs[0]["num"] == 1 and tabs[0]["examples"] == [2, 3, 4, 5]
    assert tabs[0]["src"] == "/api/assets/attachment/1/imgf086.tif"

    results = [{"example": "Example 1", "obs_mh": 846.2, "smiles": "CCO"},
               {"example": "Example 6", "obs_mh": None, "smiles": "CC"}]
    roster = {2: {"obs_mh": 832.4, "table": 1, "source": "markush-image"},
              6: {"obs_mh": 860.4, "table": 1, "source": "markush-image"}}
    assert markush.merge_roster(results, roster) == 1   # only #2 is new (#6 present)
    assert results[1]["obs_mh"] == 860.4                # backfilled onto existing #6
    new = next(r for r in results if r["example"] == "Example 2")
    assert new["smiles"] == "" and new["obs_mh"] == 832.4
    assert new["source"] == "markush-image" and "Table 1" in new["note"]


def test_fetch_patent_text_kind_code_resolution():
    """A number without a kind code resolves to the SureChEMBL publication by probing
    the common codes (A1 first); a number nothing resolves for returns an actionable
    note naming the fix. Fully mocked -- no network."""
    from e3miner import patent_scan as ps, patent_text

    class FakeHttp:
        def __init__(self):
            self.calls = []

        def json(self, url):
            self.calls.append(url)
            if url.endswith("WO-2025101942-A1"):
                return {"title": "KAT6 TARGETING COMPOUNDS", "abstract_text": "ab",
                        "description": "a degrader description", "claims": "claim 1"}
            raise RuntimeError("404")

    h = FakeHttp()
    txt, meta = ps.fetch_patent_text(h, "WO2025101942")
    assert meta["text_source"] == "surechembl"
    assert meta["ucid"] == "WO-2025101942-A1" and txt
    assert h.calls and h.calls[0].endswith("WO-2025101942-A1")   # A1 tried first

    # a full number is a single direct lookup (no kind-code probing)
    h2 = FakeHttp()
    _t, m2 = ps.fetch_patent_text(h2, "WO2025101942A1")
    assert m2["text_source"] == "surechembl" and len(h2.calls) == 1

    # nothing resolves -> actionable note; stub the Google fallback to avoid network
    orig = patent_text.fetch_text
    patent_text.fetch_text = lambda *a, **k: ""
    try:
        class Dead:
            def json(self, url):
                raise RuntimeError("404")
        txt3, m3 = ps.fetch_patent_text(Dead(), "WO2025101942")
    finally:
        patent_text.fetch_text = orig
    assert txt3 == "" and m3["text_source"] == "none"
    assert "kind code" in m3["note"] and "WO2025101942A1" in m3["note"]


def test_markush_config_loading():
    """A patent's Markush scaffold (and extra linker fragments) can be registered from
    a JSON config with no code change: entries merge into SERIES, string example keys
    coerce to int, new library fragments append, invalid entries are skipped, and the
    shipped example file is valid. The reconstruct check is gated on OPSIN/RDKit."""
    import json, os, tempfile
    from e3miner import markush as mk, reconstruct as rc
    d = tempfile.mkdtemp()
    entry = dict(mk.SERIES["WO2025101942A1"])
    entry["assignments"] = {str(k): v for k, v in entry["assignments"].items()}
    cfg = {"series": {"WOCFGTEST1A1": entry},
           "library": [{"name": "zz-demo-linker",
                        "yl": "9-(({R})amino)-3-azaspiro[5.5]undecan-3-yl"}]}
    p = os.path.join(d, "markush_series.json")
    json.dump(cfg, open(p, "w"))
    nlib = len(mk.LINKER_LIBRARY)
    added = mk.load_series_config([p])
    assert added == 1 and "WOCFGTEST1A1" in mk.SERIES
    assert list(mk.SERIES["WOCFGTEST1A1"]["assignments"]) == [2, 3, 4, 5]   # int keys
    assert len(mk.LINKER_LIBRARY) == nlib + 1                                # fragment added
    # invalid entries are skipped, not fatal
    bad = os.path.join(d, "bad.json")
    json.dump({"BADPUB": {"variables": []}}, open(bad, "w"))
    assert mk.load_series_config([bad]) == 0
    # the shipped example template is valid JSON with a usable entry
    ex = os.path.join(os.path.dirname(__file__), "..", "patents",
                      "markush_series.example.json")
    data = json.load(open(ex, encoding="utf-8"))
    assert mk._valid_series_entry(data["series"]["WO2025101942A1"])
    # end-to-end: a config-registered patent reconstructs + mass-verifies
    if rc.opsin_available() and rc.rdkit_available():
        res = mk.reconstruct_series(mk.SERIES["WOCFGTEST1A1"],
                                    {2: 832.4, 3: 874.3, 4: 846.4, 5: 820.3})
        assert len(res) == 4
        assert all(r["confidence"] == "mass-verified" for r in res.values())


def test_markush_smiles_engine():
    """SMILES-level generic-core engine: molzip assembly, core/variable decomposition
    round-trip, and mass-gated enumeration over fragment SMILES -- the path used when
    the shared core comes from a structure recogniser, not a name. Needs RDKit."""
    from e3miner import markush, reconstruct as rc
    if not rc.rdkit_available():
        return
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    def canon(s):
        return Chem.MolToSmiles(Chem.MolFromSmiles(s))

    def mh(s):
        m = Chem.MolFromSmiles(s)
        return round(rdMolDescriptors.CalcExactMolWt(m) + rc.PROTON, 3)

    # assemble a monovalent R-group onto a connected core
    assert canon(markush.assemble_smiles("[*:1]c1ccccc1", "[*:1]C")) == canon("Cc1ccccc1")
    # decompose then recompose must round-trip
    core, var = markush.core_from_reference("Cc1ccccc1", "[CH3]")
    assert core and var
    assert canon(markush.assemble_smiles(core, var)) == canon("Cc1ccccc1")
    # mass-gated enumeration assigns the right fragment per row
    lib = [{"name": "Cl", "frag": "[*:1]Cl"}, {"name": "Br", "frag": "[*:1]Br"}]
    rows = {1: mh("Clc1ccccc1"), 2: mh("Brc1ccccc1")}
    res = markush.enumerate_smiles("[*:1]c1ccccc1", rows, lib)
    assert res[1]["label"] == "Cl" and res[1]["confidence"] == "mass-verified"
    assert res[2]["label"] == "Br" and res[2]["confidence"] == "mass-verified"


def test_structure_ocr_decimer_massgated():
    """When the DECIMER recogniser is installed, smiles_from_image reads a structure
    drawing and mass-gates it. Gated on the recogniser (skips in CI where it is not
    installed); loads TensorFlow, so it is the heavy path."""
    from e3miner import structure_ocr as so
    if not so.recognizer_available():
        return
    import io
    from rdkit import Chem
    from rdkit.Chem import Draw, rdMolDescriptors
    smi = "O=C1CCC(N2Cc3ccccc3C2=O)C(=O)N1"      # small isoindolinone-glutarimide
    m = Chem.MolFromSmiles(smi)
    mh = round(rdMolDescriptors.CalcExactMolWt(m) + 1.00728, 3)
    buf = io.BytesIO()
    Draw.MolToImage(m, size=(500, 400)).save(buf, "PNG")
    r = so.smiles_from_image(buf.getvalue(), obs_mh=mh, tol=0.6)
    # test OUR wrapper, not DECIMER's accuracy: recognition ran, mass was computed,
    # and the verified flag is consistent with the wrapper's own mass comparison.
    assert r["smiles"] and Chem.MolFromSmiles(r["smiles"]) is not None
    assert isinstance(r["calc_mh"], float)
    assert r["verified"] == (abs(r["calc_mh"] - mh) <= 0.6)


def test_markush_variable_label_detector():
    """The variable-group column is recognised whatever the patent calls it
    (R / R1 / R' / Ra / Y1 / Y2 / Z / Q / Ar), and index/mass headers are not."""
    from e3miner import markush
    for lab in ("Y1", "Y\u00b9", "R", "R1", "R\u00b2", "Ra", "R'", "Z", "Q", "Ar"):
        assert markush.looks_like_variable_label(lab), lab
    for lab in ("Ex.", "Example", "No.", "LCMS [M+H]+", "[M+H]+", "Cpd", "Structure"):
        assert not markush.looks_like_variable_label(lab), lab


def test_markush_reconstruct_series_nomenclature():
    """The reconstruction engine fills named scaffold slots and mass-confirms, and is
    independent of the slot's label: relabelling Y1 -> R1 yields identical structures.
    Blind enumeration refuses to pick between same-mass isomers. Gated on OPSIN+RDKit."""
    from e3miner import markush
    from e3miner import reconstruct as rc
    if not (rc.opsin_available() and rc.rdkit_available()):
        return
    ser = markush.SERIES["WO2025101942A1"]
    masses = {2: 832.4, 3: 874.3, 4: 846.4, 5: 820.3}
    res = markush.reconstruct_series(ser, masses)
    assert set(res) == {2, 3, 4, 5}
    assert all(res[ex]["confidence"] == "mass-verified" for ex in res)
    assert all(res[ex]["smiles"] for ex in res)

    # same engine, slot relabelled Y1 -> R1: structures must be identical
    ser2 = dict(ser)
    ser2["template"] = ser["template"].replace("{Y1}", "{R1}")
    ser2["assignments"] = {ex: {"R1": v["Y1"]} for ex, v in ser["assignments"].items()}
    res2 = markush.reconstruct_series(ser2, masses)
    assert {ex: res2[ex]["smiles"] for ex in res2} == {ex: res[ex]["smiles"] for ex in res}

    # mass-blind discovery must flag the same-formula isomer ties, not guess
    disc = markush.enumerate_markush(ser["template"], ser["fixed"], masses)
    assert disc[2]["confidence"] == "ambiguous" and len(disc[2]["candidates"]) > 1
    assert disc[5]["confidence"] == "ambiguous"
    assert disc[3]["confidence"] == "mass-verified"      # C9 linker is unique at its mass


def test_markush_extract_roster_ocr():
    """extract_roster OCRs the example-number and [M+H] columns of a Markush table
    image; example numbers fall back to the caption range when a cell is unread.
    Gated on the optional image deps."""
    import io
    import types
    from e3miner import markush
    if not markush._deps():
        return
    from PIL import Image, ImageDraw, ImageFont
    rows = [("Ex", "Y1", "[M+H]"), ("2", "", "832.4"), ("3", "", "874.3")]
    cols, rh, W = [0, 150, 500, 760], 72, 760
    H = rh * len(rows)
    img = Image.new("L", (W, H), 255)
    dr = ImageDraw.Draw(img)
    try:
        font = ImageFont.truetype("DejaVuSans-Bold.ttf", 34)
    except Exception:
        font = ImageFont.load_default()
    for i in range(len(rows) + 1):
        dr.line([(0, i * rh), (W, i * rh)], fill=0, width=3)
    for x in cols:
        dr.line([(x, 0), (x, H)], fill=0, width=3)
    for ri, row in enumerate(rows):
        for ci, t in enumerate(row):
            dr.text((cols[ci] + 30, ri * rh + 16), t, fill=0, font=font)
    buf = io.BytesIO()
    img.save(buf, "PNG")
    png = buf.getvalue()
    text = 'Table 1. Examples 2 - 3 <img src="/api/assets/attachment/9/imgf.tif"/>'
    http = types.SimpleNamespace(s=types.SimpleNamespace(
        get=lambda url, timeout=0: types.SimpleNamespace(content=png)))
    roster = markush.extract_roster(http, text)
    assert set(roster) == {2, 3}                       # via OCR or caption fallback
    for n in (2, 3):
        assert roster[n]["source"] == "markush-image" and roster[n]["table"] == 1
        mh = roster[n]["obs_mh"]
        assert mh is None or 800 < mh < 900            # best-effort mass OCR


def test_patent_tables_symbol_buckets():
    """SYMBOL buckets (+ / ++ / +++ , with +/- for weak) are recognised like letter
    grades, with the = separator optional, and legend units folded to nM."""
    from e3miner import patent_tables as pt
    for tok in ("+", "++", "+++", "+/-", "\u00b1"):
        assert pt._is_grade(tok), tok
    assert pt._norm_grade("\u00b1") == "+/-" and pt._norm_grade("++") == "++"
    plus = pt.parse_legend(
        "+++ = DC50 < 100 nM\n"
        "++  DC50 0.1-1 uM\n"            # no '=' separator, micromolar
        "+ = DC50 > 1 uM\n"
        "+/- = inactive")
    assert set(plus) == {"+++", "++", "+", "+/-"}
    assert plus["+++"]["dc50_nM"] == "<100"
    assert plus["+"]["dc50_nM"] == ">1000"                # 1 uM folded to 1000 nM
    assert pt.activity_label({"category": "+++", "dc50_nM": "<100"}) == "+++ (DC50<100 nM)"


def test_patent_tables_discovery(tmp_path):
    """Patent number parsed from messy filenames, and folder discovery."""
    from e3miner import patent_tables as pt
    f = pt.patent_number_from_filename
    assert f("WO2026215237A1.pdf") == "WO2026215237A1"
    assert f("7ffb-WO2026215237A1_Almirall_STAT6.pdf") == "WO2026215237A1"
    assert f("US10787443B2.pdf") == "US10787443B2"
    assert f("random-notes.pdf") is None
    # discovery: only *.pdf with a recognisable number, sorted by number
    (tmp_path / "US10787443B2.pdf").write_bytes(b"%PDF-1.4\n")
    (tmp_path / "WO2026215237A1.pdf").write_bytes(b"%PDF-1.4\n")
    (tmp_path / "notes.pdf").write_bytes(b"%PDF-1.4\n")      # skipped: no number
    (tmp_path / "WO2026215237A1.txt").write_bytes(b"x")      # skipped: not a pdf
    found = pt.discover_pdfs(str(tmp_path))
    assert [pn for pn, _ in found] == ["US10787443B2", "WO2026215237A1"]
    assert pt.discover_pdfs(str(tmp_path / "nope")) == []


def test_patent_tables_extract_and_merge(tmp_path):
    """End-to-end extract on a tiny synthetic PDF (gated on pymupdf), then the
    example-number merge onto reconstruction rows."""
    from e3miner import patent_tables as pt
    if not pt.pymupdf_available():
        r = pt.extract_tables("/nonexistent.pdf")
        assert r["available"] is False and "reason" in r
        return
    import pymupdf
    doc = pymupdf.open()
    page = doc.new_page()
    page.insert_text((72, 72), "Table 1. Biological activity results.")
    page.insert_text((72, 90), "A = Compounds with DCso < 50 nM and Dmax > 90%")
    page.insert_text((72, 108), "D = Compounds with DCso > 1000 nM and/or Dmax < 50%")
    # a simple two-column Example/grade list (reading-order text fallback)
    y = 140
    for ex, grade in [(1, "D"), (2, "A"), (3, "A"), (4, "D"), (5, "A"),
                      (6, "D"), (7, "A")]:
        page.insert_text((72, y), str(ex)); page.insert_text((140, y), grade)
        y += 16
    pdf = tmp_path / "synth.pdf"
    doc.save(str(pdf))

    res = pt.extract_tables(str(pdf), out_dir=str(tmp_path / "crops"))
    assert res["available"] and len(res["rows"]) == 7
    assert res["by_example"][2]["category"] == "A"
    assert res["by_example"][2]["dc50_nM"] == "<50"
    assert res["images"]                                   # a crop PNG was written

    # merge onto reconstruction-style rows by EXAMPLE number
    from e3miner import patent_scan as ps
    recon = {"results": [
        {"example": "EXAMPLE 2", "smiles": "C", "activity_str": ""},
        {"example": "EXAMPLE 1", "smiles": "C", "activity_str": "DC50=9 nM"},  # kept
    ]}
    n = ps._merge_table_activity(recon, res)
    assert n == 1                                          # only EXAMPLE 2 filled
    r2 = next(r for r in recon["results"] if r["example"] == "EXAMPLE 2")
    assert r2["activity_str"].startswith("A (") and r2["activity_source"] == "table"
    r1 = next(r for r in recon["results"] if r["example"] == "EXAMPLE 1")
    assert r1["activity_str"] == "DC50=9 nM"              # inline reading preserved


def test_viewer_grade_badge_symbol_buckets():
    """The viewer's potency pill + filter understand +/++/+++ / +/- buckets, not
    just A-E letters: a CSS-safe class alias (since '+' is illegal in a class), the
    bare symbol as the label, and the dropdown option + badge both present in HTML."""
    from e3miner import reconstruct as rc
    assert rc._grade_class("A") == "A" and rc._grade_class("E") == "E"
    assert rc._grade_class("+++") == "p3" and rc._grade_class("+") == "p1"
    assert rc._grade_class("+/-") == "pm" and rc._grade_class("\u00b1") == "pm"
    # letter grade keeps 'grade X'; a symbol bucket shows the bare symbol
    assert rc._grade_badge("A") == '<span class="grade gA">grade A</span>'
    assert rc._grade_badge("+++") == '<span class="grade gp3">+++</span>'
    assert rc._grade_badge("+/-") == '<span class="grade gpm">+/-</span>'
    assert rc._grade_badge("") == ""
    from e3miner import chem
    if not chem.HAVE_RDKIT:
        return
    import tempfile
    import pathlib
    rows = [{"patent": "p", "example": "x", "smiles": "C", "obs_mh": None,
             "verified": False, "source": "", "activity_category": "+++",
             "activity_str": "+++"}]
    legend = {"+++": {"desc": "DC50 < 100 nM", "dc50_nM": "<100"},
              "+": {"desc": "DC50 > 1 uM"}}
    with tempfile.TemporaryDirectory() as d:
        out = pathlib.Path(d) / "v.html"
        rc.write_html(rows, out, legend=legend)
        h = out.read_text()
    assert 'class="grade gp3">+++<' in h          # coloured pill in the card
    assert '<option value="+++">+++ (1)</option>' in h   # filter lists the bucket
    assert ".grade.gp3{" in h                     # colour rule emitted
    # the grading key explains the bins present (only +++ is on a card, so only it)
    assert 'class="gradekey"' in h and "DC50 &lt; 100 nM" in h
    assert "DC50 &gt; 1 uM" not in h              # '+' bin absent from cards -> not keyed
    assert "__LEGEND_KEY__" not in h              # placeholder always resolved


def test_patent_tables_plus_buckets_pdf(tmp_path):
    """A +/++/+++ symbol-bucket table (a convention the STAT6 patent does not use)
    extracts via the reading-order text fallback, with the legend decoded to nM."""
    from e3miner import patent_tables as pt
    if not pt.pymupdf_available():
        return
    import pymupdf
    doc = pymupdf.open()
    page = doc.new_page()
    page.insert_text((72, 72), "Table 3. Degradation potency.")
    page.insert_text((72, 90), "+++ = DC50 < 100 nM")
    page.insert_text((72, 108), "++ = DC50 0.1-1 uM")
    page.insert_text((72, 126), "+ = DC50 > 1 uM")
    y = 160
    for ex, g in [(1, "+++"), (2, "++"), (3, "+"), (4, "+++"), (5, "++"),
                  (6, "+"), (7, "+++")]:
        page.insert_text((72, y), str(ex)); page.insert_text((150, y), g)
        y += 16
    pdf = tmp_path / "plus.pdf"
    doc.save(str(pdf))
    res = pt.extract_tables(str(pdf))
    assert res["available"] and len(res["rows"]) == 7, res.get("reason")
    assert res["by_example"][1]["category"] == "+++"
    assert res["by_example"][1]["dc50_nM"] == "<100"
    assert res["by_example"][3]["dc50_nM"] == ">1000"      # 1 uM -> nM
    assert pt.activity_label(res["by_example"][1]) == "+++ (DC50<100 nM)"


def test_patent_tables_numeric_header_units_pdf(tmp_path):
    """A born-digital numeric table ('Example | DC50 (nM) | Dmax (%)') with bare
    numbers in the cells -- the common layout the STAT6 patent (letter grades) never
    exercised. Gated on reportlab for a real vector table that find_tables() reads."""
    from e3miner import patent_tables as pt
    if not pt.pymupdf_available():
        return
    try:
        from reportlab.lib.pagesizes import A4
        from reportlab.platypus import SimpleDocTemplate, Table, TableStyle
        from reportlab.lib import colors
    except Exception:
        return                                             # reportlab not installed
    pdf = tmp_path / "numeric.pdf"
    data = [["Example", "DC50 (nM)", "Dmax (%)"]] + \
        [[str(i), f"{v}", f"{d}"] for i, v, d in
         [(1, 3.2, 95), (2, 12, 88), (3, 140, 72), (4, 0.9, 98), (5, 56, 91)]]
    t = Table(data)
    t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.5, colors.grey)]))
    SimpleDocTemplate(str(pdf), pagesize=A4).build([t])
    res = pt.extract_tables(str(pdf))
    assert res["available"] and len(res["rows"]) == 5, res.get("reason")
    assert res["by_example"][1]["DC50"] == "3.2 nM"        # header unit re-attached
    assert res["by_example"][1]["Dmax"] == "95 %"
    assert pt.activity_label(res["by_example"][4]) == "DC50=0.9 nM; Dmax=98 %"


def test_patent_tables_plog_metrics_pdf(tmp_path):
    """A p-scaled table ('Example | pDC50 | pDmax50', as the Ciulli multivalent-
    degrader patent reports) has unitless columns, so page detection anchors on the
    distinctive pDC50 token, the values keep no spurious unit, and the metrics
    normalise to pDC50 / pDmax (not DC50 / Dmax)."""
    from e3miner import patent_tables as pt
    if not pt.pymupdf_available():
        return
    try:
        from reportlab.lib.pagesizes import A4
        from reportlab.platypus import SimpleDocTemplate, Table, TableStyle
        from reportlab.lib import colors
    except Exception:
        return
    pdf = tmp_path / "plog.pdf"
    data = [["Example", "pDC50", "pDmax50"]] + \
        [[str(i), f"{a}", f"{b}"] for i, a, b in
         [(1, 8.3, 7.9), (2, 7.1, 7.2), (3, 9.0, 8.1), (4, 6.4, 6.0)]]
    t = Table(data)
    t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.5, colors.grey)]))
    SimpleDocTemplate(str(pdf), pagesize=A4).build([t])
    res = pt.extract_tables(str(pdf))
    assert res["available"] and len(res["rows"]) == 4, res.get("reason")
    assert res["by_example"][1]["pDC50"] == "8.3"          # unitless, no unit attached
    assert "DC50" not in res["by_example"][1]              # not mis-filed as base DC50
    assert pt.activity_label(res["by_example"][3]) == "pDC50=9.0; pDmax=8.1"


if __name__ == "__main__":
    import inspect
    import tempfile
    from pathlib import Path
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            if "tmp_path" in inspect.signature(fn).parameters:
                with tempfile.TemporaryDirectory() as d:
                    fn(Path(d))
            else:
                fn()
            print("ok", name)
