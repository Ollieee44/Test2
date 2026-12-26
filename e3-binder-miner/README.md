# e3-binder-miner

Mines patents, journal articles, preprints, conference abstracts and posters,
structures, bioactivity databases, clinical trials and press releases for
**binders of E3 ubiquitin ligases**: small-molecule ligands, PROTAC/degrader
handles, molecular glues, covalent recruiters and fragments. It covers TRIM21,
NEDD4, VHL, CRBN, DCAF16, KEAP1, RNF114, FEM1B, KLHDC2 and ~60 more, plus any
ligase you name. The output is a de-duplicated, relevance-ranked list of **links
to every source**.

## Quick start

```bash
cd e3-binder-miner
pip install -r requirements.txt          # requests (+ beautifulsoup4, rdkit: optional)
python -m e3miner -l TRIM21 -l NEDD4 -l VHL
open runs/<date>_TRIM21-NEDD4-VHL/report.html
```

Every run writes four files:

| file | what |
|---|---|
| `report.html` | Self-contained, filterable and sortable table (ligase, source type, miner, min score, free text), with a per-source coverage table and one-click "browse" links that reproduce each search on Europe PMC, PubMed, Google Patents, Google Scholar, PDB and ChEMBL. Exports a filtered CSV. |
| `links.md` | Every link grouped by ligase, then by source type. |
| `results.csv` | One row per unique source: title, URL, DOI/PMID/patent number, date, venue/assignee, score, which miners found it, and extra links (PDF, full text, ChEMBL report card ...). |
| `results.json` | The same, plus the run metadata and coverage log. |

## What gets searched

| miner | covers | notes |
|---|---|---|
| `europepmc` | MEDLINE + PMC full text, **preprints** (bioRxiv, medRxiv, ChemRxiv, Research Square), **patents** (EPO/WIPO), meeting abstracts | cursor-paged, up to `--max` |
| `pubmed` | PubMed / MEDLINE | `NCBI_API_KEY` optional |
| `openalex` | ~250M works, incl. **conference abstracts** (e.g. AACR/ACS supplements), theses, book chapters | no key needed for ≤10k results/ligase; `OPENALEX_API_KEY` optional |
| `semanticscholar` | Semantic Scholar bulk search | `S2_API_KEY` recommended (otherwise rate limited) |
| `google_patents` | **Worldwide patents** (US, EP, WO, CN, JP, KR, AU ...) | ligase named in **claims** + binder/degrader term; PDF link included |
| `chembl` | Every paper/patent with **measured activity** against the ligase, its complexes or ternary (PPI) targets | compound + activity counts per document |
| `bindingdb` | Curated **affinities** (Ki/Kd/IC50) grouped by source | best affinity + example SMILES |
| `pdb` | RCSB **structures** of the ligase with a bound small molecule (ions/additives ignored) | with ligand IDs and citation link |
| `zenodo` | **Posters**, slide decks, datasets | |
| `figshare` | **Posters**, presentations, journal supplementary data (ACS, RSC, T&F ...) | title-filtered (figshare ignores boolean queries) |
| `clinicaltrials` | ClinicalTrials.gov trials naming the ligase with degrader/glue terms | |
| `news` | **Press releases & news**: PR Newswire search, Google News RSS, Bing News RSS | |

Search logic per ligase: *(any ligase synonym)* AND *(ligand OR binder OR inhibitor OR PROTAC OR degrader OR "molecular glue" OR "small molecule" OR recruiter OR handle)*,
in title/abstract (or claims for patents). Add `--extended-terms` to also use
covalent, fragment, DEL, chemical probe, peptide, co-crystal and similar terms. Use `--broad` to search
full text: more recall and more noise.

Each hit gets a 0–10 **relevance score**. It goes up when the ligase is named in
the title, with binder/degrader vocabulary, for structured (PDB/ChEMBL/BindingDB)
evidence, and when several independent sources found the same item. The HTML
report hides results below 3 by default; move the slider to see everything.

## Run it on GitHub (no install)

The workflow `.github/workflows/e3-binder-miner.yml` runs the miner on GitHub Actions:

1. Open the repository's **Actions** tab, then **E3 binder miner**, then **Run workflow**.
2. Enter ligases (e.g. `TRIM21 NEDD4 VHL`, or `all`), plus any options: sources,
   earliest year, max results, extra synonyms, broad / extended terms.
3. When the run finishes, its page shows a summary with the top 15 links per ligase.
   Download the **e3-binder-results** artifact (kept 90 days) for `report.html`,
   `links.md`, `results.csv` and `results.json`.
   Tick *commit_results* to also save them in the repository under `e3-binder-miner/runs/`.

Optional API keys go under *Settings → Secrets and variables → Actions*:
`NCBI_API_KEY`, `S2_API_KEY`, `OPENALEX_API_KEY`. Uncomment the `schedule:`
block in the workflow for an automatic weekly refresh. The HTTP cache carries
over between runs, so repeat searches are quick.

## Sample output

`sample_output/TRIM21_NEDD4_VHL/` holds a full run from 2026-12-15 (all 12 miners, `--max 500`): 7,053 raw hits became 5,009 unique sources, 1,205 of them scoring ≥6. Open `report.html` in a browser.

## Is the ligase the *target*, or just a *handle*?

A big source of noise, especially for VHL and CRBN: most hits that mention them
are PROTACs that merely *use* the ligase as a recruiting handle to degrade some
other protein, or patents that name it only in a boilerplate list of E3 ligases
("the E3 ligase binding moiety may be selected from VHL, cereblon, MDM2, TRIM21,
NEDD4 ..."). Neither is a binder *of* the ligase.

Every document is therefore tagged with the ligase's **role**:

| role | meaning | default |
|---|---|---|
| `target` | the ligase itself is bound / inhibited / co-crystallised, or a ligand/glue *for it* is being discovered | shown |
| `unclear` | not enough signal either way | shown |
| `handle` (shown as **recruiter**) | the ligase is used to degrade another named target — i.e. the document discloses *this E3's recruiter warhead* embedded in a degrader (a VHL-based PROTAC of BRD4) | shown, ranked below targets |
| `list` | the ligase is named only in a generic enumeration of E3 ligases, not exemplified | **hidden** |

The classifier is a transparent keyword heuristic over title + abstract/snippet
(see `e3miner/role.py`); each tag carries a one-line reason (hover the chip, or
the `role_reason` column in the CSV). Structured sources (ChEMBL, BindingDB, PDB)
are always `target` — they only list a document when something was measured or
solved against the ligase.

**Recruiters are shown, not hidden.** A degrader against another protein still
carries this E3's recruiter warhead, which is exactly the chemistry an E3-binder
hunter wants — so the default report view shows `target` + `unclear` + `handle`
(tagged **recruiter &lt;E3&gt;**) and hides only the boilerplate `list`. The report's
**role** dropdown (*Targets + recruiters* · *Targets only* · *Hide recruiters &
boilerplate* · *Show all* · *Recruiters only* · *Boilerplate list only*) and the
`--role` flag control it:

```bash
python -m e3miner -l VHL                      # targets + recruiters shown, boilerplate list hidden
python -m e3miner -l VHL --role target        # write only target-role hits
python -m e3miner -l VHL --role not-handle    # drop handle+list, keep target+unclear
```

Because it is a heuristic, it is tuned to be cautious: genuinely ambiguous
papers stay `unclear` (and visible) rather than being wrongly dropped.

## Compound-level triage (SMILES + properties)

For every compound you also get, beyond the properties below:

- **Assay type** — whether the affinity comes from a direct *binding* assay
  (Kd/Ki, SPR/FP/ITC/TR-FRET) or a *functional*/cell-based readout. An IC50 from
  a functional assay is not a direct binding constant, so this matters; hover the
  Assay chip in the report for the full assay description.
- **Class** — a modality flag distinguishing a conventional **ligand / binder**
  of the E3 from a **PROTAC / bifunctional** degrader (which merely uses the E3 as
  a handle), a **fragment**, or a possible **molecular glue**. This is the
  compound-level version of the target-vs-handle logic: a big two-headed degrader
  is flagged so you can separate genuine E3 ligands from PROTACs that happen to
  bind the E3 through a known recruiter. Where RDKit recognises a known recruiter
  warhead (an IMiD/cereblon or VHL hydroxyproline substructure) it is noted.
- **Recruiter** — the E3 whose recruiter warhead the molecule *contains*
  (`VHL`, `CRBN`, …), detected by substructure. Filter on it to pull out
  warhead-bearing chemistry.
- **Measured vs** — for cross-target warhead hits (below), the protein (POI) the
  activity was actually measured against.

The report's Compounds tab has dropdown filters for class, assay and recruiter,
plus min–max range filters on every property column, so you can, e.g., show only
`ligand / binder` compounds measured in a `binding` assay, or every VHL-warhead
molecule with HBD ≤ 1.

### Recruiter warheads: reference anchors + cross-target capture

Because an E3 recruiter warhead is useful chemistry *wherever* it appears, two
extra streams feed the compound table:

- **Curated reference anchors** — the canonical recruiters (VH032, VH298,
  thalidomide, lenalidomide, pomalidomide, LCL161, nutlin-3, milademetan), with
  ChEMBL-sourced SMILES, are always present for whichever E3 you search (rows
  marked ★, `source=reference`, class *recruiter warhead*), so the known warhead
  set and its properties are one filter away.
- **Cross-target warhead compounds** — a ChEMBL *substructure* search for each
  E3's warhead surfaces degraders that carry it but were measured against **some
  other target** (a VHL PROTAC tested against the estrogen receptor, BRD4, …).
  The target-keyed pull never sees these, yet they are exactly the warhead
  chemistry a binder hunter wants. Each hit has real activity data
  (binding / functional / ADME), is tagged with its recruiter and the **Measured
  vs** target, and the 25 strongest per E3 are kept (`source=chembl-warhead`).
  Note the dual limitation: structures with *structured activity data* only exist
  once a compound is curated into ChEMBL, so a brand-new patent's PROTACs appear
  here only after curation (there is no public API that returns a fresh patent's
  compounds *with* assay data).


Alongside the document links, each run extracts the **individual binders** with a
known structure and builds a second, property-filterable table. Sources:
**ChEMBL** (measured Ki/Kd/IC50/EC50 with canonical SMILES) and **BindingDB**
(measured affinities). Compounds are de-duplicated by InChIKey across sources,
keeping the strongest measured affinity and merging the source links.

For every compound you get its **SMILES**, strongest **affinity**, and computed
properties: MW, cLogP, HBD, HBA, TPSA, rotatable bonds, aromatic rings, heavy
atoms, Fsp3, QED and Lipinski Ro5 violations — plus coarse **triage flags**:

| flag | meaning |
|---|---|
| `Lipinski Ro5` | passes all four of MW ≤ 500, cLogP ≤ 5, HBD ≤ 5, HBA ≤ 10 |
| `Veber` | rotatable bonds ≤ 10 and TPSA ≤ 140 |
| `fragment (Ro3)` | rule-of-3: MW ≤ 300, cLogP ≤ 3, HBD/HBA/RotB ≤ 3 |
| `bRo5` | beyond rule of 5 (MW 500–1000) — typical degrader / glue space |
| `large/PROTAC-like` | MW > 1000 |
| `high QED` | QED ≥ 0.67 |

The flags are developability buckets, not pass/fail: degrader warheads and
molecular glues often sit beyond the rule of 5 by design.

Properties are computed with **RDKit** when it is installed (uniform, from the
structure); without it they fall back to ChEMBL's own precomputed values and
some fields are left blank. RDKit is in `requirements.txt` (optional) and
installs as a plain wheel. The results land in `compounds.csv` / `compounds.json`
and in the **Compounds & properties** tab of `report.html`, where you can filter
by ligase, triage flag, maximum affinity, MW and cLogP ranges, minimum QED, and
a SMILES / InChIKey / ChEMBL-id substring, then sort by any column and export the
filtered set. Skip this step with `--no-compounds`.

## Usage

```bash
python -m e3miner --list                                  # ligase catalogue + miners
python -m e3miner -l all --since 2018 --max 300           # whole catalogue
python -m e3miner -l TRIM21 --sources google_patents,europepmc --broad
python -m e3miner -l KLHDC2 --extended-terms --min-score 4
python -m e3miner -l RNF213 --term mysterin --term RNF213 # any ligase not in the catalogue
```

| option | default | |
|---|---|---|
| `-l/--ligase` | | key, gene or synonym (repeatable), or `all` |
| `--term` | | extra synonym(s) for a single ligase |
| `--sources` | `default` | comma list, `default` or `all` |
| `--since YEAR` | none | earliest publication / priority year |
| `--max N` | 500 | results per source per ligase |
| `--broad` | off | full-text instead of title/abstract/claims |
| `--extended-terms` | off | wider binder vocabulary |
| `--min-score` | 0 | drop low-relevance hits from the outputs |
| `--no-compounds` | off | skip SMILES / property extraction |
| `--role` | any | `target` / `not-handle` to filter out handle & boilerplate-list hits |
| `--cache DIR` | `~/.cache/e3miner` | HTTP cache (7 days); re-runs are fast |

Ligases and synonyms live in `e3miner/ligases.py`. Ambiguous names are
written in a disambiguated form (e.g. `"CHIP E3"`, `"ITCH ubiquitin"`).

## Adding a source

Create `e3miner/sources/<name>.py` with `NAME`, `DESCRIPTION`, `DEFAULT` and
`search(http, ligase, cfg)` that yields `Record`s, then add it to `ALL` in
`e3miner/sources/__init__.py`. The shared `Http` client handles throttling,
retries and caching.

## Scan a specific patent for its E3 warhead

`python -m e3miner.patent_scan` answers the inverse question to the miner: given
one or more **patent publication numbers**, which E3-ligase recruiter warhead(s)
does each one actually disclose? This is the step that confirms a degrader patent
which never names the ligase in a searchable field — its title, abstract and
claims are about the *target*, and the VHL/CRBN warhead lives only in the
description and examples.

```bash
python -m e3miner.patent_scan WO2026215237A1                 # the Almirall STAT6 degrader
python -m e3miner.patent_scan WO2026215237A1 US10787443B2    # several at once
python -m e3miner.patent_scan WO2026215237A1 -o runs/scan    # also write patents.json + summary.md
```

```
⚠ WO2026215237A1   warhead E3: CRBN/VHL   [surechembl, 2959991 chars]  HETEROCYCLIC DERIVATIVE AND USE THEREOF
       - CRBN: glutarimide / 2,6-dioxopiperidine (primary)
       - VHL:  hydroxyproline / 4-hydroxypyrrolidine core (primary)
⚠ WO2025179036A1   warhead E3: KLHDC2     [surechembl, 29954 chars]  1,2,3-TRIAZOLE BINDING COMPOUNDS FOR KLHDC2 ...
       - KLHDC2: KLHDC2 ligase named (primary)
       - KLHDC2: diglycine C-degron mimetic (corroborating) (corroborating)
```

**How it works.** It fetches the patent's *full text* — primarily from SureChEMBL's
`get_patent` API (the complete description, where the warhead sits), falling back
to the Google Patents page — then runs the OCR/obfuscation-tolerant warhead
name-fragment scanner (`warhead_scan`). A warhead is a conserved pharmacophore
that leaves a short, conserved name fragment (`hydroxypyrrolidin`,
`dioxopiperidin`, `isoindolin`, …), and short fragments survive the character-level
garbling that defeats whole-name reconstruction. No structure reconstruction and no
RDKit are needed, so it is cheap and deterministic.

For the **emerging E3s** (KLHDC2, DCAF1, DCAF15, DCAF16, RNF114) there is usually
no single conserved warhead fragment — their recruiters are structurally diverse —
so those are matched by the *named ligase* and *named recruiter ligands* instead,
on a second, digit-preserving text stream. That stream is what keeps `DCAF1`,
`DCAF15` and `DCAF16` distinct (and `KLHDC2` apart from KLHDC3/10): the main
fragment scanner strips digits so that OCR noise like `piperidiiie 2 ,6 dione`
still matches, which would otherwise collapse every `DCAF*` to one token. Named
ligand codes such as `OICR-8268`, `AMPTX-1` and `E7820` survive the
digit-preserving stream but not the fragment one.

Every hit is a **flag for manual verification**, not a structural verdict — the
scanner is deliberately tuned not to miss an important VHL/CRBN patent, so it
tolerates some false positives. A *primary* signature (the E3-contact core, the
named ligase, or a named ligand) is strong on its own; a *corroborating* one only
supports it (e.g. the KLHDC2 diglycine C-degron motif, which also occurs in
ordinary biochemistry prose, needs the named-ligase hit to raise a flag). It
covers VHL, CRBN, MDM2, IAP, KLHDC2, DCAF1, DCAF15, DCAF16 and RNF114 today;
absence of a flag means none of those name-signatures were found, not that the
patent is warhead-free.

Run it on GitHub with no install: Actions tab → **Patent warhead scan** → *Run
workflow*, type the patent numbers, and read the table in the run summary (or
download the `patent-warhead-scan` artifact).

### Reconstruct the example structures (`--reconstruct`)

The scan above only *flags* which warhead a patent names. `--reconstruct` goes a
step further and rebuilds the actual EXAMPLE **structures** from their (obfuscated)
names, then **mass-verifies** each against the patent's own reported `[M+H]+`:

```bash
python -m e3miner.patent_scan WO2026215237A1 --reconstruct -o runs/scan
```

Degrader patents publish examples as OCR-degraded / obfuscated IUPAC names
(`metlivl`→methyl, `plienvl`→phenyl, `l`→1, `|4.3-c|`→[4,3-c], italic `/f`→H, the
amide-N locant written `7V-`/`A-`, mangled stereodescriptors, …). `reconstruct.py`
reverses those systematic tactics — including the family-level mangles that
dominate a given patent, such as the recurring sulfoximine warhead-distal group
(`N-ethyl-S-methylsulfonimidoyl`, written a dozen damaged ways), the
indicated-hydrogen `1H` before a ring read as `ll/`/`lZf`, and the λ6-sulfanone
descriptor OCR'd as `Z6`/`A,6` — hands the cleaned name to **OPSIN** (name →
SMILES), recomputes `[M+H]+` with **RDKit**, and compares it to the patent's value.
The mass match is the **trust gate**: a structure is reported *verified* only when
it parses *and* its mass matches; stereo doesn't change the formula, so an
irreparably mangled descriptor is stripped and the correct constitution is still
recovered. Each verified SMILES is then profiled through `chem.py` (properties,
recruiter warhead, triage).

Because those mangled descriptors are usually dropped, most reconstructions start
*flat*. The **E3-ligand stereochemistry is conserved and known**, though, so it is
grafted back from a template rather than guessed: `chem.graft_vhl_stereo` writes the
VHL configuration — **(2S,4R)-4-hydroxyproline + (S)-tert-leucine**, the VH032
chemotype — onto the warhead atoms matched by the recruiter SMARTS (the drawings
then carry wedges and R/S labels). Only the warhead is set; the **POI and linker
centres are left exactly as the source name supplied them, never invented**, and
CRBN glutarimide centres (racemic in this family) are left undefined.

**Biological activity** written *inline* in an example's body text (`IC50`, `EC50`,
`DC50`, `Dmax`, `Kd`, `Ki`, … with a value and unit) is pulled alongside the
structure and carried into every output. Note that many degrader patents render
their potency **table as an image**, which the text feed does not capture — the
extractor reports only what is written in the text, and invents nothing where
there is none (so an image-only patent shows no activity here).

**Three-region map: E3 warhead / linker / POI ligand.** Every structure that
carries a recognised recruiter warhead is partitioned into three atom-disjoint
regions — the **E3 warhead** (found from the recruiter SMARTS, then grown to the
whole capped warhead), the **linker** (the bridge, spacer rings included) and the
**POI ligand** (the target-binding scaffold at the far end). The POI is anchored on
the **aromatic pharmacophore farthest from the warhead** and grown to keep its whole
multi-ring head together, then the linker is cut at the single bond where that head
meets the bridge — so a shared target head (e.g. a sulfoximine-aniline-pyrimidine-
azole STAT6 ligand) is captured the **same way whether the degrader is VHL- or
CRBN-based**, instead of collapsing to one ring and stranding the rest in the
linker.

**What generalises, and what doesn't.** The **E3 warhead** region is the broadly
reliable part — validated on unrelated degrader classes (VHL and CRBN PROTACs:
MZ1, ACBI1, dBET6, ARV-471/vepdegestrant, ARV-110/bavdegalutamide, and newer
clinical degraders NX-2127, CFT8634, KT-474, DT-2216), the highlighted
warhead always contains the recruiter pharmacophore and **never bleeds into the
target ligand** (worst case it is slightly under-inclusive). The warhead spans the
whole recruiter ligand, not just the minimal handle: the VHL *tert*-leucine cap and
P1 aryl, and — for the newer *aryl/phenyl-glutarimide* cereblon binders that carry
the pocket aryl as a separate ring on the imide rather than a fused benzo (CFT8634,
the aryl-dihydrouracils) — that imide aryl too. Self-contained phthalimides are left
as their bare imide. The **linker↔POI
boundary is a heuristic that does not generalise across patents** (a POI with a
fused core plus a pendant aromatic can be mis-split). So the viewer's **default is
E3-only**: it colours just the warhead (`chem.warhead_region`) and shows its
properties. Pass `three_region=True` (`write_html`) to opt into the full
warhead/linker/POI map on a patent where it has been validated — as this family's
own viewer does.
Each region gets its own fragment SMILES and **MW / cLogP / HBD / HBA / TPSA**,
and the **linker length** (acyclic linker atoms) is measured. Regions are
**colour-highlighted directly on the 2D depiction** (warhead red, linker amber,
POI blue) with a legend and a per-region property table; the warhead/linker/POI
SMILES and each region's MW ride along in every export.

**Outputs** (under `-o DIR`): a table in `summary.md`; `reconstructions.csv`
(patent, example, obs/calc `[M+H]+`, verified, recruiter, warhead, linker length,
MW, activity, InChIKey, ChEMBL id/targets, SMILES);
`reconstructions.sdf` — an **SD file** with every field as an SD tag (incl.
`SMILES`, `Activity`, `warhead_SMILES`, `linker_SMILES`, `POI_SMILES`,
`warhead_MW`/`linker_MW`/`POI_MW`, `InChIKey`, `ChEMBL_*`),
for direct import into RDKit, KNIME, DataWarrior, ChemDraw, Vortex, etc.;
`reconstructions.xlsx` — an **Excel** sheet with a 2D depiction thumbnail per row
plus all data and SMILES; and `reconstructions.html` — a self-contained
**interactive viewer**: a density-adjustable grid of 2D depictions with live
filters (text, MW / cLogP / HBD / HBA / TPSA / linker-length ranges, activity
grade, warhead sub-type, source, verified-only, ChEMBL-linked-only), multi-key
sort, a **substructure search** box (SMARTS or SMILES, powered by RDKit.js — the
one feature that reaches the network, and it degrades gracefully offline),
per-card **copy-SMILES**, the **E3 warhead highlight** (or the full three-region
map with `three_region=True`) with a per-region property table, and
**download-the-filtered-selection** as CSV. The SDF and HTML need RDKit and the xlsx needs openpyxl; if an
extra is missing that one file is skipped with a note and the rest are still
written.

This is an **optional** layer: it needs the extras OPSIN (`pip install py2opsin`,
which also needs Java) and RDKit. Without them the scan still runs and
reconstruction reports itself as not available. Yield is bounded by the quality of
the source full text — on the SureChEMBL OCR of the STAT6 patent alone it
reconstructs **234 of 387** examples (every example's full name is extracted, after
the name paragraph is de-duplicated against its later MS/NMR re-run and bracket
balance is *repaired* rather than truncated), and about **86%** of those that carry
a checkable mass match it, with the rest left flagged *unverified* rather than
passed off as confirmed (several of the "mismatches" are the patent's own 2+ charge
states or fragment ions, not wrong structures).

**Second source — the PDF text layer.** Pass `--pdf` (below) and the PDF's own text
layer is used as an independent second OCR: where the SureChEMBL name fails to parse
or verify, the PDF name is tried, and any EXAMPLE the HTML feed missed entirely is
added. On the STAT6 patent this lifts the total to **281 structures across 471
examples** (the PDF rescues ~28 mangled names and surfaces 84 examples absent from
the HTML feed). Each structure records which source won it (`source` column / card
badge). The remainder fail on irreducible OCR damage common to both sources
(misplaced parentheses, garbled tokens).

**Third source — the structure drawings (`--image-ocr`).** Both sources above are
OCR of a *name*, the lossiest channel. When a patent prints the 2D **structure
drawing** for an example, that drawing never went through name-OCR at all. With
`--image-ocr` (and a `--pdf`), the structure images the PDF embeds are read by
chemical-image recognition (**DECIMER**), mapped to their EXAMPLE number, and used
as a third source where the name feeds didn't already mass-verify — the same mass
gate still decides trust. It is heavy and optional (`pip install decimer`), and
has **no effect on patents whose examples are text-only or fully scanned** (every
page one full-page raster, no separate structure images) — which is the case for
the STAT6 patent, so it adds nothing *there*. It pays off on patents that embed
per-example drawings or a drawn compound table.

### Link structures to measured bioactivity (`--chembl`)

A structure recovered from a patent is a *claim*; ChEMBL turns it into *evidence*.
`--chembl` looks up each verified structure in EMBL-EBI's **ChEMBL** by its
InChIKey and attaches the ChEMBL id, clinical/approval phase, a compact potency
summary (`IC50`/`Ki`/`Kd`/`EC50`/`DC50` … median + n), and the measured targets.
Only the InChIKey is sent — nothing about the patent, the example or you — and it
is cached and de-duplicated, so a batch asks ChEMBL once per distinct structure.
It is opt-in and best-effort (any lookup miss just leaves the structure as-is).
The viewer gains a ChEMBL line (linked report card, phase badge, potency, target)
and a **ChEMBL-linked-only** filter.

### Biological-activity table from the PDF (`--pdf`)

Point `--pdf` at the patent's PDF and it is used two ways: as the **second
reconstruction source** above, and to read the **per-example potency table** that
the plain-text feeds drop (it is a page image, or the layout is lost when the PDF is
linearised). `patent_tables.py` reads both the example names and the table straight
from the document:

```bash
python -m e3miner.patent_scan WO2026215237A1 --pdf WO2026215237A1.pdf --reconstruct -o runs/scan
```

It locates the activity-table pages, then extracts them **vector-first**
(`pymupdf.find_tables()`, exact, no OCR) and falls back to **Tesseract OCR** on a
rendered image only when a page has no text layer (scanned/raster). Both activity
shapes are handled: **numeric** columns (`Example | DC50 (nM) | Dmax (%)`) are
parsed from the header; a **categorical** grade (`A`/`B`/`C`/`D`) is decoded using
the patent's own legend (e.g. *"A = DC50 < 50 nM and Dmax > 90%"*) into its
DC50/Dmax range. Each table region is also **cropped to a PNG** ("the table as an
image"). Readings are keyed by EXAMPLE number and **merged onto the reconstructed
structures**, so the grade/value flows into the CSV/SDF/xlsx/HTML alongside each
structure (inline text readings are never overwritten). Outputs:
`activity_<patent>.csv` (every scored example), `tables_<patent>/table_p*.png`
(cropped images), and a legend + sample in `summary.md`.

Point `--pdf-dir DIR` at a folder of PDFs instead to scan them in bulk: each is
paired to its patent by the number in its filename (`WO2026215237A1.pdf`, a messy
prefix is fine), and with no patent numbers named, every PDF in the folder is
scanned. `--pdf-dir DIR --list-pdfs` just prints what was found. This is what lets
the GitHub workflow scan uploaded PDFs without retyping numbers.

Needs `pymupdf`; Tesseract (`pytesseract` + the `tesseract` binary) is needed only
for the OCR fallback. Like reconstruction this is best-effort and isolated — a
missing dependency or an unreadable PDF reports itself and never fails the base
scan. **Honest limit:** a patent that only publishes *binned* activity (as the
STAT6 patent does — 421 examples graded A–D, no numeric values) yields the grade
and its decoded range, which is the most the document contains; there is no exact
`DC50 = x nM` to recover.

## Patent chemistry via SureChEMBL

Every patent hit carries a link to its **SureChEMBL** page (EBI), which lists the
chemical structures SureChEMBL extracted from that patent's text and images —
including compounds that never reach ChEMBL or BindingDB. This is the most
reliable way to get at patent chemistry: SureChEMBL's public API does not
currently support relevance-ranked target search (results come back date-sorted)
or per-patent compound extraction (its LeadMine endpoint returns errors), so
e3miner links to the extracted-chemistry page rather than scraping it. If you need
patent compounds as structured data, the SureChEMBL bulk dumps
(`ftp.ebi.ac.uk/pub/databases/chembl/SureChEMBL/`) are the route; wiring those in
is a possible future addition.

## Sources that need credentials (not built in yet)

- **Lens.org** patents + scholarly (`api.lens.org`, needs a free token). It is the best
  addition for patent families and citing literature.
- **EPO OPS** (`ops.epo.org`, free key). Full-text claims and INPADOC families.
- **SureChEMBL** for chemistry extracted from patents.
- A web search API (Brave/SerpAPI/Bing Web) to catch company-hosted poster PDFs
  (Arvinas, Kymera, C4, Monte Rosa ... investor/science pages).
- Paywalled sources (Cortellis, Citeline, SciFinder/CAS, Reaxys) are out of scope.

## Caveats

- Google Patents and PR Newswire are queried via their public web endpoints,
  throttled (≥2 s per request) and cached. Heavy use can still be rate limited.
- GlobeNewswire and BusinessWire are not searched because their sites block automated
  access. Google/Bing News usually surface their releases anyway.
- Relevance scores are heuristic. Short gene names (e.g. Ro52, SPOP) also
  hit purely biological or clinical papers; filter by score or text in the report.
