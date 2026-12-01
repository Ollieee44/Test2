# Glue Lens

Protein–protein interface analysis, interface pocket finding, and triage of chemical matter
that might stabilise an interface — running entirely in a web browser, with nothing installed.

Built for exploring non-proprietary systems on a locked-down machine: open a URL, type a PDB
code, and work.

## What it does

**Analyse an interface.** Load a PDB entry by code, search the PDB by words, or open a structure
file you already have. Pick two chains and get residue contacts, hydrogen bonds, salt bridges,
steric clashes, buried surface area, and — for predicted structures — pDockQ, pDockQ2, ipSAE, LIS
and inter-chain PAE, with a plain-language read on what the numbers mean.

**Find the pocket.** A LIGSITE-style grid search locates enclosed cavities at the interface and
ranks them for glue potential: size in a tractable band, how enclosed the cavity is, and how
evenly the two chains line it. A pocket lined by both proteins is where a bridging molecule can sit.

**Triage chemistry.** Each pocket gives a size envelope. You can search ChEMBL for compounds that
fit it, compare against twelve molecules known to stabilise an interface, search by a structure of
your own, or paste a local SMILES list that never leaves the page.

**Compare with experiment.** Score a model against a reference complex with Fnat, interface RMSD,
ligand RMSD and DockQ.

**Hand off the folding.** A browser cannot run a folding model, so the co-fold page builds the
input — Boltz-2 YAML plus a self-contained Colab cell, or AlphaFold Server / ColabFold input — and
the results come back here for analysis, pose clustering and ternary-complex scoring. When a
ligand is included the cell folds the pair both with and without it, because that ligand-free
control is what makes a ternary model readable.

## Running it

It is a static page with no build step.

```bash
python3 -m http.server 8000
```

Then open <http://localhost:8000>. Opening `index.html` directly from disk works too.
To publish it, serve the directory from any static host (GitHub Pages works).

Only two libraries are loaded, both from a CDN: [3Dmol.js](https://3dmol.csb.pitt.edu) for
rendering and [fflate](https://github.com/101arrowz/fflate) for reading zip and NumPy files.

## What leaves your machine

Nothing you load. Structures, sequences and SMILES lists you open are parsed and analysed in the
page; there is no server to send them to.

Lookups you explicitly ask for do go out: RCSB (structures, entry metadata, ligand definitions),
UniProt (sequences), the AlphaFold database (predicted monomers), and ChEMBL or PubChem
(compounds). A similarity or substructure search discloses the query structure to ChEMBL, and the
app says so at the point of search. Anything you send to a hosted folding service leaves your
machine as well, including your sequences — and the optional MSA server step uploads them too.

## Honest limits

- **Nothing here predicts activity.** The chemical score asks only whether a molecule could
  physically occupy the pocket and whether it resembles a known interface stabiliser.
- **Pocket chemistry does not predict ligand chemistry.** Measured across three known glue
  complexes, pocket carbon fraction varied only between 0.63 and 0.68 and hydrogen-bond site
  counts between 50 and 61, while the true ligands ranged from logP 6 to 7.5. Scoring on those
  properties ranked aspirin above rapamycin for rapamycin's own site, so they are reported but
  never scored.
- **Co-folding models are weak on glue ternary complexes.** They were trained largely on
  structures with the ligand already present, do not reliably predict induced or cryptic pockets,
  and will return a confident-looking ternary complex for a molecule that does nothing.
- **Benchmarks may be memorised.** A reference structure predating a model's training data can
  produce a good DockQ score through recall rather than prediction.
- **Hydrogen bonds are distance-only.** No angle check, so the count is an upper bound.
- **Pockets are found in the structure as given.** Side chains move; a cryptic pocket that opens
  on binding will not show up in an apo structure.
- **pLDDT is not interface confidence.** Two chains can each be modelled well and still be placed
  wrongly relative to each other.

## Checks

```bash
node tests/run.js
```

Downloads four PDB entries on first run and caches them in `tests/cache/`. The suite covers
interface numbers against barnase–barstar, DockQ against known-good and known-wrong chain
pairings, PAE and score-file reading, hosted-folding input generation, and interface pocket
detection on three glue ternary complexes — FKBP12/rapamycin/mTOR (1FAP), CRBN/DDB1 (5T35) and
cyclophilin A/cyclosporin/calcineurin (1MF8) — where the ligand is stripped out and its own site
must still rank first.

## Layout

| File | What it holds |
| --- | --- |
| `js/struct.js` | PDB and mmCIF parsing, pLDDT detection, ligand grouping |
| `js/geom.js` | neighbour grid, Shrake–Rupley SASA, Kabsch superposition |
| `js/iface.js` | contacts, bonds, buried area, pDockQ/pDockQ2/ipSAE/LIS, ligand bridging |
| `js/pockets.js` | LIGSITE-style pocket detection, sub-pocket splitting, pharmacophore |
| `js/align.js` | sequence alignment, DockQ, clustering models by interface |
| `js/chem.js` | pocket size envelope, compound triage, glue evidence |
| `js/sources.js` | RCSB, UniProt, AlphaFold DB, ChEMBL, PubChem |
| `js/predictions.js` | reading structures, PAE and scores from folding output |
| `js/handoff.js` | Boltz-2, AlphaFold Server and ColabFold inputs |
| `js/view.js`, `js/ui.js`, `js/app.js` | 3D viewer, DOM helpers, pages |

## Methods

pDockQ (Bryant *et al.*, *Nat Commun* 13:1265, 2022) · pDockQ2 (Zhu *et al.*, *Bioinformatics*
39:btad424, 2023) · ipSAE (Dunbrack, bioRxiv 2025.02.10.637595) · LIS (Kim *et al.*, bioRxiv
2024.02.19.580970) · DockQ (Basu & Wallner, *PLoS ONE* 11:e0161879, 2016) · LIGSITE (Hendlich
*et al.*, *J Mol Graph Model* 15:359, 1997) · SASA (Shrake & Rupley, *J Mol Biol* 79:351, 1973) ·
superposition (Kabsch, *Acta Cryst* A32:922, 1976).

PDB data is in the public domain.
