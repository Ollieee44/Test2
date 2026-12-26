# Validation: how far does this generalize across degrader patents?

Honest scope check for third-party use. Two layers behave very differently, so they
are reported separately. "Flagging" = which E3 recruiter a patent uses (text scan).
"Reconstruction" = rebuilding and mass-verifying each example's structure.

## E3 recruiter flagging — broad, works on real patents

Eight real degrader publications, fetched live from SureChEMBL and scanned for
recruiter signatures (no reconstruction). All resolved; recruiters flagged sensibly,
including emerging E3s and multi-E3 patents:

| Publication | Title (truncated) | Flagged recruiter E3(s) |
|---|---|---|
| WO2025101942A1 | KAT6 TARGETING COMPOUNDS | CRBN, VHL |
| WO2026215237A1 | HETEROCYCLIC DERIVATIVE … | CRBN, VHL |
| WO2019199816A1 | CEREBLON LIGANDS AND BIFUNCTIONAL … | CRBN |
| WO2020041331A1 | PROTEOLYSIS TARGETING CHIMERIC … | CRBN, IAP, VHL |
| WO2017176957A1 | MDM2 PROTEIN DEGRADERS | CRBN, VHL |
| WO2021011913A1 | TAU-PROTEIN TARGETING COMPOUNDS … | CRBN, VHL |
| WO2020206424A1 | STAT DEGRADERS AND USES THEREOF | CRBN, DCAF15, DCAF16, RNF114, VHL |
| WO2018237026A1 | N/O-LINKED DEGRONS AND DEGRONIMERS | CRBN, VHL |

Note WO2017176957A1 ("MDM2 **degraders**") flags the **CRBN/VHL recruiters**, not the
MDM2 *target* — the scan distinguishes the E3 handle from the protein being degraded.
Structure-level detection/decomposition additionally covers IAP and MDM2 recruiter
chemotypes (SMARTS handles validated against reference ligands and full degraders).

## Reconstruction — gated on how the patent presents its examples

Deeply validated where examples are **named inline**:

| Publication | Examples | Reconstructed | Mass-verified | With activity |
|---|---|---|---|---|
| WO2025101942A1 (KAT6) | 15 | 15 | 5 | 14 |
| WO2026215237A1 (STAT6) | 471 | 281 | 88 | 395 |

But two other patents reconstructed **0** structures:

| Publication | "Example N" headers | Reconstructed |
|---|---|---|
| WO2017176957A1 (MDM2 degraders) | 0 | 0 of 25 blocks |
| WO2019199816A1 (cereblon ligands) | — | 0 of 1 block |

Cause (verified): reconstruction rebuilds a structure from each example's **systematic
name** in the text (or a SureChEMBL LeadMine annotation). KAT6 writes
*"Example 1. N-(4-((1H-Pyrazol-1-yl)methyl)-…"* — a parseable IUPAC name — so it
reconstructs. The MDM2-degraders patent has **no "Example N" name headers** at all; its
compounds are given by drawing / "Compound" tables / synthesis prose, so the name path
has nothing to parse.

## Bottom line

- **Flagging is general** across degrader patents and E3 families.
- **Reconstruction, activity grades and Markush recovery depend on the patent exposing
  parseable example structures** — an inline systematic name, a graded-table legend, or
  a registered Markush scaffold. Where a patent only *draws* its examples, these layers
  return little or nothing, and the mass gate keeps them from asserting wrong structures.
- Closing that last gap (reconstructing from example **drawings**) needs optical
  chemical-structure recognition of those images — the same ceiling noted for Markush
  cores. DECIMER is wired for uploaded-PDF drawings (opt-in) but not yet for every
  SureChEMBL example image.

Reproduce: `python -m e3miner.patent_scan <PUBLICATION_NUMBER> --reconstruct -o out`.
