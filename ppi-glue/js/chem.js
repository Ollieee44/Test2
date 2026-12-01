/* Turning an interface pocket into a chemical search, and triaging the hits.

   IMPORTANT: nothing here predicts activity. The fit score is a transparent
   measure of whether a molecule's size, lipophilicity and hydrogen-bonding
   capacity suit the pocket that was found. Compounds that survive it are
   candidates to co-fold and then to test experimentally - not predicted glues.
*/
(function (root) {
  "use strict";
  const Sources = root.Sources || require("./sources.js");

  /* Well-characterised molecules that stabilise a protein-protein interface,
     used as starting points for similarity searching. Looked up by name at run
     time so the structures come from PubChem rather than being transcribed. */
  const GLUE_CHEMOTYPES = [
    { name: "lenalidomide", query: "lenalidomide", system: "CRBN-DDB1 → IKZF1/3", note: "immunomodulatory imide (IMiD); glutarimide binds CRBN, the rest recruits the neosubstrate" },
    { name: "pomalidomide", query: "pomalidomide", system: "CRBN → IKZF1/3, SALL4", note: "IMiD" },
    { name: "thalidomide", query: "thalidomide", system: "CRBN → SALL4, p63", note: "the original IMiD" },
    { name: "rapamycin", query: "rapamycin", system: "FKBP12 → mTOR FRB", note: "macrocycle; bivalent-looking but a true glue" },
    { name: "tacrolimus (FK506)", query: "tacrolimus", system: "FKBP12 → calcineurin", note: "macrolide" },
    { name: "cyclosporin A", query: "cyclosporin A", system: "cyclophilin A → calcineurin", note: "cyclic peptide" },
    { name: "indisulam", query: "indisulam", system: "DCAF15 → RBM39", note: "aryl sulfonamide 'splicing inhibitor'" },
    { name: "fusicoccin A", query: "fusicoccin A", system: "14-3-3 → H+-ATPase", note: "diterpene glucoside" },
    { name: "abscisic acid", query: "abscisic acid", system: "PYL → PP2C", note: "plant hormone acting as a glue" },
    { name: "indole-3-acetic acid", query: "indole-3-acetic acid", system: "TIR1 → Aux/IAA", note: "auxin; very small glue" },
    { name: "BI-3802", query: "BI-3802", system: "BCL6 polymerisation", note: "induces BCL6 self-association" },
    { name: "asciminib", query: "asciminib", system: "BCR-ABL1 myristoyl pocket", note: "stabilises an autoinhibited conformation" },
  ];

  /**
   * Size envelope implied by a pocket.
   *
   * Calibrated against three known interface ligands whose sites this detector
   * finds (rapamycin/1FAP, the CRBN ligand in 5T35, cyclosporin/1MF8). Their
   * detected pocket volumes work out at 14.4, 8.8 and 7.4 A^3 per ligand heavy
   * atom - that is, the real ligand is consistently LARGER than the detected
   * cavity, because detection finds the deep core while the ligand spills out
   * towards solvent. The envelope is therefore wide on purpose: it is a sanity
   * filter that excludes molecules which plainly cannot occupy the site, not an
   * estimate of the ideal ligand.
   */
  const VOL_PER_ATOM_MAX = 19;   // lower atom bound: ligand fills the cavity snugly
  const VOL_PER_ATOM_MIN = 5.5;  // upper atom bound: ligand extends well past it

  function pocketProfile(pocket) {
    const haLow = Math.max(8, Math.round(pocket.volume / VOL_PER_ATOM_MAX));
    const haHigh = Math.max(haLow + 8, Math.round(pocket.volume / VOL_PER_ATOM_MIN));
    return {
      pocketId: pocket.id, volume: pocket.volume, spanning: pocket.spanning,
      heavyAtoms: [haLow, haHigh],
      mw: [Math.round(haLow * 13.3 / 10) * 10, Math.round(haHigh * 13.3 / 10) * 10],
      longestDimension: pocket.extent.longest,
      // Descriptive only. These were measured to be near-constant across
      // pockets, so they are reported but deliberately never scored.
      hydrophobicFraction: pocket.hydrophobicFraction,
      donorSites: pocket.features.donor.length,
      acceptorSites: pocket.features.acceptor.length,
      aromaticSites: pocket.features.aromatic.length,
      netCharge: pocket.features.cation.length - pocket.features.anion.length,
    };
  }

  function describeProfile(p) {
    const bits = [`a molecule of roughly ${p.heavyAtoms[0]}\u2013${p.heavyAtoms[1]} heavy atoms ` +
                  `(about ${p.mw[0]}\u2013${p.mw[1]} Da) could occupy this site`];
    bits.push(`longest dimension ${p.longestDimension} \u00c5`);
    bits.push(`${Math.round(p.hydrophobicFraction * 100)}% of lining atoms are carbon or sulfur`);
    if (Math.abs(p.netCharge) > 3) {
      bits.push(p.netCharge > 0 ? "the lining is net positive, so an acidic group may find a partner"
                                : "the lining is net negative, so a basic group may find a partner");
    }
    return bits.join("; ");
  }

  /** ChEMBL property filters matching the pocket's size envelope. */
  function chemblFilters(profile) {
    return {
      full_mwt__gte: profile.mw[0], full_mwt__lte: profile.mw[1],
      molecule_type: "Small molecule",
    };
  }

  /**
   * Shortlist priority for one compound against one pocket.
   *
   * This is a FILTER, not an activity prediction. It answers two questions
   * only: could the molecule physically occupy this site, and does it resemble
   * a compound already known to glue an interface? Properties that proved to
   * carry no discriminating signal across the calibration set (pocket carbon
   * fraction vs ligand logP, pocket H-bond site counts vs ligand donors and
   * acceptors, and ligand rigidity) are reported for inspection but excluded
   * from the number, because including them ranked aspirin above rapamycin for
   * rapamycin's own site.
   */
  function fitScore(mol, profile) {
    const terms = [];
    const ha = mol.heavyAtoms || (mol.mw ? Math.round(mol.mw / 13.3) : null);
    const [lo, hi] = profile.heavyAtoms;

    let sizeValue = 0, sizeText;
    if (ha === null) {
      sizeText = "size unknown";
      sizeValue = 0.5;
    } else if (ha < lo) {
      sizeValue = Math.max(0, 1 - (lo - ha) / lo);
      sizeText = `${ha} heavy atoms: too small to fill a ${Math.round(profile.volume)} \u00c5\u00b3 site ` +
                 `(needs about ${lo} or more)`;
    } else if (ha > hi) {
      sizeValue = Math.max(0, 1 - (ha - hi) / hi);
      sizeText = `${ha} heavy atoms: larger than the site can bury (about ${hi} at most)`;
    } else {
      sizeValue = 1;
      sizeText = `${ha} heavy atoms fits the ${lo}\u2013${hi} envelope for this site`;
    }
    terms.push({ label: "fits the site", weight: 0.7, value: r2(sizeValue), text: sizeText });

    // Precedent: similarity to a molecule already known to stabilise an
    // interface. Supplied by the caller when a similarity search was run.
    const sim = mol.chemotypeSimilarity;
    if (sim !== undefined && sim !== null) {
      terms.push({ label: "resembles a known glue", weight: 0.3, value: r2(sim / 100),
                   text: `${Math.round(sim)}% Tanimoto to ${mol.chemotypeMatch || "a known interface stabiliser"}` });
    }

    let wsum = 0, total = 0;
    for (const t of terms) { total += t.value * t.weight; wsum += t.weight; }
    return { score: r3(wsum ? total / wsum : 0), terms, flags: flagsFor(mol, profile),
             descriptive: describeCompound(mol, profile) };
  }

  /** Properties worth seeing but not worth scoring. */
  function describeCompound(mol, profile) {
    const out = [];
    if (mol.logp !== null && mol.logp !== undefined) {
      out.push({ label: "cLogP", value: r1(mol.logp),
                 note: mol.logp > 5 ? "greasy; known glues reach 7.5, so not disqualifying" : null });
    }
    if (mol.tpsa !== null && mol.tpsa !== undefined) out.push({ label: "TPSA", value: Math.round(mol.tpsa) + " \u00c5\u00b2" });
    if (mol.hbd !== null && mol.hbd !== undefined) out.push({ label: "H-bond donors", value: mol.hbd });
    if (mol.hba !== null && mol.hba !== undefined) out.push({ label: "acceptors", value: mol.hba });
    if (mol.rotatable !== null && mol.rotatable !== undefined) {
      out.push({ label: "rotatable bonds", value: mol.rotatable,
                 note: mol.rotatable > 10 ? "flexible; so is cyclosporin" : null });
    }
    return out;
  }

  function flagsFor(mol, profile) {
    const flags = [];
    if (mol.ro5Violations !== null && mol.ro5Violations !== undefined && mol.ro5Violations >= 2) {
      flags.push({ kind: "note", text: `${mol.ro5Violations} Lipinski violations \u2014 common among known glues` });
    }
    if (mol.mw && mol.mw > profile.mw[1] * 1.6) {
      flags.push({ kind: "warn", text: "far larger than this site can bury" });
    }
    if (mol.tpsa !== null && mol.tpsa !== undefined && mol.tpsa > 140) {
      flags.push({ kind: "note", text: `TPSA ${Math.round(mol.tpsa)} \u00c5\u00b2 is high for cell permeability` });
    }
    if (mol.maxPhase) flags.push({ kind: "good", text: `reached clinical phase ${mol.maxPhase}` });
    return flags;
  }

  /** Rank a set of compounds against a pocket. */
  function triage(molecules, profile) {
    const seen = new Set();
    const out = [];
    for (const m of molecules) {
      const key = m.inchiKey || m.smiles;
      if (!key || seen.has(key)) continue;
      seen.add(key);
      const fit = fitScore(m, profile);
      out.push(Object.assign({}, m, { fit: fit.score, terms: fit.terms, flags: fit.flags,
                                      descriptive: fit.descriptive }));
    }
    out.sort((a, b) => b.fit - a.fit);
    return out;
  }

  /** Resolve the seed chemotypes to real structures and properties. */
  async function loadChemotypes(onProgress) {
    const out = [];
    for (const c of GLUE_CHEMOTYPES) {
      try {
        const mol = await Sources.pubchemByName(c.query);
        out.push(Object.assign(mol, { name: c.name, system: c.system, note: c.note, chemotype: true }));
      } catch (e) {
        out.push({ name: c.name, system: c.system, note: c.note, chemotype: true, error: e.message });
      }
      if (onProgress) onProgress(out.length, GLUE_CHEMOTYPES.length);
    }
    return out;
  }

  /**
   * What a co-folded ternary model must show for the ligand to be acting as a
   * glue rather than just binding one protein. Compares the ternary model with
   * the binary (apo) model of the same two chains.
   */
  function glueEvidence(apoMetrics, ternary) {
    const out = { checks: [], verdict: "unclear" };
    const push = (ok, text, value) => out.checks.push({ ok, text, value });

    const touchesBoth = ternary.ligandContacts &&
      ternary.ligandContacts.A > 0 && ternary.ligandContacts.B > 0;
    push(touchesBoth, touchesBoth
      ? `the ligand touches both proteins (${ternary.ligandContacts.A} and ${ternary.ligandContacts.B} residue contacts)`
      : "the ligand touches only one protein, so it cannot bridge the interface",
      ternary.ligandContacts);

    if (apoMetrics && ternary.metrics) {
      const dBSA = ternary.metrics.bsaTotal - apoMetrics.bsaTotal;
      push(dBSA > 0, `buried protein-protein surface changes by ${dBSA > 0 ? "+" : ""}${Math.round(dBSA)} Å² with the ligand present`, r1(dBSA));
      const dContacts = ternary.metrics.nContacts - apoMetrics.nContacts;
      push(dContacts >= 0, `protein-protein residue contacts change by ${dContacts > 0 ? "+" : ""}${dContacts}`, dContacts);
      if (apoMetrics.ipsae !== undefined && ternary.metrics.ipsae !== undefined) {
        const d = ternary.metrics.ipsae - apoMetrics.ipsae;
        push(d > 0.02, `interface confidence (ipSAE) changes by ${d > 0 ? "+" : ""}${r3(d)}`, r3(d));
      }
    }
    if (ternary.metrics && ternary.metrics.nClashes !== undefined) {
      push(ternary.metrics.nClashes <= 5, `${ternary.metrics.nClashes} inter-chain clashes in the ternary model`, ternary.metrics.nClashes);
    }

    const good = out.checks.filter((c) => c.ok).length;
    out.verdict = !touchesBoth ? "not bridging"
      : good >= out.checks.length - 0 ? "consistent with stabilisation"
      : good >= Math.ceil(out.checks.length / 2) ? "partly consistent" : "not supported";
    out.caveat = "Co-folding models cannot establish that a compound stabilises an interface. " +
      "Treat this as a shortlist for assays, not evidence of activity.";
    return out;
  }

  const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
  const r1 = (v) => Math.round(v * 10) / 10;
  const r2 = (v) => Math.round(v * 100) / 100;
  const r3 = (v) => Math.round(v * 1000) / 1000;

  const api = { GLUE_CHEMOTYPES, pocketProfile, describeProfile, chemblFilters,
                fitScore, triage, loadChemotypes, glueEvidence };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Chem = api;
})(typeof window !== "undefined" ? window : globalThis);
