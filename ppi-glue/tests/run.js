#!/usr/bin/env node
/* Checks for the analysis core. Run: node tests/run.js
   Structures are downloaded from RCSB on first run and cached in tests/cache/. */
"use strict";
const fs = require("fs");
const path = require("path");
const https = require("https");

global.Geom = require("../js/geom.js");
const Struct = require("../js/struct.js");
const Iface = require("../js/iface.js");
const Align = require("../js/align.js");
const Pockets = require("../js/pockets.js");
const Chem = require("../js/chem.js");
const Predictions = require("../js/predictions.js");
const Handoff = require("../js/handoff.js");

const CACHE = path.join(__dirname, "cache");
let pass = 0, fail = 0;

function check(name, got, want, tol) {
  const ok = tol === undefined ? got === want : Math.abs(got - want) <= tol;
  if (ok) { pass++; console.log(`  ok   ${name}  = ${got}`); }
  else { fail++; console.log(`  FAIL ${name}  = ${got}, expected ${want}${tol ? ` +/- ${tol}` : ""}`); }
}
function checkTrue(name, cond, detail) {
  if (cond) { pass++; console.log(`  ok   ${name}${detail ? "  " + detail : ""}`); }
  else { fail++; console.log(`  FAIL ${name}${detail ? "  " + detail : ""}`); }
}

function fetchPDB(id) {
  const file = path.join(CACHE, id + ".pdb");
  if (fs.existsSync(file)) return Promise.resolve(fs.readFileSync(file, "utf8"));
  fs.mkdirSync(CACHE, { recursive: true });
  const url = `https://files.rcsb.org/download/${id}.pdb`;
  return new Promise((resolve, reject) => {
    https.get(url, (res) => {
      if (res.statusCode !== 200) return reject(new Error(`${url} -> HTTP ${res.statusCode}`));
      let body = "";
      res.setEncoding("utf8");
      res.on("data", (d) => { body += d; });
      res.on("end", () => { fs.writeFileSync(file, body); resolve(body); });
    }).on("error", reject);
  });
}

const chain = (st, name) => st.chains.find((c) => c.name === name);

async function main() {
  console.log("\ngeometry");
  const lone = Geom.sasa([0], [[0, 0, 0]], [1.7])[0];
  check("SASA of an isolated carbon", Math.round(lone * 10) / 10, 4 * Math.PI * 3.1 * 3.1, 0.5);
  const P = [[1, 0, 0], [0, 2, 0], [0, 0, 3], [1, 1, 1], [2, -1, 0.5]];
  const Q = P.map((p) => [-p[1], p[0], p[2] + 5]);
  const fit = Geom.kabsch(P, Q);
  checkTrue("Kabsch recovers a rotation + translation",
    Geom.rmsd(P.map(fit.apply), Q) < 1e-9 && Math.abs(Geom.det3(fit.rot) - 1) < 1e-9);

  console.log("\nparsing and interface analysis: 1BRS (barnase-barstar)");
  const brs = Struct.parse(await fetchPDB("1BRS"), "1BRS.pdb");
  check("protein chains found", brs.proteinChains.length, 6);
  check("barnase chain A length", chain(brs, "A").length, 108);
  check("barstar chain D length", chain(brs, "D").length, 87);
  checkTrue("crystal B-factors are not mistaken for pLDDT", !Struct.looksLikePLDDT(brs));

  const r = Iface.analyse(chain(brs, "A"), chain(brs, "D"), { hasPLDDT: false });
  check("residue contacts within 5 A", r.metrics.nContacts, 55);
  check("interface residues on barnase", r.metrics.nInterfaceA, 22);
  check("interface residues on barstar", r.metrics.nInterfaceB, 19);
  check("hydrogen bonds", r.metrics.nHbonds, 17);
  check("buried surface area, A^2", r.metrics.bsaTotal, 1552.7, 1.0);
  check("steric clashes in a crystal structure", r.metrics.nClashes, 0);
  const saltLabels = r.saltBridges.map((s) => s.resA.resname + s.resA.seqid + "-" + s.resB.resname + s.resB.seqid);
  for (const known of ["ARG59-GLU76", "ARG83-ASP39", "ARG87-ASP39", "HIS102-ASP39"]) {
    checkTrue(`known salt bridge ${known} found`, saltLabels.includes(known));
  }
  checkTrue("no confidence verdict without pLDDT", r.metrics.verdict.level === "na");

  console.log("\ncomparison against a reference complex (DockQ)");
  const self = Align.compare({ A: chain(brs, "A"), B: chain(brs, "D") },
                              { A: chain(brs, "A"), B: chain(brs, "D") });
  check("DockQ of a structure against itself", self.dockq, 1);
  check("Fnat against itself", self.fnat, 1);
  const copy = Align.compare({ A: chain(brs, "B"), B: chain(brs, "E") },
                              { A: chain(brs, "A"), B: chain(brs, "D") });
  checkTrue("second copy in the asymmetric unit scores high",
    copy.dockq > 0.9 && copy.quality === "high", `DockQ ${copy.dockq}`);
  const wrong = Align.compare({ A: chain(brs, "A"), B: chain(brs, "B") },
                               { A: chain(brs, "A"), B: chain(brs, "D") });
  checkTrue("wrong chain pairing scores as incorrect",
    wrong.dockq < 0.23 && wrong.quality === "incorrect", `DockQ ${wrong.dockq}`);

  console.log("\ninterface pocket detection on known glue ternary complexes");
  /* In each case the small molecule sits at a protein-protein interface. The
     pocket finder never sees the ligand: it is removed with the other HET
     groups before detection, so finding its site is a real test. */
  const cases = [
    { id: "1FAP", chains: ["A", "B"], pick: (L) => L.find((l) => l.resname === "RAP"),
      what: "FKBP12 + rapamycin + mTOR FRB" },
    { id: "5T35", chains: ["D", "A"], pick: (L) => L[0],
      what: "CRBN + ligand + DDB1" },
    { id: "1MF8", chains: ["C", "A"], pick: (L) => L.find((l) => l.xyz.length > 50),
      what: "cyclophilin A + cyclosporin + calcineurin" },
  ];
  for (const c of cases) {
    const st = Struct.parse(await fetchPDB(c.id), c.id + ".pdb");
    const pair = c.chains.map((n) => chain(st, n));
    const lig = c.pick(st.ligands);
    checkTrue(`${c.id} ligand present (${c.what})`, !!lig, lig ? `${lig.resname} ${lig.xyz.length} atoms` : "missing");
    if (!lig) continue;
    const t0 = Date.now();
    const found = Pockets.detect(pair, { spacing: 0.9 });
    const ms = Date.now() - t0;
    const scored = found.pockets
      .map((p) => ({ p, ov: Pockets.ligandOverlap(p, lig) }))
      .sort((a, b) => b.ov.fraction - a.ov.fraction);
    const best = scored[0];
    checkTrue(`${c.id} true ligand site is ranked first of ${found.pockets.length}`,
      best && best.p.rank === 1, best ? `${best.ov.inside}/${best.ov.total} ligand atoms inside, ${best.p.volume} A^3` : "");
    checkTrue(`${c.id} that pocket is lined by both proteins`, best && best.p.spanning);
    checkTrue(`${c.id} detection is fast enough for a browser`, ms < 4000, `${ms} ms`);
  }

  console.log("\nchemical triage against a pocket");
  /* The size envelope is the only scored geometric term, so it must at least
     admit the real ligand and reject molecules far too small for the site. */
  const fap = Struct.parse(await fetchPDB("1FAP"), "1FAP.pdb");
  const fapPocket = Pockets.detect([chain(fap, "A"), chain(fap, "B")], { spacing: 0.9 }).pockets[0];
  const profile = Chem.pocketProfile(fapPocket);
  const rapamycinAtoms = fap.ligands.find((l) => l.resname === "RAP").xyz.length;
  checkTrue("the true ligand falls inside the size envelope",
    rapamycinAtoms >= profile.heavyAtoms[0] && rapamycinAtoms <= profile.heavyAtoms[1],
    `${rapamycinAtoms} heavy atoms in ${profile.heavyAtoms[0]}-${profile.heavyAtoms[1]}`);

  const mock = (ha) => ({ heavyAtoms: ha, smiles: "x" + ha, mw: ha * 13.3 });
  const bigFit = Chem.fitScore(mock(rapamycinAtoms), profile).score;
  const smallFit = Chem.fitScore(mock(13), profile).score;   // aspirin-sized
  checkTrue("a ligand-sized molecule outranks an aspirin-sized one for this site",
    bigFit > smallFit, `${bigFit} vs ${smallFit}`);
  checkTrue("pocket properties that carry no signal are not scored",
    Chem.fitScore(mock(rapamycinAtoms), profile).terms.every(
      (t) => !/logp|lipophil|rigid|H-bond/i.test(t.label)));

  console.log("\ngrouping models by interface");
  const models = [
    { id: "AD", A: chain(brs, "A"), B: chain(brs, "D") },
    { id: "BE", A: chain(brs, "B"), B: chain(brs, "E") },
    { id: "CF", A: chain(brs, "C"), B: chain(brs, "F") },
    { id: "AB", A: chain(brs, "A"), B: chain(brs, "B") },
  ];
  const clusters = Align.clusterByContacts(models, 0.5);
  checkTrue("the three copies of the real complex group together",
    clusters[0].size === 3 && clusters[0].members.every((m) => ["AD", "BE", "CF"].includes(m)),
    clusters.map((c) => `[${c.members.join(",")}]`).join(" "));
  checkTrue("a different pairing forms its own group", clusters.length === 2);
  check("similarity between two copies of the same interface",
    Align.interfaceSimilarity(models[0], models[1]).jaccard, 1, 0.1);
  check("similarity between different interfaces",
    Align.interfaceSimilarity(models[0], models[3]).jaccard, 0, 0.05);

  console.log("\nreading prediction files");
  const nested = [[0, 1, 2], [1, 0, 3], [2, 3, 0]];
  const mat = Predictions.matrixFromNested(nested);
  check("PAE matrix element", mat.get(1, 2), 3);
  const parsed = Predictions.fromJSON({ pae: nested, iptm: 0.77, ptm: 0.9,
    pair_chains_iptm: { 0: { 1: 0.66 } } }, "x.json");
  check("ipTM read from a score file", parsed.scores.iptm, 0.77);
  check("chain-pair ipTM read from a score file", parsed.scores.chainPairIptm, 0.66);
  const merged = Predictions.collectConfidence("input_model_0.pdb", 3, [
    { filename: "pae_input_model_0.npz", pae: mat, scores: {} },
    { filename: "confidence_input_model_0.json", pae: null, scores: { iptm: 0.88, ptm: 0.9 } },
    { filename: "confidence_input_model_3.json", pae: null, scores: { iptm: 0.15 } },
  ]);
  checkTrue("a model keeps both its PAE file and its score file",
    merged && merged.pae && merged.scores.iptm === 0.88, merged ? merged.filename : "nothing matched");
  checkTrue("another model's scores are not picked up",
    merged && merged.scores.iptm !== 0.15);

  /* A folding model emits one PAE token per residue AND one per ligand heavy
     atom, so a ternary prediction's matrix is bigger than the residue count.
     Requiring an exact match threw the PAE away for exactly the jobs this app
     exists for. */
  const nTok = 71;
  const big = new Float32Array(nTok * nTok);
  for (let i = 0; i < nTok; i++) for (let j = 0; j < nTok; j++) big[i * nTok + j] = i * 100 + j;
  const bigPae = new Predictions.Matrix(big, nTok);
  const layout = { total: 71, entities: [
    { kind: "chain", name: "A", order: 0, tokens: 29, offset: 0 },
    { kind: "chain", name: "B", order: 1, tokens: 29, offset: 29 },
    { kind: "ligand", name: "LIG", order: 2, tokens: 13, offset: 58 },
  ] };
  const cut = Predictions.sliceToChains(bigPae, layout, "A", "B");
  checkTrue("a ternary PAE is cut down to the two protein chains",
    cut && cut.n === 58, cut ? `${nTok} -> ${cut.n}` : "returned nothing");
  checkTrue("the cut matrix keeps the right values",
    cut.get(0, 29) === bigPae.get(0, 29) && cut.get(29, 0) === bigPae.get(29, 0));
  checkTrue("a confidence file sized for the whole token layout is kept",
    !!Predictions.collectConfidence("m_model_0.pdb", [58, 71], [
      { filename: "pae_m_model_0.npz", pae: bigPae, scores: {} }]).pae);
  checkTrue("a PAE of some unrelated size is still rejected",
    !Predictions.sliceToChains(new Predictions.Matrix(new Float32Array(9), 3), layout, "A", "B"));

  const matched = Predictions.matchConfidence("pred.model_idx_2.cif", 3, [
    { filename: "scores.model_idx_0.npz", pae: null, scores: {} },
    { filename: "scores.model_idx_2.npz", pae: mat, scores: {} },
  ]);
  checkTrue("the right score file is matched to a model", matched.filename === "scores.model_idx_2.npz");

  console.log("\nhosted folding inputs");
  const spec = { name: "test", proteins: [{ id: "A", sequence: "MGVQ" }, { id: "B", sequence: "EMWH" }],
                 ligands: [{ id: "C", smiles: "CC(=O)O" }] };
  const yamlServer = Handoff.boltzYAML(Object.assign({ useMSAServer: true }, spec));
  checkTrue("Boltz YAML uses the MSA server when asked", !yamlServer.includes("msa: empty"));
  checkTrue("Boltz YAML keeps single-sequence mode when asked",
    Handoff.boltzYAML(Object.assign({ useMSAServer: false }, spec)).includes("msa: empty"));
  checkTrue("Boltz YAML carries the ligand SMILES", yamlServer.includes("smiles: 'CC(=O)O'"));
  const cell = Handoff.build("boltz-colab", spec, { useMSAServer: true, seeds: [1, 2], samples: 4 })[0].text;
  checkTrue("the Colab cell honours the MSA choice",
    !cell.includes("msa: empty") && cell.includes("--use_msa_server"));
  checkTrue("the Colab cell runs every seed",
    cell.includes("--seed 1") && cell.includes("--seed 2"));
  checkTrue("a ligand job also folds the ligand-free control",
    cell.includes("apo.yaml") && cell.includes("noligand_seed1") && cell.includes("withligand_seed1"));
  checkTrue("the control really has no ligand in it",
    (cell.match(/smiles:/g) || []).length === 1);
  checkTrue("a protein-only job does not generate a pointless control",
    !Handoff.build("boltz-colab", { proteins: spec.proteins }, { seeds: [1], samples: 1 })[0]
      .text.includes("apo.yaml"));
  checkTrue("the Colab cell checks for a GPU before installing anything",
    cell.indexOf("cuda.is_available") < cell.indexOf("pip install"));

  /* A CPU run keeps full quality: measurement showed the sampling loop is not
     what makes a CPU run impractical, so cutting it would lose accuracy for
     almost no time saved. */
  const cpuCell = Handoff.build("boltz-colab", spec, Handoff.cpuDefaults(196))[0].text;
  checkTrue("a CPU run asks for the CPU accelerator", cpuCell.includes("--accelerator cpu"));
  checkTrue("a CPU run does not cut the sampling steps", !cpuCell.includes("--sampling_steps"));
  checkTrue("a CPU run does not demand a GPU", !cpuCell.includes("assert torch.cuda"));
  checkTrue("a GPU run does not ask for the CPU", !cell.includes("--accelerator cpu"));
  const est = Handoff.cpuEstimateSeconds(196, 1);
  checkTrue("the CPU estimate is anchored on the measured run",
    est > 400 && est < 700, `${est} s for the 196-residue case measured at 242 s on a faster machine`);
  checkTrue("the estimate grows with the square of the length",
    Handoff.cpuEstimateSeconds(392, 1) > 3.5 * Handoff.cpuEstimateSeconds(196, 1));
  checkTrue("AlphaFold Server input omits ligands it cannot take",
    !Handoff.alphafoldServerJSON(spec).includes("CC(=O)O"));

  console.log(`\n${pass} passed, ${fail} failed\n`);
  process.exit(fail ? 1 : 0);
}

main().catch((e) => { console.error("\nerror:", e.message); process.exit(2); });
