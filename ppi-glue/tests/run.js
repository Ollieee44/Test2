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

  console.log(`\n${pass} passed, ${fail} failed\n`);
  process.exit(fail ? 1 : 0);
}

main().catch((e) => { console.error("\nerror:", e.message); process.exit(2); });
