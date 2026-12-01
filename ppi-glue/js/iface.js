/* Interface analysis between two chains, plus the confidence scores used for
   co-folding models. Mirrors the reference Python implementation so results can
   be checked against it.

   References
     pDockQ   Bryant, Pozzati & Elofsson, Nat Commun 13:1265 (2022)
     pDockQ2  Zhu et al., Bioinformatics 39:btad424 (2023)
     ipSAE    Dunbrack, bioRxiv 2025.02.10.637595
     LIS      Kim et al., bioRxiv 2024.02.19.580970
     DockQ    Basu & Wallner, PLoS ONE 11:e0161879 (2016)
*/
(function (root) {
  "use strict";
  const Geom = root.Geom || require("./geom.js");

  const CONTACT = 5.0;      // heavy-atom contact
  const DOCKQ_CB = 8.0;     // CB-CB, used by the pDockQ family
  const HBOND = 3.5;        // donor-acceptor heavy atom
  const SALT = 4.0;
  const CLASH = 2.2;

  const DONOR_ANY = new Set(["N"]);
  const DONORS = {
    ARG: ["NE","NH1","NH2"], ASN: ["ND2"], GLN: ["NE2"], HIS: ["ND1","NE2"],
    LYS: ["NZ"], SER: ["OG"], THR: ["OG1"], TYR: ["OH"], TRP: ["NE1"], CYS: ["SG"],
  };
  const ACCEPT_ANY = new Set(["O","OXT"]);
  const ACCEPTORS = {
    ASP: ["OD1","OD2"], GLU: ["OE1","OE2"], ASN: ["OD1"], GLN: ["OE1"],
    HIS: ["ND1","NE2"], SER: ["OG"], THR: ["OG1"], TYR: ["OH"], MET: ["SD"],
  };
  const ANIONIC = { ASP: ["OD1","OD2"], GLU: ["OE1","OE2"] };
  const CATIONIC = { LYS: ["NZ"], ARG: ["NE","NH1","NH2"], HIS: ["ND1","NE2"] };

  const isDonor = (res, atom) =>
    (DONOR_ANY.has(atom) && res !== "PRO") || (DONORS[res] || []).includes(atom);
  const isAcceptor = (res, atom) =>
    ACCEPT_ANY.has(atom) || (ACCEPTORS[res] || []).includes(atom);
  const inSet = (table, res, atom) => (table[res] || []).includes(atom);

  function flatten(chain) {
    const xyz = [], radii = [], resIdx = [], names = [];
    chain.residues.forEach((r, k) => {
      for (let i = 0; i < r.xyz.length; i++) {
        xyz.push(r.xyz[i]); radii.push(Geom.vdw(r.elems[i]));
        resIdx.push(k); names.push(r.names[i]);
      }
    });
    return { xyz, radii, resIdx, names };
  }

  /** Buried SASA per residue for both chains, evaluated near the interface only. */
  function buriedSurface(fa, fb) {
    const all = fa.xyz.concat(fb.xyz);
    const allR = fa.radii.concat(fb.radii);
    const gAll = new Geom.Grid(all, 8);
    const gA = new Geom.Grid(fa.xyz, 8);
    const gB = new Geom.Grid(fb.xyz, 8);
    const reach = 2 * (1.9 + Geom.PROBE) + 0.5;
    const qa = [], qb = [];
    for (let i = 0; i < fa.xyz.length; i++) if (gB.near(fa.xyz[i], reach).length) qa.push(i);
    for (let i = 0; i < fb.xyz.length; i++) if (gA.near(fb.xyz[i], reach).length) qb.push(i);

    const aFree = Geom.sasa(qa, fa.xyz, fa.radii, gA);
    const bFree = Geom.sasa(qb, fb.xyz, fb.radii, gB);
    const aCplx = Geom.sasa(qa, all, allR, gAll);
    const bCplx = Geom.sasa(qb.map((i) => i + fa.xyz.length), all, allR, gAll);

    const perA = {}, perB = {};
    qa.forEach((i, k) => {
      const d = Math.max(0, aFree[k] - aCplx[k]);
      perA[fa.resIdx[i]] = (perA[fa.resIdx[i]] || 0) + d;
    });
    qb.forEach((i, k) => {
      const d = Math.max(0, bFree[k] - bCplx[k]);
      perB[fb.resIdx[i]] = (perB[fb.resIdx[i]] || 0) + d;
    });
    return { perA, perB };
  }

  /** Per-chain SASA of a single chain in isolation, by residue (for pocket work). */
  function chainSASA(chain) {
    const f = flatten(chain);
    const q = f.xyz.map((_, i) => i);
    const a = Geom.sasa(q, f.xyz, f.radii);
    const per = new Float64Array(chain.residues.length);
    q.forEach((i, k) => { per[f.resIdx[i]] += a[k]; });
    return per;
  }

  function analyse(chainA, chainB, opts) {
    opts = opts || {};
    const hasPLDDT = !!opts.hasPLDDT;
    const scale = opts.plddtScale || 1;
    const A = chainA.residues, B = chainB.residues;
    const fa = flatten(chainA), fb = flatten(chainB);

    const plddtA = A.map((r) => r.plddt * scale);
    const plddtB = B.map((r) => r.plddt * scale);

    // candidate residue pairs by CB distance, then exact atom distances
    const cbB = B.map((r) => r.cb);
    const gCB = new Geom.Grid(cbB, 10);
    const contacts = [], hbonds = [], salts = [], clashes = [], dockqPairs = [];
    const minDist = new Map();
    for (let i = 0; i < A.length; i++) {
      for (const j of gCB.near(A[i].cb, 20)) {
        const ra = A[i], rb = B[j];
        let dmin = Infinity;
        for (let p = 0; p < ra.xyz.length; p++) {
          for (let q = 0; q < rb.xyz.length; q++) {
            const d = Geom.dist(ra.xyz[p], rb.xyz[q]);
            if (d < dmin) dmin = d;
            if (d <= HBOND) {
              const an = ra.names[p], bn = rb.names[q];
              if ((isDonor(ra.resname, an) && isAcceptor(rb.resname, bn)) ||
                  (isAcceptor(ra.resname, an) && isDonor(rb.resname, bn))) {
                hbonds.push({ a: i, b: j, atomA: an, atomB: bn, dist: round(d, 2) });
              }
            }
            if (d <= SALT) {
              const an = ra.names[p], bn = rb.names[q];
              if ((inSet(ANIONIC, ra.resname, an) && inSet(CATIONIC, rb.resname, bn)) ||
                  (inSet(CATIONIC, ra.resname, an) && inSet(ANIONIC, rb.resname, bn))) {
                const key = i + "|" + j;
                const prev = minDist.get(key);
                if (!prev || d < prev.dist) minDist.set(key, { a: i, b: j, atomA: an, atomB: bn, dist: round(d, 2) });
              }
            }
            if (d < CLASH) clashes.push({ a: i, b: j, atomA: ra.names[p], atomB: rb.names[q], dist: round(d, 2) });
          }
        }
        if (dmin <= CONTACT) contacts.push({ a: i, b: j, dist: round(dmin, 2) });
        if (Geom.dist(ra.cb, rb.cb) <= DOCKQ_CB) dockqPairs.push([i, j]);
      }
    }
    for (const s of minDist.values()) salts.push(s);

    const bsa = buriedSurface(fa, fb);
    const ifaceA = new Set(contacts.map((c) => c.a));
    const ifaceB = new Set(contacts.map((c) => c.b));

    const dqA = [...new Set(dockqPairs.map((p) => p[0]))];
    const dqB = [...new Set(dockqPairs.map((p) => p[1]))];
    const plddtIface = hasPLDDT ? dqA.map((i) => plddtA[i]).concat(dqB.map((j) => plddtB[j])) : [];

    let bsaTotal = 0;
    for (const k in bsa.perA) bsaTotal += bsa.perA[k];
    for (const k in bsa.perB) bsaTotal += bsa.perB[k];

    const m = {
      nResiduesA: A.length, nResiduesB: B.length,
      nContacts: contacts.length,
      nInterfaceA: ifaceA.size, nInterfaceB: ifaceB.size,
      nHbonds: hbonds.length, nSaltBridges: salts.length, nClashes: clashes.length,
      bsaTotal: round(bsaTotal, 1), bsaPerSide: round(bsaTotal / 2, 1),
      nDockqContacts: dockqPairs.length,
    };
    if (hasPLDDT) {
      m.plddtA = round(mean(plddtA), 2);
      m.plddtB = round(mean(plddtB), 2);
      m.interfacePlddt = plddtIface.length ? round(mean(plddtIface), 2) : null;
      m.pdockq = round(pdockq(plddtIface, dockqPairs.length), 4);
    }

    // PAE-derived scores. pae must be indexed over chain A then chain B.
    if (opts.pae) {
      const pae = opts.pae, na = A.length, nb = B.length;
      if (pae.n === na + nb) {
        const inter = [];
        for (let i = 0; i < na; i++) for (let j = 0; j < nb; j++) {
          inter.push(pae.get(i, na + j), pae.get(na + j, i));
        }
        m.ipaeMean = round(mean(inter), 2);
        m.ipaeMin = round(Math.min(...inter), 2);
        if (dockqPairs.length) {
          m.ipaeInterface = round(mean(dockqPairs.map(([i, j]) =>
            (pae.get(i, na + j) + pae.get(na + j, i)) / 2)), 2);
        }
        const ips = ipsae(pae, na, nb);
        m.ipsae = round(ips.best, 4);
        m.ipsaeAB = round(ips.ab, 4);
        m.ipsaeBA = round(ips.ba, 4);
        m.lis = round(lis(pae, na, nb), 4);
        if (hasPLDDT && dockqPairs.length) {
          const p2 = pdockq2(dockqPairs, pae, plddtA, plddtB, na);
          m.pdockq2A = round(p2.A, 4);
          m.pdockq2B = round(p2.B, 4);
        }
      } else {
        m.paeMismatch = { expected: na + nb, got: pae.n };
      }
    }
    if (opts.scores) Object.assign(m, numericOnly(opts.scores));

    const table = (residues, per, key, other) => {
      const rows = [];
      residues.forEach((r, k) => {
        const area = per[k] || 0;
        const partners = [...new Set(contacts.filter((c) => c[key[0]] === k).map((c) => c[key[1]]))];
        if (!partners.length && area < 1) return;
        const kinds = [];
        if (hbonds.some((h) => h[key[0]] === k)) kinds.push("H-bond");
        if (salts.some((s) => s[key[0]] === k)) kinds.push("salt bridge");
        if (clashes.some((c) => c[key[0]] === k)) kinds.push("clash");
        rows.push({
          index: k, seqid: r.seqid, resname: r.resname, one: r.one,
          plddt: hasPLDDT ? round(r.plddt * scale, 1) : null,
          bsa: round(area, 1),
          partners: partners.map((p) => other.residues[p].resname + other.residues[p].seqid),
          interactions: kinds,
        });
      });
      return rows.sort((x, y) => y.bsa - x.bsa);
    };

    const ref = (chain, k) => ({ chain: chain.name, seqid: chain.residues[k].seqid,
                                 resname: chain.residues[k].resname, index: k });
    const expand = (list) => list.map((it) => Object.assign({}, it, {
      resA: ref(chainA, it.a), resB: ref(chainB, it.b) }));

    m.verdict = verdict(m);
    return {
      chainA: { name: chainA.name, length: A.length, sequence: chainA.sequence,
                plddt: hasPLDDT ? plddtA.map((v) => round(v, 1)) : null },
      chainB: { name: chainB.name, length: B.length, sequence: chainB.sequence,
                plddt: hasPLDDT ? plddtB.map((v) => round(v, 1)) : null },
      metrics: m,
      interface: { A: table(A, bsa.perA, ["a", "b"], chainB),
                   B: table(B, bsa.perB, ["b", "a"], chainA) },
      contacts: expand(contacts), hbonds: expand(hbonds),
      saltBridges: expand(salts), clashes: expand(clashes.slice(0, 300)),
      interfaceIndices: { A: [...ifaceA], B: [...ifaceB] },
      hasPLDDT, hasPAE: !!(opts.pae && !m.paeMismatch),
    };
  }

  /* ------------------------------------------------------------- scores */
  function pdockq(plddtIface, nContacts) {
    if (!nContacts || !plddtIface.length) return 0;
    const x = mean(plddtIface) * Math.log10(nContacts);
    return 0.724 / (1 + Math.exp(-0.052 * (x - 152.611))) + 0.018;
  }

  function pdockq2(pairs, pae, plddtA, plddtB, offB) {
    const d0 = 8.5;
    const side = (which) => {
      const idx = [...new Set(pairs.map((p) => which === "A" ? p[0] : p[1]))];
      const vals = pairs.map(([i, j]) => which === "A" ? pae.get(i, offB + j) : pae.get(offB + j, i));
      const pl = idx.map((k) => (which === "A" ? plddtA : plddtB)[k]);
      const x = mean(vals.map((v) => 1 / (1 + Math.pow(v / d0, 2)))) * mean(pl);
      return 1.31 / (1 + Math.exp(-0.075 * (x - 84.733))) + 0.005;
    };
    return { A: side("A"), B: side("B") };
  }

  const d0fn = (n) => Math.max(1, 1.24 * Math.cbrt(Math.max(n, 27) - 15) - 1.8);

  function ipsae(pae, na, nb, cutoff) {
    cutoff = cutoff || 10;
    const dir = (rowStart, rowEnd, colStart, colEnd) => {
      let best = 0;
      for (let i = rowStart; i < rowEnd; i++) {
        const vals = [];
        for (let j = colStart; j < colEnd; j++) {
          const v = pae.get(i, j);
          if (v < cutoff) vals.push(v);
        }
        if (!vals.length) continue;
        const d0 = d0fn(vals.length);
        const s = mean(vals.map((v) => 1 / (1 + Math.pow(v / d0, 2))));
        if (s > best) best = s;
      }
      return best;
    };
    const ab = dir(0, na, na, na + nb);
    const ba = dir(na, na + nb, 0, na);
    return { ab, ba, best: Math.max(ab, ba) };
  }

  function lis(pae, na, nb, cutoff) {
    cutoff = cutoff || 12;
    const block = (rs, re, cs, ce) => {
      const vals = [];
      for (let i = rs; i < re; i++) for (let j = cs; j < ce; j++) {
        const v = pae.get(i, j);
        if (v <= cutoff) vals.push((cutoff - v) / cutoff);
      }
      return vals.length ? mean(vals) : 0;
    };
    return (block(0, na, na, na + nb) + block(na, na + nb, 0, na)) / 2;
  }

  /** Plain-language read-out. Thresholds are the commonly quoted rules of thumb. */
  function verdict(m) {
    const notes = [];
    let score = 0, n = 0;
    if (m.iptm !== undefined && m.iptm !== null) {
      n++;
      if (m.iptm >= 0.8) { score += 2; notes.push(`ipTM ${m.iptm.toFixed(2)} is high (≥ 0.80): the model places the two chains confidently.`); }
      else if (m.iptm >= 0.6) { score += 1; notes.push(`ipTM ${m.iptm.toFixed(2)} is in the grey zone (0.60–0.80).`); }
      else notes.push(`ipTM ${m.iptm.toFixed(2)} is low (< 0.60): the relative placement of the chains is unreliable.`);
    }
    if (m.ipsae !== undefined) {
      n++;
      if (m.ipsae >= 0.6) { score += 2; notes.push(`ipSAE ${m.ipsae.toFixed(2)} is high: the interacting residues have low error between them.`); }
      else if (m.ipsae >= 0.3) { score += 1; notes.push(`ipSAE ${m.ipsae.toFixed(2)} is moderate.`); }
      else notes.push(`ipSAE ${m.ipsae.toFixed(2)} is low: little confident signal across the interface.`);
    }
    if (m.pdockq !== undefined) {
      n++;
      if (m.pdockq >= 0.5) { score += 2; notes.push(`pDockQ ${m.pdockq.toFixed(2)} ≥ 0.50: consistent with an acceptable or better interface model.`); }
      else if (m.pdockq >= 0.23) { score += 1; notes.push(`pDockQ ${m.pdockq.toFixed(2)} is intermediate (0.23–0.50).`); }
      else notes.push(`pDockQ ${m.pdockq.toFixed(2)} < 0.23: likely an incorrect interface, or none.`);
    }
    if (!m.nContacts) notes.push("The two chains make no contact in this model (nothing within 5 Å).");
    if (m.nClashes > 10) notes.push(`${m.nClashes} inter-chain atom pairs are closer than 2.2 Å, which is too close — inspect the model.`);
    let level;
    if (!n) { level = "na"; notes.push("No prediction confidence values are present, so only the geometry of the interface is described."); }
    else level = score / (2 * n) >= 0.75 ? "high" : score / (2 * n) >= 0.4 ? "medium" : "low";
    if (!m.nContacts) level = "low";
    return { level, notes };
  }

  function numericOnly(obj) {
    const out = {};
    for (const k in obj) {
      const v = obj[k];
      if (typeof v === "number" && Number.isFinite(v)) out[k] = v;
      else if (typeof v === "boolean") out[k] = v;
    }
    return out;
  }
  const mean = (a) => a.length ? a.reduce((x, y) => x + y, 0) / a.length : 0;
  const round = (v, n) => {
    const f = Math.pow(10, n);
    return Math.round(v * f) / f;
  };

  /**
   * How a ligand sits against two chains: which residues it touches on each,
   * and how much surface it buries. A molecule can only act as a glue if it
   * touches both.
   */
  function ligandContacts(ligand, chainA, chainB) {
    const side = (chain) => {
      const residues = [];
      let nAtoms = 0;
      chain.residues.forEach((r, k) => {
        let min = Infinity;
        for (const p of r.xyz) for (const q of ligand.xyz) {
          const d = Geom.dist(p, q);
          if (d < min) min = d;
          if (d <= CONTACT) nAtoms++;
        }
        if (min <= CONTACT) residues.push({ index: k, seqid: r.seqid, resname: r.resname,
                                            dist: Math.round(min * 100) / 100 });
      });
      return { chain: chain.name, residues, nResidues: residues.length, atomPairs: nAtoms };
    };
    const a = side(chainA), b = side(chainB);

    // surface of the ligand buried by each chain, and by both together
    const ligXYZ = ligand.xyz;
    const ligR = ligand.elems.map((e) => Geom.vdw(e));
    const q = ligXYZ.map((_, i) => i);
    const alone = Geom.sasa(q, ligXYZ, ligR);
    const fa = flatten(chainA), fb = flatten(chainB);
    const withBoth = Geom.sasa(q, ligXYZ.concat(fa.xyz, fb.xyz), ligR.concat(fa.radii, fb.radii));
    const sum = (arr) => arr.reduce((x, y) => x + y, 0);
    const free = sum(Array.from(alone));
    const bound = sum(Array.from(withBoth));
    return {
      A: a.nResidues, B: b.nResidues, detail: { A: a, B: b },
      bridging: a.nResidues > 0 && b.nResidues > 0,
      ligandSASAFree: Math.round(free * 10) / 10,
      ligandSASABound: Math.round(bound * 10) / 10,
      ligandBuriedFraction: free > 0 ? Math.round((1 - bound / free) * 1000) / 1000 : null,
    };
  }

  const api = { analyse, buriedSurface, chainSASA, flatten, ligandContacts,
                pdockq, pdockq2, ipsae, lis,
                verdict, CONTACT, HBOND, SALT, CLASH, DOCKQ_CB };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Iface = api;
})(typeof window !== "undefined" ? window : globalThis);
