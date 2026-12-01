/* Sequence alignment, structural superposition, and DockQ-style comparison of a
   model against a reference complex.

   DockQ: Basu & Wallner, PLoS ONE 11:e0161879 (2016).
   Fnat, LRMS and iRMS follow the CAPRI definitions used there.
*/
(function (root) {
  "use strict";
  const Geom = root.Geom || require("./geom.js");

  /* BLOSUM62-lite: identity scoring is enough for mapping the same protein
     between a model and its experimental structure. */
  function needlemanWunsch(s1, s2, opts) {
    opts = opts || {};
    const match = opts.match === undefined ? 2 : opts.match;
    const mismatch = opts.mismatch === undefined ? -1 : opts.mismatch;
    const gap = opts.gap === undefined ? -2 : opts.gap;
    const n = s1.length, m = s2.length;
    const score = new Int32Array((n + 1) * (m + 1));
    const ptr = new Uint8Array((n + 1) * (m + 1));   // 1 diag, 2 up, 3 left
    const at = (i, j) => i * (m + 1) + j;
    for (let i = 1; i <= n; i++) { score[at(i, 0)] = gap * i; ptr[at(i, 0)] = 2; }
    for (let j = 1; j <= m; j++) { score[at(0, j)] = gap * j; ptr[at(0, j)] = 3; }
    for (let i = 1; i <= n; i++) {
      for (let j = 1; j <= m; j++) {
        const d = score[at(i - 1, j - 1)] + (s1[i - 1] === s2[j - 1] ? match : mismatch);
        const u = score[at(i - 1, j)] + gap;
        const l = score[at(i, j - 1)] + gap;
        let best = d, p = 1;
        if (u > best) { best = u; p = 2; }
        if (l > best) { best = l; p = 3; }
        score[at(i, j)] = best; ptr[at(i, j)] = p;
      }
    }
    const pairs = [];
    let i = n, j = m;
    while (i > 0 || j > 0) {
      const p = ptr[at(i, j)];
      if (p === 1) { pairs.push([i - 1, j - 1]); i--; j--; }
      else if (p === 2) { i--; }
      else { j--; }
    }
    pairs.reverse();
    const identical = pairs.filter(([a, b]) => s1[a] === s2[b]).length;
    return { pairs, identity: pairs.length ? identical / pairs.length : 0,
             score: score[at(n, m)], aligned: pairs.length };
  }

  /** Map residues of two chains onto each other by sequence, keeping only identical pairs. */
  function mapChains(chainM, chainR) {
    const al = needlemanWunsch(chainM.sequence, chainR.sequence);
    const pairs = al.pairs.filter(([a, b]) => chainM.sequence[a] === chainR.sequence[b]);
    return { pairs, identity: al.identity, coverage: pairs.length / Math.max(1, chainR.length) };
  }

  const caOf = (res) => {
    const k = res.names.indexOf("CA");
    return k >= 0 ? res.xyz[k] : res.cb;
  };

  /**
   * Compare a two-chain model with a reference complex.
   * @returns Fnat, iRMS, LRMS, DockQ and the global CA RMSD after superposition.
   */
  function compare(model, reference) {
    const mapA = mapChains(model.A, reference.A);
    const mapB = mapChains(model.B, reference.B);
    if (mapA.pairs.length < 3 || mapB.pairs.length < 3) {
      return { error: "could not align the model to the reference structure by sequence" };
    }

    // --- Fnat: fraction of reference residue contacts (5 A heavy atom) reproduced
    const refContacts = contactSet(reference.A, reference.B);
    const modContacts = contactSet(model.A, model.B);
    const m2rA = new Map(mapA.pairs.map(([m, r]) => [m, r]));
    const m2rB = new Map(mapB.pairs.map(([m, r]) => [m, r]));
    let common = 0;
    for (const key of modContacts) {
      const [i, j] = key.split("|").map(Number);
      const ri = m2rA.get(i), rj = m2rB.get(j);
      if (ri !== undefined && rj !== undefined && refContacts.has(ri + "|" + rj)) common++;
    }
    const fnat = refContacts.size ? common / refContacts.size : 0;
    const fnonnat = modContacts.size ? 1 - common / modContacts.size : 0;

    // --- LRMS: superpose on the larger chain ("receptor"), measure the other
    const aIsReceptor = reference.A.length >= reference.B.length;
    const recMap = aIsReceptor ? mapA : mapB;
    const ligMap = aIsReceptor ? mapB : mapA;
    const recM = aIsReceptor ? model.A : model.B, recR = aIsReceptor ? reference.A : reference.B;
    const ligM = aIsReceptor ? model.B : model.A, ligR = aIsReceptor ? reference.B : reference.A;

    const recMob = recMap.pairs.map(([m]) => caOf(recM.residues[m]));
    const recTgt = recMap.pairs.map(([, r]) => caOf(recR.residues[r]));
    const fit = Geom.kabsch(recMob, recTgt);
    const ligMob = ligMap.pairs.map(([m]) => caOf(ligM.residues[m])).map(fit.apply);
    const ligTgt = ligMap.pairs.map(([, r]) => caOf(ligR.residues[r]));
    const lrms = Geom.rmsd(ligMob, ligTgt);

    // --- iRMS: superpose on interface residues of both chains together
    const ifaceRefA = new Set(), ifaceRefB = new Set();
    for (const key of refContacts) {
      const [i, j] = key.split("|").map(Number);
      ifaceRefA.add(i); ifaceRefB.add(j);
    }
    const iMob = [], iTgt = [];
    for (const [m, r] of mapA.pairs) if (ifaceRefA.has(r)) {
      iMob.push(caOf(model.A.residues[m])); iTgt.push(caOf(reference.A.residues[r]));
    }
    for (const [m, r] of mapB.pairs) if (ifaceRefB.has(r)) {
      iMob.push(caOf(model.B.residues[m])); iTgt.push(caOf(reference.B.residues[r]));
    }
    let irms = null;
    if (iMob.length >= 3) {
      const ifit = Geom.kabsch(iMob, iTgt);
      irms = Geom.rmsd(iMob.map(ifit.apply), iTgt);
    }

    // --- global CA RMSD over both chains after a single superposition
    const allMob = mapA.pairs.map(([m]) => caOf(model.A.residues[m]))
      .concat(mapB.pairs.map(([m]) => caOf(model.B.residues[m])));
    const allTgt = mapA.pairs.map(([, r]) => caOf(reference.A.residues[r]))
      .concat(mapB.pairs.map(([, r]) => caOf(reference.B.residues[r])));
    const gfit = Geom.kabsch(allMob, allTgt);
    const globalRmsd = Geom.rmsd(allMob.map(gfit.apply), allTgt);

    const scale = (x, d) => 1 / (1 + Math.pow(x / d, 2));
    const dockq = irms === null ? null : (fnat + scale(lrms, 8.5) + scale(irms, 1.5)) / 3;

    return {
      fnat: r3(fnat), fnonnat: r3(fnonnat), nativeContacts: refContacts.size,
      modelContacts: modContacts.size, commonContacts: common,
      lrms: r3(lrms), irms: irms === null ? null : r3(irms),
      globalRmsd: r3(globalRmsd), dockq: dockq === null ? null : r3(dockq),
      quality: dockq === null ? null : capriClass(dockq),
      identityA: r3(mapA.identity), identityB: r3(mapB.identity),
      alignedA: mapA.pairs.length, alignedB: mapB.pairs.length,
      receptor: aIsReceptor ? "A" : "B",
      transform: fit,
    };
  }

  function capriClass(dockq) {
    if (dockq >= 0.80) return "high";
    if (dockq >= 0.49) return "medium";
    if (dockq >= 0.23) return "acceptable";
    return "incorrect";
  }

  /**
   * Residue pairs in contact, as a set of "a|b" keys.
   * @param key "index" uses position within the chain (needed when mapping two
   *   different structures onto each other); "seqid" uses author numbering,
   *   which is what makes contact sets comparable between copies of the same
   *   complex or between models of one prediction job.
   */
  function contactSet(chainA, chainB, cutoff, key) {
    cutoff = cutoff || 5.0;
    const useSeqid = key === "seqid";
    const out = new Set();
    const cbB = chainB.residues.map((r) => r.cb);
    const g = new Geom.Grid(cbB, 10);
    chainA.residues.forEach((ra, i) => {
      for (const j of g.near(ra.cb, 20)) {
        const rb = chainB.residues[j];
        let hit = false;
        for (let p = 0; p < ra.xyz.length && !hit; p++)
          for (let q = 0; q < rb.xyz.length; q++)
            if (Geom.dist2(ra.xyz[p], rb.xyz[q]) <= cutoff * cutoff) { hit = true; break; }
        if (hit) out.add(useSeqid ? ra.seqid + "|" + rb.seqid : i + "|" + j);
      }
    });
    return out;
  }

  /**
   * Group models of the same complex by how similar their interfaces are.
   *
   * Two models land in the same cluster when their sets of contacting residue
   * pairs overlap by at least `threshold` (Jaccard). This is what distinguishes
   * genuinely different arrangements from the same arrangement sampled twice,
   * which matters when many seeds are run to explore alternative poses.
   *
   * @param models [{id, A, B}] chains already paired up
   * @returns clusters, largest first, each with a representative model
   */
  function clusterByContacts(models, threshold) {
    threshold = threshold === undefined ? 0.5 : threshold;
    // author numbering, so the sets are comparable between models
    const sets = models.map((m) => contactSet(m.A, m.B, 5.0, "seqid"));
    const jaccard = (a, b) => {
      if (!a.size && !b.size) return 1;
      let inter = 0;
      for (const k of a) if (b.has(k)) inter++;
      return inter / (a.size + b.size - inter);
    };
    const assigned = new Array(models.length).fill(-1);
    const clusters = [];
    for (let i = 0; i < models.length; i++) {
      if (assigned[i] >= 0) continue;
      const members = [i];
      assigned[i] = clusters.length;
      for (let j = i + 1; j < models.length; j++) {
        if (assigned[j] >= 0) continue;
        if (jaccard(sets[i], sets[j]) >= threshold) { assigned[j] = clusters.length; members.push(j); }
      }
      clusters.push(members);
    }
    const out = clusters.map((members, k) => {
      // representative: the member most similar to the rest of its cluster
      let best = members[0], bestScore = -1;
      for (const m of members) {
        const score = members.reduce((acc, n) => acc + (m === n ? 0 : jaccard(sets[m], sets[n])), 0);
        if (score > bestScore) { bestScore = score; best = m; }
      }
      const spread = [];
      for (const m of members) for (const n of members) if (m < n) spread.push(jaccard(sets[m], sets[n]));
      return {
        id: k + 1, size: members.length,
        members: members.map((m) => models[m].id !== undefined ? models[m].id : m),
        memberIndices: members,
        representative: models[best].id !== undefined ? models[best].id : best,
        representativeIndex: best,
        contactCount: sets[best].size,
        tightness: spread.length ? r3(spread.reduce((a, b) => a + b, 0) / spread.length) : 1,
      };
    });
    out.sort((a, b) => b.size - a.size);
    out.forEach((c, i) => { c.rank = i + 1; });
    return out;
  }

  /** How different two interfaces are, as a percentage of shared contacts. */
  function interfaceSimilarity(modelA, modelB) {
    const a = contactSet(modelA.A, modelA.B, 5.0, "seqid");
    const b = contactSet(modelB.A, modelB.B, 5.0, "seqid");
    let inter = 0;
    for (const k of a) if (b.has(k)) inter++;
    const union = a.size + b.size - inter;
    return { shared: inter, onlyFirst: a.size - inter, onlySecond: b.size - inter,
             jaccard: union ? r3(inter / union) : 1 };
  }

  const r3 = (v) => Math.round(v * 1000) / 1000;

  const api = { needlemanWunsch, mapChains, compare, contactSet, capriClass,
                clusterByContacts, interfaceSimilarity };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Align = api;
})(typeof window !== "undefined" ? window : globalThis);
