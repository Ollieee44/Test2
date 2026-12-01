/* Interface pocket detection and pharmacophore description.

   Grid-based detection in the spirit of LIGSITE (Hendlich et al., J Mol Graph
   Model 15:359, 1997): free grid points are scored by "protein-solvent-protein"
   events along seven axes, buried points are clustered, and each cluster is
   described by the residues lining it.

   A pocket that is lined by both chains is the interesting case for a molecular
   glue: a ligand bound there can touch both proteins at once.
*/
(function (root) {
  "use strict";
  const Geom = root.Geom || require("./geom.js");

  const HYDROPHOBIC = new Set(["ALA","VAL","LEU","ILE","MET","PHE","TRP","PRO","TYR","CYS","GLY"]);
  const AROMATIC = { PHE: ["CG","CD1","CD2","CE1","CE2","CZ"], TYR: ["CG","CD1","CD2","CE1","CE2","CZ"],
                     TRP: ["CD2","CE2","CE3","CZ2","CZ3","CH2"], HIS: ["CG","ND1","CD2","CE1","NE2"] };
  const DONORS = { ARG:["NE","NH1","NH2"], ASN:["ND2"], GLN:["NE2"], HIS:["ND1","NE2"], LYS:["NZ"],
                   SER:["OG"], THR:["OG1"], TYR:["OH"], TRP:["NE1"], CYS:["SG"] };
  const ACCEPTORS = { ASP:["OD1","OD2"], GLU:["OE1","OE2"], ASN:["OD1"], GLN:["OE1"],
                      HIS:["ND1","NE2"], SER:["OG"], THR:["OG1"], TYR:["OH"], MET:["SD"] };
  const CATION = { LYS:["NZ"], ARG:["NE","NH1","NH2"], HIS:["ND1","NE2"] };
  const ANION = { ASP:["OD1","OD2"], GLU:["OE1","OE2"] };

  // seven scan directions: three axes and four body diagonals
  const DIRS = [[1,0,0],[0,1,0],[0,0,1],[1,1,1],[1,1,-1],[1,-1,1],[-1,1,1]]
    .map((d) => { const n = Math.hypot(d[0], d[1], d[2]); return d.map((v) => v / n); });

  /**
   * @param chains        array of chains whose atoms bound the pockets
   * @param opts.spacing  grid spacing in A (default 0.9)
   * @param opts.minPSP   buriedness threshold, 0-7 (default 4)
   * @param opts.focus    optional {centre, radius} to restrict the search
   * @param opts.minVolume smallest pocket to report, A^3 (default 60)
   */
  function detect(chains, opts) {
    opts = opts || {};
    const spacing = opts.spacing || 0.9;
    const minPSP = opts.minPSP === undefined ? 4 : opts.minPSP;
    const minVolume = opts.minVolume === undefined ? 60 : opts.minVolume;
    // Shallow grooves on a large interface flood-fill into one blob; anything
    // bigger than this is re-cut at a stricter buriedness threshold.
    const maxVolume = opts.maxVolume === undefined ? 1200 : opts.maxVolume;

    const atoms = [];
    chains.forEach((ch, ci) => ch.residues.forEach((r, ri) => {
      for (let i = 0; i < r.xyz.length; i++) {
        atoms.push({ xyz: r.xyz[i], r: Geom.vdw(r.elems[i]), chain: ci, res: ri,
                     name: r.names[i], resname: r.resname, seqid: r.seqid,
                     chainName: ch.name, elem: r.elems[i] });
      }
    }));
    if (!atoms.length) return { pockets: [], spacing };

    const pts = atoms.map((a) => a.xyz);
    const grid = new Geom.Grid(pts, 6);

    // bounding box, optionally restricted to a focus sphere
    let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    if (opts.focus) {
      for (let d = 0; d < 3; d++) {
        lo[d] = opts.focus.centre[d] - opts.focus.radius;
        hi[d] = opts.focus.centre[d] + opts.focus.radius;
      }
    } else {
      for (const p of pts) for (let d = 0; d < 3; d++) {
        if (p[d] < lo[d]) lo[d] = p[d];
        if (p[d] > hi[d]) hi[d] = p[d];
      }
      for (let d = 0; d < 3; d++) { lo[d] -= 3; hi[d] += 3; }
    }
    const dims = [0, 1, 2].map((d) => Math.max(1, Math.ceil((hi[d] - lo[d]) / spacing)));
    const nTotal = dims[0] * dims[1] * dims[2];
    if (nTotal > 40e6) return { pockets: [], spacing, error: "region too large to scan" };

    const idx = (i, j, k) => (i * dims[1] + j) * dims[2] + k;
    const posOf = (i, j, k) => [lo[0] + i * spacing, lo[1] + j * spacing, lo[2] + k * spacing];

    /* 1. occupancy. Rather than testing every grid point against nearby atoms,
       stamp each atom's sphere onto the grid: one pass over atoms, no searching.
       Two shells are kept - the solvent-excluded volume (vdW + half a probe),
       used to decide which points are free, and the bare vdW + 0.7 A shell used
       as the "solid" wall for the buriedness scan. */
    const probe = 1.4;
    const occFree = new Uint8Array(nTotal);   // inside vdW + probe/2
    const occWall = new Uint8Array(nTotal);   // inside vdW + 0.7
    const stamp = (target, centre, radius) => {
      const r2 = radius * radius;
      const i0 = Math.max(0, Math.floor((centre[0] - radius - lo[0]) / spacing));
      const i1 = Math.min(dims[0] - 1, Math.ceil((centre[0] + radius - lo[0]) / spacing));
      const j0 = Math.max(0, Math.floor((centre[1] - radius - lo[1]) / spacing));
      const j1 = Math.min(dims[1] - 1, Math.ceil((centre[1] + radius - lo[1]) / spacing));
      const k0 = Math.max(0, Math.floor((centre[2] - radius - lo[2]) / spacing));
      const k1 = Math.min(dims[2] - 1, Math.ceil((centre[2] + radius - lo[2]) / spacing));
      for (let i = i0; i <= i1; i++) {
        const dx = lo[0] + i * spacing - centre[0], dx2 = dx * dx;
        for (let j = j0; j <= j1; j++) {
          const dy = lo[1] + j * spacing - centre[1], dxy2 = dx2 + dy * dy;
          if (dxy2 > r2) continue;
          for (let k = k0; k <= k1; k++) {
            const dz = lo[2] + k * spacing - centre[2];
            if (dxy2 + dz * dz <= r2) target[idx(i, j, k)] = 1;
          }
        }
      }
    };
    for (const a of atoms) {
      stamp(occFree, a.xyz, a.r + probe * 0.5);
      stamp(occWall, a.xyz, a.r + 0.7);
    }

    const free = new Uint8Array(nTotal);
    for (let i = 0; i < dims[0]; i++)
      for (let j = 0; j < dims[1]; j++)
        for (let k = 0; k < dims[2]; k++) {
          const at = idx(i, j, k);
          if (occFree[at]) continue;
          if (opts.focus && Geom.dist(posOf(i, j, k), opts.focus.centre) > opts.focus.radius) continue;
          free[at] = 1;
        }

    /* 2. buriedness. Walk the occupancy grid in integer steps along seven
       directions and count those that hit protein on both sides. */
    const psp = new Uint8Array(nTotal);
    const maxSteps = Math.ceil(12 / spacing);
    const STEPS = DIRS.map((d) => {
      // integer lattice steps approximating each direction
      const scale = 1 / Math.max(Math.abs(d[0]), Math.abs(d[1]), Math.abs(d[2]));
      return [Math.round(d[0] * scale), Math.round(d[1] * scale), Math.round(d[2] * scale)];
    });
    for (let i = 0; i < dims[0]; i++)
      for (let j = 0; j < dims[1]; j++)
        for (let k = 0; k < dims[2]; k++) {
          const at = idx(i, j, k);
          if (!free[at]) continue;
          let count = 0;
          for (const st of STEPS) {
            let fwd = false;
            for (let s = 1; s <= maxSteps; s++) {
              const x = i + st[0] * s, y = j + st[1] * s, z = k + st[2] * s;
              if (x < 0 || y < 0 || z < 0 || x >= dims[0] || y >= dims[1] || z >= dims[2]) break;
              if (occWall[idx(x, y, z)]) { fwd = true; break; }
            }
            if (!fwd) continue;
            for (let s = 1; s <= maxSteps; s++) {
              const x = i - st[0] * s, y = j - st[1] * s, z = k - st[2] * s;
              if (x < 0 || y < 0 || z < 0 || x >= dims[0] || y >= dims[1] || z >= dims[2]) break;
              if (occWall[idx(x, y, z)]) { count++; break; }
            }
          }
          psp[at] = count;
        }

    // 3. cluster buried points into pockets (6-connected flood fill)
    const seen = new Uint8Array(nTotal);
    const clusters = [];
    const stack = [];
    for (let i = 0; i < dims[0]; i++)
      for (let j = 0; j < dims[1]; j++)
        for (let k = 0; k < dims[2]; k++) {
          const at = idx(i, j, k);
          if (seen[at] || !free[at] || psp[at] < minPSP) continue;
          const cell = [];
          stack.length = 0;
          stack.push([i, j, k]);
          seen[at] = 1;
          while (stack.length) {
            const [x, y, z] = stack.pop();
            cell.push([x, y, z]);
            const nbrs = [[x+1,y,z],[x-1,y,z],[x,y+1,z],[x,y-1,z],[x,y,z+1],[x,y,z-1]];
            for (const [a, b, c] of nbrs) {
              if (a < 0 || b < 0 || c < 0 || a >= dims[0] || b >= dims[1] || c >= dims[2]) continue;
              const n = idx(a, b, c);
              if (seen[n] || !free[n] || psp[n] < minPSP) continue;
              seen[n] = 1;
              stack.push([a, b, c]);
            }
          }
          if (cell.length * Math.pow(spacing, 3) >= minVolume) {
            for (const sub of splitLarge(cell, psp, idx, dims, spacing, minPSP, maxVolume, minVolume)) {
              clusters.push(sub);
            }
          }
        }

    // 4. describe each pocket
    const pockets = clusters.map((cell, n) => {
      const points = cell.map(([i, j, k]) => posOf(i, j, k));
      const centre = Geom.centroid(points);
      const volume = cell.length * Math.pow(spacing, 3);
      const buriedness = mean(cell.map(([i, j, k]) => psp[idx(i, j, k)])) / 7;

      // lining atoms: within 5 A of any pocket point
      const pg = new Geom.Grid(points, 4);
      const lining = [];
      atoms.forEach((a, ai) => { if (pg.near(a.xyz, 5.0).length) lining.push(ai); });
      const liningResidues = new Map();
      let hydroAtoms = 0, polarAtoms = 0;
      const features = { donor: [], acceptor: [], cation: [], anion: [], hydrophobic: [], aromatic: [] };
      for (const ai of lining) {
        const a = atoms[ai];
        const key = a.chainName + "|" + a.seqid;
        if (!liningResidues.has(key)) {
          liningResidues.set(key, { chain: a.chainName, chainIndex: a.chain, seqid: a.seqid,
                                    resname: a.resname, resIndex: a.res, atoms: 0 });
        }
        liningResidues.get(key).atoms++;
        if (a.elem === "C" || a.elem === "S") hydroAtoms++; else polarAtoms++;
        if ((DONORS[a.resname] || []).includes(a.name) || (a.name === "N" && a.resname !== "PRO")) features.donor.push(a.xyz);
        if ((ACCEPTORS[a.resname] || []).includes(a.name) || a.name === "O") features.acceptor.push(a.xyz);
        if ((CATION[a.resname] || []).includes(a.name)) features.cation.push(a.xyz);
        if ((ANION[a.resname] || []).includes(a.name)) features.anion.push(a.xyz);
        if ((AROMATIC[a.resname] || []).includes(a.name)) features.aromatic.push(a.xyz);
        if (a.elem === "C" && HYDROPHOBIC.has(a.resname) && !["C","CA","N","O"].includes(a.name)) features.hydrophobic.push(a.xyz);
      }
      const byChain = {};
      for (const r of liningResidues.values()) byChain[r.chain] = (byChain[r.chain] || 0) + 1;
      const chainNames = Object.keys(byChain);
      const spanning = chainNames.length > 1;
      // how evenly the two chains line the pocket (1 = perfectly shared)
      let balance = 0;
      if (spanning) {
        const counts = chainNames.map((c) => byChain[c]).sort((a, b) => b - a);
        balance = counts[1] / counts[0];
      }
      return {
        id: n + 1, centre, volume: r1(volume), nPoints: cell.length,
        buriedness: r3(buriedness),
        hydrophobicFraction: r3(hydroAtoms / Math.max(1, hydroAtoms + polarAtoms)),
        residues: [...liningResidues.values()].sort((a, b) => b.atoms - a.atoms),
        byChain, spanning, balance: r3(balance),
        features: {
          donor: cluster(features.donor), acceptor: cluster(features.acceptor),
          cation: cluster(features.cation), anion: cluster(features.anion),
          hydrophobic: cluster(features.hydrophobic), aromatic: cluster(features.aromatic),
        },
        points,
        extent: extent(points),
      };
    });

    pockets.forEach((p) => { p.glueScore = glueScore(p); });
    pockets.sort((a, b) => b.glueScore - a.glueScore);
    pockets.forEach((p, i) => { p.rank = i + 1; });
    return { pockets, spacing, nAtoms: atoms.length };
  }

  /**
   * Re-cluster an over-large cavity at increasing buriedness until its parts are
   * a sensible size. Deeper sub-pockets separate out; the shallow connecting
   * surface drops away. If nothing separates, the original cavity is kept.
   */
  function splitLarge(cell, psp, idx, dims, spacing, minPSP, maxVolume, minVolume) {
    const vol = (n) => n * Math.pow(spacing, 3);
    if (vol(cell.length) <= maxVolume) return [cell];
    for (let threshold = minPSP + 1; threshold <= 7; threshold++) {
      const inSet = new Set(cell.map(([i, j, k]) => idx(i, j, k)));
      const keep = new Set();
      for (const [i, j, k] of cell) {
        const at = idx(i, j, k);
        if (psp[at] >= threshold) keep.add(at);
      }
      if (!keep.size) break;
      const seen = new Set();
      const parts = [];
      for (const [i, j, k] of cell) {
        const at = idx(i, j, k);
        if (!keep.has(at) || seen.has(at)) continue;
        const part = [];
        const stack = [[i, j, k]];
        seen.add(at);
        while (stack.length) {
          const [x, y, z] = stack.pop();
          part.push([x, y, z]);
          for (const [a, b, c] of [[x+1,y,z],[x-1,y,z],[x,y+1,z],[x,y-1,z],[x,y,z+1],[x,y,z-1]]) {
            if (a < 0 || b < 0 || c < 0 || a >= dims[0] || b >= dims[1] || c >= dims[2]) continue;
            const n = idx(a, b, c);
            if (!inSet.has(n) || !keep.has(n) || seen.has(n)) continue;
            seen.add(n);
            stack.push([a, b, c]);
          }
        }
        if (vol(part.length) >= minVolume) parts.push(part);
      }
      const ok = parts.length && parts.every((p) => vol(p.length) <= maxVolume);
      if (ok) return parts;
      if (parts.length > 1 && threshold === 7) return parts;
    }
    return [cell];
  }

  /**
   * How promising a pocket looks for a molecule that bridges two chains.
   * Deliberately simple and transparent: size in a druggable band, buriedness,
   * and how evenly the two chains contribute. Not a trained predictor.
   */
  function glueScore(p) {
    if (!p.spanning) return 0.1 * Math.min(1, p.volume / 300) * p.buriedness;
    const sizeTerm = p.volume < 100 ? p.volume / 100
      : p.volume <= 900 ? 1
      : Math.max(0.3, 900 / p.volume);
    const shareTerm = 0.35 + 0.65 * p.balance;
    const hydroTerm = 0.6 + 0.4 * (1 - Math.abs(p.hydrophobicFraction - 0.65) / 0.65);
    return r3(sizeTerm * shareTerm * p.buriedness * hydroTerm);
  }

  /** Describe a pocket in words, for the report. */
  function describe(p, names) {
    const label = (c) => (names && names[c]) || ("chain " + c);
    const parts = [];
    parts.push(`${Math.round(p.volume)} Å³, ${pct(p.buriedness)} enclosed`);
    if (p.spanning) {
      const cs = Object.keys(p.byChain);
      parts.push(`lined by both ${label(cs[0])} (${p.byChain[cs[0]]} residues) and ${label(cs[1])} (${p.byChain[cs[1]]})`);
    } else {
      const c = Object.keys(p.byChain)[0];
      parts.push(`lined only by ${label(c)}`);
    }
    parts.push(`${pct(p.hydrophobicFraction)} of lining atoms are carbon or sulfur`);
    const f = p.features;
    const counts = [];
    if (f.donor.length) counts.push(`${f.donor.length} H-bond donor site${s(f.donor.length)}`);
    if (f.acceptor.length) counts.push(`${f.acceptor.length} acceptor site${s(f.acceptor.length)}`);
    if (f.aromatic.length) counts.push(`${f.aromatic.length} aromatic ring${s(f.aromatic.length)}`);
    if (f.cation.length) counts.push(`${f.cation.length} positive centre${s(f.cation.length, "s")}`);
    if (f.anion.length) counts.push(`${f.anion.length} negative centre${s(f.anion.length, "s")}`);
    if (counts.length) parts.push(counts.join(", "));
    return parts.join("; ");
  }

  /** Fraction of a ligand's atoms that fall inside a pocket (for validation). */
  function ligandOverlap(pocket, ligand, tol) {
    tol = tol === undefined ? 2.0 : tol;
    const g = new Geom.Grid(pocket.points, 4);
    let inside = 0;
    for (const p of ligand.xyz) if (g.near(p, tol).length) inside++;
    return { fraction: r3(inside / Math.max(1, ligand.xyz.length)), inside,
             total: ligand.xyz.length,
             centreDistance: r3(Geom.dist(pocket.centre, Geom.centroid(ligand.xyz))) };
  }

  /* group nearby feature points so the pharmacophore is a handful of sites,
     not every atom */
  function cluster(points, radius) {
    radius = radius || 2.5;
    const out = [];
    for (const p of points) {
      let hit = null;
      for (const c of out) if (Geom.dist(c.centre, p) < radius) { hit = c; break; }
      if (hit) {
        hit.n++;
        for (let d = 0; d < 3; d++) hit.centre[d] += (p[d] - hit.centre[d]) / hit.n;
      } else out.push({ centre: p.slice(), n: 1 });
    }
    return out;
  }

  function extent(points) {
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (const p of points) for (let d = 0; d < 3; d++) {
      if (p[d] < lo[d]) lo[d] = p[d];
      if (p[d] > hi[d]) hi[d] = p[d];
    }
    const dims = [0, 1, 2].map((d) => r1(hi[d] - lo[d])).sort((a, b) => b - a);
    return { longest: dims[0], middle: dims[1], shortest: dims[2] };
  }

  const mean = (a) => a.length ? a.reduce((x, y) => x + y, 0) / a.length : 0;
  const r1 = (v) => Math.round(v * 10) / 10;
  const r3 = (v) => Math.round(v * 1000) / 1000;
  const pct = (v) => Math.round(v * 100) + "%";
  const s = (n, suffix) => n === 1 ? "" : (suffix || "s");

  const api = { detect, describe, glueScore, ligandOverlap };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Pockets = api;
})(typeof window !== "undefined" ? window : globalThis);
