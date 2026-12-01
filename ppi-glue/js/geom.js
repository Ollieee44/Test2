/* Vector helpers, a uniform grid for neighbour search, and Shrake-Rupley SASA. */
(function (root) {
  "use strict";

  const VDW = { C: 1.70, N: 1.55, O: 1.52, S: 1.80, SE: 1.90, P: 1.80, F: 1.47,
                CL: 1.75, BR: 1.85, I: 1.98, H: 1.20, B: 1.92, SI: 2.10 };
  const DEFAULT_VDW = 1.80;
  const PROBE = 1.4;

  const vdw = (el) => VDW[el] !== undefined ? VDW[el] : DEFAULT_VDW;

  function dist2(a, b) {
    const dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
    return dx * dx + dy * dy + dz * dz;
  }
  const dist = (a, b) => Math.sqrt(dist2(a, b));

  /** Uniform grid over points; query returns indices within `r` of a position. */
  function Grid(points, cell) {
    this.cell = cell;
    this.points = points;
    this.map = new Map();
    this.lo = [Infinity, Infinity, Infinity];
    for (const p of points) for (let d = 0; d < 3; d++) if (p[d] < this.lo[d]) this.lo[d] = p[d];
    if (!points.length) this.lo = [0, 0, 0];
    for (let i = 0; i < points.length; i++) {
      const key = this._key(points[i]);
      const b = this.map.get(key);
      if (b) b.push(i); else this.map.set(key, [i]);
    }
  }
  Grid.prototype._ix = function (p) {
    return [Math.floor((p[0] - this.lo[0]) / this.cell),
            Math.floor((p[1] - this.lo[1]) / this.cell),
            Math.floor((p[2] - this.lo[2]) / this.cell)];
  };
  Grid.prototype._key = function (p) {
    const i = this._ix(p);
    return i[0] + "," + i[1] + "," + i[2];
  };
  Grid.prototype.near = function (pos, r) {
    const out = [];
    const span = Math.ceil(r / this.cell);
    const c = this._ix(pos);
    const r2 = r * r;
    for (let dx = -span; dx <= span; dx++)
      for (let dy = -span; dy <= span; dy++)
        for (let dz = -span; dz <= span; dz++) {
          const b = this.map.get((c[0] + dx) + "," + (c[1] + dy) + "," + (c[2] + dz));
          if (!b) continue;
          for (const i of b) if (dist2(this.points[i], pos) <= r2) out.push(i);
        }
    return out;
  };

  /** Fibonacci sphere, matching the Python reference implementation. */
  function sphere(n) {
    const pts = new Array(n);
    const golden = Math.PI * (1 + Math.sqrt(5));
    for (let i = 0; i < n; i++) {
      const k = i + 0.5;
      const phi = Math.acos(1 - 2 * k / n);
      const theta = golden * k;
      pts[i] = [Math.cos(theta) * Math.sin(phi), Math.sin(theta) * Math.sin(phi), Math.cos(phi)];
    }
    return pts;
  }
  const SPHERE = sphere(96);

  /**
   * Solvent-accessible surface area per queried atom.
   * @param query indices into xyz that we want areas for
   * @param xyz   all atom positions in the environment
   * @param radii van der Waals radius per environment atom
   */
  function sasa(query, xyz, radii, grid) {
    const out = new Float64Array(query.length);
    if (!xyz.length) return out;
    let maxR = 0;
    for (const r of radii) if (r > maxR) maxR = r;
    const g = grid || new Grid(xyz, Math.max(4, 2 * (maxR + PROBE)));
    for (let q = 0; q < query.length; q++) {
      const i = query[q];
      const c = xyz[i], ri = radii[i] + PROBE;
      const reach = ri + maxR + PROBE;
      const nb = g.near(c, reach).filter((j) => j !== i);
      let exposed = 0;
      for (const u of SPHERE) {
        const px = c[0] + u[0] * ri, py = c[1] + u[1] * ri, pz = c[2] + u[2] * ri;
        let buried = false;
        for (const j of nb) {
          const o = xyz[j], rj = radii[j] + PROBE;
          const dx = px - o[0], dy = py - o[1], dz = pz - o[2];
          if (dx * dx + dy * dy + dz * dz < rj * rj) { buried = true; break; }
        }
        if (!buried) exposed++;
      }
      out[q] = (exposed / SPHERE.length) * 4 * Math.PI * ri * ri;
    }
    return out;
  }

  /* ----------------------------------------------- superposition (Kabsch) */
  function kabsch(mobile, target) {
    const n = mobile.length;
    const cm = centroid(mobile), ct = centroid(target);
    const cov = [[0,0,0],[0,0,0],[0,0,0]];
    for (let i = 0; i < n; i++) {
      const a = [mobile[i][0]-cm[0], mobile[i][1]-cm[1], mobile[i][2]-cm[2]];
      const b = [target[i][0]-ct[0], target[i][1]-ct[1], target[i][2]-ct[2]];
      for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) cov[r][c] += a[r] * b[c];
    }
    const R = polarRotation(cov);
    return { rot: R, cm, ct,
      apply: (p) => {
        const v = [p[0]-cm[0], p[1]-cm[1], p[2]-cm[2]];
        return [
          R[0][0]*v[0] + R[1][0]*v[1] + R[2][0]*v[2] + ct[0],
          R[0][1]*v[0] + R[1][1]*v[1] + R[2][1]*v[2] + ct[1],
          R[0][2]*v[0] + R[1][2]*v[1] + R[2][2]*v[2] + ct[2],
        ];
      } };
  }

  /* Rotation from the covariance matrix by iterated polar decomposition:
     R_{k+1} = (R_k + R_k^-T)/2 converges to the orthogonal factor. No SVD needed. */
  function polarRotation(cov) {
    let R = cov.map((r) => r.slice());
    for (let it = 0; it < 60; it++) {
      const inv = invert3(R);
      if (!inv) break;
      let delta = 0;
      const next = [[0,0,0],[0,0,0],[0,0,0]];
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
        next[i][j] = 0.5 * (R[i][j] + inv[j][i]);     // inv transposed
        delta += Math.abs(next[i][j] - R[i][j]);
      }
      R = next;
      if (delta < 1e-12) break;
    }
    if (det3(R) < 0) for (let i = 0; i < 3; i++) R[i][2] = -R[i][2];
    return R;
  }

  function det3(m) {
    return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
         - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
         + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);
  }
  function invert3(m) {
    const d = det3(m);
    if (Math.abs(d) < 1e-12) return null;
    const c = [
      [ (m[1][1]*m[2][2]-m[1][2]*m[2][1]), -(m[0][1]*m[2][2]-m[0][2]*m[2][1]),  (m[0][1]*m[1][2]-m[0][2]*m[1][1]) ],
      [-(m[1][0]*m[2][2]-m[1][2]*m[2][0]),  (m[0][0]*m[2][2]-m[0][2]*m[2][0]), -(m[0][0]*m[1][2]-m[0][2]*m[1][0]) ],
      [ (m[1][0]*m[2][1]-m[1][1]*m[2][0]), -(m[0][0]*m[2][1]-m[0][1]*m[2][0]),  (m[0][0]*m[1][1]-m[0][1]*m[1][0]) ],
    ];
    return c.map((row) => row.map((v) => v / d));
  }

  function centroid(pts) {
    const c = [0, 0, 0];
    for (const p of pts) { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; }
    const n = pts.length || 1;
    return [c[0] / n, c[1] / n, c[2] / n];
  }

  function rmsd(a, b) {
    let s = 0;
    for (let i = 0; i < a.length; i++) s += dist2(a[i], b[i]);
    return Math.sqrt(s / Math.max(1, a.length));
  }

  const api = { VDW, PROBE, vdw, dist, dist2, Grid, sphere, SPHERE, sasa,
                kabsch, rmsd, centroid, det3 };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Geom = api;
})(typeof window !== "undefined" ? window : globalThis);
