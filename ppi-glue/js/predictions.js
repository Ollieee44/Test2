/* Reading prediction output files: structures, PAE matrices and score files
   from Boltz-1/2, Chai-1, ColabFold, AlphaFold 2/3 and the AlphaFold Server.

   Zip and NumPy .npz archives are unpacked with fflate, which the page loads
   alongside 3Dmol. NumPy .npy arrays are decoded here directly.
*/
(function (root) {
  "use strict";

  const STRUCT_RE = /\.(pdb|cif|mmcif|ent)$/i;
  const PAE_RE = /(pae|predicted_aligned_error|confidence|scores|summary_confidences|full_data)/i;

  /** A PAE matrix with a get(i, j) accessor, whatever the source layout. */
  function Matrix(values, n) {
    this.values = values;
    this.n = n;
  }
  Matrix.prototype.get = function (i, j) { return this.values[i * this.n + j]; };
  Matrix.prototype.row = function (i) { return this.values.subarray
    ? this.values.subarray(i * this.n, (i + 1) * this.n)
    : this.values.slice(i * this.n, (i + 1) * this.n); };

  function matrixFromNested(nested) {
    const n = nested.length;
    const flat = new Float32Array(n * n);
    for (let i = 0; i < n; i++) {
      const row = nested[i];
      if (!row || row.length !== n) return null;
      for (let j = 0; j < n; j++) flat[i * n + j] = row[j];
    }
    return new Matrix(flat, n);
  }

  function matrixFromFlat(flat, n) {
    if (flat.length !== n * n) return null;
    return new Matrix(flat instanceof Float32Array ? flat : Float32Array.from(flat), n);
  }

  /* -------------------------------------------------------------- NumPy */
  function parseNpy(buffer) {
    const bytes = new Uint8Array(buffer);
    const magic = String.fromCharCode(...bytes.slice(1, 6));
    if (magic !== "NUMPY") throw new Error("not a .npy file");
    const major = bytes[6];
    const headerLen = major === 1
      ? new DataView(buffer).getUint16(8, true)
      : new DataView(buffer).getUint32(8, true);
    const headerStart = major === 1 ? 10 : 12;
    const header = new TextDecoder().decode(bytes.slice(headerStart, headerStart + headerLen));
    const descr = (header.match(/'descr':\s*'([^']+)'/) || [])[1] || "<f4";
    const fortran = /'fortran_order':\s*True/.test(header);
    const shapeText = (header.match(/'shape':\s*\(([^)]*)\)/) || [])[1] || "";
    const shape = shapeText.split(",").map((s) => s.trim()).filter(Boolean).map(Number);
    const dataStart = headerStart + headerLen;
    const count = shape.reduce((a, b) => a * b, 1);
    const little = descr[0] !== ">";
    const type = descr.slice(1);
    let out;
    const dv = new DataView(buffer, dataStart);
    if (type === "f4") out = readTyped(dv, count, 4, (o) => dv.getFloat32(o, little));
    else if (type === "f8") out = readTyped(dv, count, 8, (o) => dv.getFloat64(o, little));
    else if (type === "f2") out = readTyped(dv, count, 2, (o) => halfToFloat(dv.getUint16(o, little)));
    else if (type === "i8") out = readTyped(dv, count, 8, (o) => Number(dv.getBigInt64(o, little)));
    else if (type === "i4") out = readTyped(dv, count, 4, (o) => dv.getInt32(o, little));
    else if (type === "u1") out = readTyped(dv, count, 1, (o) => dv.getUint8(o));
    else throw new Error(`unsupported NumPy type ${descr}`);
    if (fortran && shape.length === 2) {
      const [r, c] = shape;
      const t = new Float32Array(count);
      for (let i = 0; i < r; i++) for (let j = 0; j < c; j++) t[i * c + j] = out[j * r + i];
      out = t;
    }
    return { data: out, shape };
  }

  function readTyped(dv, count, size, read) {
    const out = new Float32Array(count);
    for (let i = 0; i < count; i++) out[i] = read(i * size);
    return out;
  }
  function halfToFloat(h) {
    const s = (h & 0x8000) >> 15, e = (h & 0x7c00) >> 10, f = h & 0x03ff;
    if (e === 0) return (s ? -1 : 1) * Math.pow(2, -14) * (f / 1024);
    if (e === 0x1f) return f ? NaN : (s ? -Infinity : Infinity);
    return (s ? -1 : 1) * Math.pow(2, e - 15) * (1 + f / 1024);
  }

  /** .npz is a zip of .npy members. */
  function parseNpz(buffer, fflate) {
    const files = fflate.unzipSync(new Uint8Array(buffer));
    const out = {};
    for (const [name, data] of Object.entries(files)) {
      const key = name.replace(/\.npy$/i, "");
      try { out[key] = parseNpy(data.buffer.slice(data.byteOffset, data.byteOffset + data.byteLength)); }
      catch (e) { /* skip members we cannot read */ }
    }
    return out;
  }

  /* ------------------------------------------------------- score files */
  /**
   * Pull a PAE matrix and any scalar confidence scores out of a parsed file.
   * Handles the shapes used by each tool:
   *   AlphaFold DB / AF2        {predicted_aligned_error: [[...]], ptm, iptm}
   *   AlphaFold 3 / AF Server   {pae: [[...]]}, summary file has ptm/iptm/ranking_score
   *   ColabFold                 {pae: [[...]], ptm, iptm}
   *   Boltz                     pae_*.npz with key "pae"; confidence_*.json
   *   Chai-1                    scores.model_idx_*.npz (no PAE)
   */
  function fromJSON(obj, filename) {
    let data = obj;
    if (Array.isArray(data)) data = data[0] || {};
    const scores = {};
    const scalarKeys = {
      iptm: ["iptm", "interface_ptm", "chain_pair_iptm_global"],
      ptm: ["ptm", "predicted_tm_score"],
      rankingScore: ["ranking_score", "ranking_confidence", "aggregate_score"],
      confidenceScore: ["confidence_score", "confidence"],
      complexPlddt: ["complex_plddt"],
      complexIplddt: ["complex_iplddt"],
      fractionDisordered: ["fraction_disordered"],
    };
    for (const [out, keys] of Object.entries(scalarKeys)) {
      for (const k of keys) {
        if (typeof data[k] === "number") { scores[out] = data[k]; break; }
      }
    }
    if (data.has_clash !== undefined) scores.hasClash = !!data.has_clash;
    // chain-pair ipTM, written as a nested object or a matrix
    const pair = data.pair_chains_iptm || data.chain_pair_iptm;
    if (pair) {
      try {
        if (Array.isArray(pair) && Array.isArray(pair[0])) scores.chainPairIptm = pair[0][1];
        else if (pair["0"] && pair["0"]["1"] !== undefined) scores.chainPairIptm = Number(pair["0"]["1"]);
      } catch (e) { /* ignore */ }
    }
    let pae = null;
    for (const key of ["pae", "predicted_aligned_error", "distance_errors"]) {
      const v = data[key];
      if (Array.isArray(v) && Array.isArray(v[0])) { pae = matrixFromNested(v); break; }
    }
    // AF2 json also appears as [{residue1:[], residue2:[], distance:[]}]
    if (!pae && Array.isArray(obj) && obj[0] && obj[0].distance && obj[0].residue1) {
      const n = Math.max(...obj[0].residue1);
      const flat = new Float32Array(n * n);
      obj[0].distance.forEach((d, k) => {
        flat[(obj[0].residue1[k] - 1) * n + (obj[0].residue2[k] - 1)] = d;
      });
      pae = new Matrix(flat, n);
    }
    return { pae, scores, filename };
  }

  function fromNpz(parsed, filename) {
    const scores = {};
    let pae = null;
    for (const [key, arr] of Object.entries(parsed)) {
      if (!arr) continue;
      const { data, shape } = arr;
      if (/^(pae|predicted_aligned_error)$/i.test(key)) {
        const sq = shape.length === 2 ? shape : shape.slice(-2);
        if (sq[0] === sq[1]) pae = matrixFromFlat(data.slice(data.length - sq[0] * sq[1]), sq[0]);
      } else if (data.length === 1) {
        const map = { aggregate_score: "rankingScore", ptm: "ptm", iptm: "iptm",
                      has_inter_chain_clashes: "hasClash", complex_plddt: "complexPlddt" };
        const name = map[key];
        if (name) scores[name] = name === "hasClash" ? !!data[0] : data[0];
      } else if (/per_chain_pair_iptm/i.test(key) && shape.length >= 2) {
        const c = shape[shape.length - 1];
        if (c >= 2) scores.chainPairIptm = data[data.length - c * c + 1];
      }
    }
    return { pae, scores, filename };
  }

  /**
   * Sort an arbitrary set of dropped files into structures and confidence data.
   * Files are read as needed; zips are expanded first.
   * @returns {Promise<{structures: [], confidences: [], skipped: []}>}
   */
  async function ingest(fileList, fflate) {
    const flat = [];
    for (const f of fileList) {
      if (/\.zip$/i.test(f.name)) {
        if (!fflate) { flat.push({ name: f.name, skip: "zip support is still loading" }); continue; }
        const buf = await f.arrayBuffer();
        let entries;
        try { entries = fflate.unzipSync(new Uint8Array(buf)); }
        catch (e) { flat.push({ name: f.name, skip: "could not open the zip" }); continue; }
        for (const [name, data] of Object.entries(entries)) {
          if (!data.length || name.endsWith("/")) continue;
          flat.push({ name: name.split("/").pop(), path: name, bytes: data, fromZip: f.name });
        }
      } else if (/\.gz$/i.test(f.name)) {
        if (!fflate) { flat.push({ name: f.name, skip: "gzip support is still loading" }); continue; }
        const buf = await f.arrayBuffer();
        try {
          const data = fflate.gunzipSync(new Uint8Array(buf));
          flat.push({ name: f.name.replace(/\.gz$/i, ""), bytes: data });
        } catch (e) { flat.push({ name: f.name, skip: "could not un-gzip" }); }
      } else {
        flat.push({ name: f.name, file: f });
      }
    }

    const structures = [], confidences = [], skipped = [];
    for (const item of flat) {
      if (item.skip) { skipped.push({ name: item.name, why: item.skip }); continue; }
      const name = item.name;
      try {
        if (STRUCT_RE.test(name)) {
          const text = item.bytes ? new TextDecoder().decode(item.bytes) : await item.file.text();
          structures.push({ name, text, source: item.fromZip || null, path: item.path || name });
        } else if (/\.npz$/i.test(name)) {
          if (!fflate) { skipped.push({ name, why: "needs the zip reader" }); continue; }
          const buf = item.bytes ? item.bytes.buffer.slice(item.bytes.byteOffset, item.bytes.byteOffset + item.bytes.byteLength)
                                 : await item.file.arrayBuffer();
          confidences.push(fromNpz(parseNpz(buf, fflate), name));
        } else if (/\.npy$/i.test(name)) {
          const buf = item.bytes ? item.bytes.buffer.slice(item.bytes.byteOffset, item.bytes.byteOffset + item.bytes.byteLength)
                                 : await item.file.arrayBuffer();
          const { data, shape } = parseNpy(buf);
          const sq = shape.length === 2 ? shape : shape.slice(-2);
          confidences.push({ pae: sq[0] === sq[1] ? matrixFromFlat(data, sq[0]) : null, scores: {}, filename: name });
        } else if (/\.json$/i.test(name)) {
          const text = item.bytes ? new TextDecoder().decode(item.bytes) : await item.file.text();
          confidences.push(fromJSON(JSON.parse(text), name));
        } else {
          skipped.push({ name, why: "not a structure or confidence file" });
        }
      } catch (e) {
        skipped.push({ name, why: e.message });
      }
    }
    return { structures, confidences, skipped };
  }

  /**
   * Cut a PAE matrix down to two protein chains.
   *
   * Folding models emit one PAE row per token, and a ligand contributes one
   * token per heavy atom, so a ternary prediction's matrix is larger than the
   * protein residue count. Requiring an exact match silently discarded the PAE
   * for exactly the jobs this app is for. Here the matrix is accepted whenever
   * it matches the full token layout, and the two chains' blocks are extracted.
   *
   * @returns {Matrix|null} a matrix over chain A's residues then chain B's
   */
  function sliceToChains(pae, layout, nameA, nameB) {
    if (!pae) return null;
    const a = layout.entities.find((e) => e.kind === "chain" && e.name === nameA);
    const b = layout.entities.find((e) => e.kind === "chain" && e.name === nameB);
    if (!a || !b) return null;
    if (pae.n === a.tokens + b.tokens) return pae;        // already just these two
    if (pae.n !== layout.total) return null;              // not a layout we recognise
    const idx = [];
    for (let i = 0; i < a.tokens; i++) idx.push(a.offset + i);
    for (let i = 0; i < b.tokens; i++) idx.push(b.offset + i);
    const n = idx.length;
    const out = new Float32Array(n * n);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) out[i * n + j] = pae.get(idx[i], idx[j]);
    }
    return new Matrix(out, n);
  }

  /**
   * Gather every confidence file belonging to one model and merge them.
   *
   * Boltz writes two files per model - pae_<name>.npz and
   * confidence_<name>.json - so taking only the best match would drop the PAE
   * or the scores depending on which filename happened to score higher.
   */
  function collectConfidence(structureName, sizes, confidences) {
    const matches = confidences
      .map((c) => ({ c, score: matchScore(structureName, sizes, c) }))
      .filter((m) => m.score > 0)
      .sort((x, y) => y.score - x.score);
    if (!matches.length) return null;
    const best = matches[0].score;
    // keep everything that matches this model about as well as the best does
    const kept = matches.filter((m) => m.score >= best - 10);
    const merged = { pae: null, scores: {}, filenames: [] };
    for (const { c } of kept) {
      if (c.pae && !merged.pae && sizeAllowed(c.pae.n, sizes)) merged.pae = c.pae;
      for (const [k, v] of Object.entries(c.scores || {})) {
        if (merged.scores[k] === undefined) merged.scores[k] = v;
      }
      merged.filenames.push(c.filename);
    }
    merged.filename = merged.filenames.join(", ");
    return merged;
  }

  /**
   * The single best confidence file for a structure. Kept because callers that
   * only want one file read better for it; the matching itself lives in
   * matchScore so there is one implementation of the rules.
   */
  function matchConfidence(structureName, sizes, confidences) {
    let best = null, bestScore = 0;
    for (const c of confidences) {
      const score = matchScore(structureName, sizes, c);
      if (score > bestScore) { bestScore = score; best = c; }
    }
    return best;
  }

  /** Accept a matrix sized for the chain pair, or for the whole token layout. */
  function sizeAllowed(n, sizes) {
    if (!sizes) return true;
    const list = Array.isArray(sizes) ? sizes : [sizes];
    return list.some((s) => s === n);
  }

  function matchScore(structureName, sizes, c) {
    const stem = structureName.replace(/\.(pdb|cif|mmcif|ent)$/i, "").toLowerCase();
    const cstem = c.filename.replace(/\.(json|npz|npy)$/i, "").toLowerCase();
    // strip the tool's prefix so "pae_x_model_0" lines up with "x_model_0"
    const bare = cstem.replace(/^(pae|confidence|scores|summary_confidences|full_data)[_-]?/, "");
    const a = stem.replace(/[^a-z0-9]/g, "");
    const b = bare.replace(/[^a-z0-9]/g, "");
    let overlap = 0;
    for (let i = 0; i < Math.min(a.length, b.length); i++) {
      if (a[i] === b[i]) overlap++; else break;
    }
    const ai = (stem.match(/(?:model|idx|rank|sample)[_-]?(\d+)/) || [])[1];
    const bi = (bare.match(/(?:model|idx|rank|sample)[_-]?(\d+)/) || [])[1];
    if (ai !== undefined && bi !== undefined && ai !== bi) return 0;   // different model
    const indexMatch = ai !== undefined && ai === bi ? 50 : 0;
    const sizeOk = !c.pae || sizeAllowed(c.pae.n, sizes);
    return overlap + indexMatch + (sizeOk ? 10 : -100);
  }

  const api = { ingest, parseNpy, parseNpz, fromJSON, fromNpz, matchConfidence, collectConfidence,
                sliceToChains,
                Matrix, matrixFromNested, matrixFromFlat, PAE_RE, STRUCT_RE };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Predictions = api;
})(typeof window !== "undefined" ? window : globalThis);
