/* Structure parsing: PDB and mmCIF -> chains of residues of heavy atoms.
   Works in the browser and in node (for the test suite). */
(function (root) {
  "use strict";

  const THREE_TO_ONE = {
    ALA:"A",ARG:"R",ASN:"N",ASP:"D",CYS:"C",GLN:"Q",GLU:"E",GLY:"G",HIS:"H",ILE:"I",
    LEU:"L",LYS:"K",MET:"M",PHE:"F",PRO:"P",SER:"S",THR:"T",TRP:"W",TYR:"Y",VAL:"V",
    MSE:"M",SEC:"U",PYL:"O",HYP:"P",CSO:"C",SEP:"S",TPO:"T",PTR:"Y",MLY:"K",M3L:"K",
    KCX:"K",CME:"C",CSD:"C",OCS:"C",ASX:"B",GLX:"Z",UNK:"X",
  };
  const WATERS = new Set(["HOH","DOD","WAT","H2O","TIP","SOL"]);
  const NUCLEIC = new Set(["A","C","G","U","T","DA","DC","DG","DT","DU","I","DI","N"]);
  // Ions and common crystallisation additives: never candidate "glue" ligands.
  const NOT_LIGAND = new Set([
    "NA","K","MG","CA","ZN","FE","FE2","MN","CU","CU1","CO","NI","CD","HG","CS","RB","SR","BA",
    "CL","BR","IOD","F","SO4","PO4","NO3","ACT","EDO","GOL","PEG","PGE","MPD","DMS","TRS","MES",
    "EPE","IPA","ACY","FMT","CIT","TAR","MLI","SCN","AZI","NH4","OH","O","CO3","BCT","UNX","UNL",
  ]);

  const ELEMENT_RE = /^([A-Z][A-Za-z]?)/;

  function elementOf(atomName, explicit) {
    if (explicit) {
      const e = explicit.trim().toUpperCase();
      if (e) return e;
    }
    const n = atomName.trim();
    // PDB columns put the element in 77-78, but fall back to the name.
    if (/^\d/.test(n)) return n.slice(1, 2).toUpperCase();
    const m = n.match(ELEMENT_RE);
    return m ? (n.length > 1 && /^(CL|BR|SE|FE|ZN|MG|MN|NA|CA|CU|NI|CO|CD|HG)/i.test(n)
      ? n.slice(0, 2).toUpperCase() : m[1][0].toUpperCase()) : "C";
  }

  function newResidue(chain, resname, seqnum, icode) {
    return {
      chain, resname, seqnum, icode: (icode || "").trim(),
      seqid: String(seqnum) + (icode || "").trim(),
      one: THREE_TO_ONE[resname] || "X",
      names: [], elems: [], xyz: [], b: [], alt: [],
    };
  }

  function classify(res) {
    if (WATERS.has(res.resname)) return "water";
    if (THREE_TO_ONE[res.resname] && res.names.includes("CA") && res.names.includes("N")) return "protein";
    if (NUCLEIC.has(res.resname) && (res.names.includes("P") || res.names.includes("C1'"))) return "nucleic";
    if (res.names.length === 1 || NOT_LIGAND.has(res.resname)) return "ion";
    return "ligand";
  }

  /* ---------------------------------------------------------------- PDB */
  function parsePDB(text) {
    const residues = [];
    let current = null, model = 0;
    const lines = text.split(/\r?\n/);
    for (const line of lines) {
      const rec = line.slice(0, 6);
      if (rec === "MODEL ") { model = parseInt(line.slice(10, 14), 10) || model + 1; continue; }
      if (rec === "ENDMDL") break;               // first model only
      if (rec !== "ATOM  " && rec !== "HETATM") continue;
      const alt = line[16];
      if (alt !== " " && alt !== "A") continue;   // keep one altloc
      const name = line.slice(12, 16);
      const elem = elementOf(name, line.slice(76, 78));
      if (elem === "H" || elem === "D") continue;
      const resname = line.slice(17, 20).trim().toUpperCase();
      const chain = (line.slice(20, 22).trim() || "A");
      const seqnum = parseInt(line.slice(22, 26), 10);
      const icode = line[26];
      const key = chain + "|" + seqnum + "|" + icode + "|" + resname;
      if (!current || current._key !== key) {
        current = newResidue(chain, resname, seqnum, icode);
        current._key = key;
        residues.push(current);
      }
      current.names.push(name.trim());
      current.elems.push(elem);
      current.xyz.push([
        parseFloat(line.slice(30, 38)), parseFloat(line.slice(38, 46)), parseFloat(line.slice(46, 54)),
      ]);
      const bf = parseFloat(line.slice(60, 66));
      current.b.push(Number.isFinite(bf) ? bf : 0);
    }
    return finish(residues);
  }

  /* -------------------------------------------------------------- mmCIF */
  function splitCifLine(line) {
    const out = [];
    let i = 0;
    while (i < line.length) {
      const c = line[i];
      if (c === " " || c === "\t") { i++; continue; }
      if (c === "'" || c === '"') {
        const end = line.indexOf(c, i + 1);
        if (end < 0) { out.push(line.slice(i + 1)); break; }
        out.push(line.slice(i + 1, end));
        i = end + 1;
      } else {
        let end = i;
        while (end < line.length && line[end] !== " " && line[end] !== "\t") end++;
        out.push(line.slice(i, end));
        i = end;
      }
    }
    return out;
  }

  function parseCIF(text) {
    const lines = text.split(/\r?\n/);
    let i = 0, cols = null, rows = [];
    // find the atom_site loop
    while (i < lines.length) {
      if (/^loop_/.test(lines[i])) {
        let j = i + 1;
        const names = [];
        while (j < lines.length && /^\s*_/.test(lines[j])) { names.push(lines[j].trim()); j++; }
        if (names.length && names[0].startsWith("_atom_site.")) {
          cols = {};
          names.forEach((n, k) => { cols[n.split(".")[1].toLowerCase()] = k; });
          const nfields = names.length;
          let buf = [];
          while (j < lines.length) {
            const line = lines[j];
            if (/^(loop_|data_|#)/.test(line) || /^\s*_/.test(line)) break;
            if (line.trim() === "") { j++; continue; }
            if (line.startsWith(";")) {       // multi-line value
              buf.push(line.slice(1));
              j++;
              while (j < lines.length && !lines[j].startsWith(";")) { buf.push(lines[j]); j++; }
              j++;
              continue;
            }
            const parts = splitCifLine(line);
            buf = buf.concat(parts);
            while (buf.length >= nfields) rows.push(buf.splice(0, nfields));
            j++;
          }
          break;
        }
        i = j;
      } else i++;
    }
    if (!cols) throw new Error("no atom_site table found in this mmCIF file");
    const get = (row, key, dflt) => {
      const k = cols[key];
      if (k === undefined) return dflt;
      const v = row[k];
      return v === "?" || v === "." || v === undefined ? dflt : v;
    };
    const residues = [];
    let current = null, firstModel = null;
    for (const row of rows) {
      const model = get(row, "pdbx_pdb_model_num", "1");
      if (firstModel === null) firstModel = model;
      if (model !== firstModel) continue;
      const alt = get(row, "label_alt_id", ".");
      if (alt !== "." && alt !== "A") continue;
      const elem = (get(row, "type_symbol", "") || "").toUpperCase();
      if (elem === "H" || elem === "D") continue;
      const name = get(row, "label_atom_id", "");
      const resname = (get(row, "auth_comp_id", null) || get(row, "label_comp_id", "UNK")).toUpperCase();
      const chain = get(row, "auth_asym_id", null) || get(row, "label_asym_id", "A");
      const seqRaw = get(row, "auth_seq_id", null) || get(row, "label_seq_id", "0");
      const seqnum = parseInt(seqRaw, 10);
      const icode = get(row, "pdbx_pdb_ins_code", "") || "";
      const key = chain + "|" + seqRaw + "|" + icode + "|" + resname;
      if (!current || current._key !== key) {
        current = newResidue(chain, resname, seqnum, icode);
        current._key = key;
        residues.push(current);
      }
      current.names.push(name);
      current.elems.push(elem || elementOf(name));
      current.xyz.push([
        parseFloat(get(row, "cartn_x", "0")), parseFloat(get(row, "cartn_y", "0")),
        parseFloat(get(row, "cartn_z", "0")),
      ]);
      const bf = parseFloat(get(row, "b_iso_or_equiv", "0"));
      current.b.push(Number.isFinite(bf) ? bf : 0);
    }
    return finish(residues);
  }

  /* ------------------------------------------------------------- common */
  /** Group HET residues that are bonded to each other into single entities
      (cyclic peptides such as cyclosporin arrive as many residues). */
  function groupLigands(ligands) {
    const parent = ligands.map((_, i) => i);
    const find = (i) => { while (parent[i] !== i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
    const union = (a, b) => { const x = find(a), y = find(b); if (x !== y) parent[x] = y; };
    for (let i = 0; i < ligands.length; i++) {
      for (let j = i + 1; j < ligands.length; j++) {
        if (ligands[i].chain !== ligands[j].chain) continue;
        let bonded = false;
        for (const p of ligands[i].xyz) {
          for (const q of ligands[j].xyz) {
            const dx = p[0]-q[0], dy = p[1]-q[1], dz = p[2]-q[2];
            if (dx*dx + dy*dy + dz*dz < 4.0) { bonded = true; break; }
          }
          if (bonded) break;
        }
        if (bonded) union(i, j);
      }
    }
    const groups = new Map();
    ligands.forEach((lig, i) => {
      const root = find(i);
      if (!groups.has(root)) groups.set(root, []);
      groups.get(root).push(lig);
    });
    const out = [];
    for (const parts of groups.values()) {
      if (parts.length === 1) { out.push(parts[0]); continue; }
      const merged = {
        chain: parts[0].chain, resname: parts.map((p) => p.resname).join("-").slice(0, 40),
        seqnum: parts[0].seqnum, icode: "", seqid: parts[0].seqid, one: "X", kind: "ligand",
        names: [], elems: [], xyz: [], b: [], parts: parts.map((p) => p.resname + p.seqid),
        composite: true,
      };
      for (const p of parts) {
        merged.names = merged.names.concat(p.names);
        merged.elems = merged.elems.concat(p.elems);
        merged.xyz = merged.xyz.concat(p.xyz);
        merged.b = merged.b.concat(p.b);
      }
      merged.cb = centroid(merged.xyz);
      merged.plddt = mean(merged.b);
      out.push(merged);
    }
    return out;
  }

  function finish(residues) {
    const chains = new Map();
    const ligands = [];
    let order = 0;
    for (const res of residues) {
      if (!res.xyz.length) continue;
      res.kind = classify(res);
      res.xyz = res.xyz.map((p) => p.map(Number));
      // representative point: CB (CA for Gly), else centroid
      const want = res.resname === "GLY" ? "CA" : "CB";
      let k = res.names.indexOf(want);
      if (k < 0) k = res.names.indexOf("CA");
      res.cb = k >= 0 ? res.xyz[k] : centroid(res.xyz);
      const ca = res.names.indexOf("CA");
      res.plddt = ca >= 0 ? res.b[ca] : mean(res.b);
      if (res.kind === "protein" || res.kind === "nucleic") {
        if (!chains.has(res.chain)) {
          chains.set(res.chain, { name: res.chain, residues: [], kind: res.kind, order: order++ });
        }
        const ch = chains.get(res.chain);
        res.index = ch.residues.length;
        ch.residues.push(res);
      } else if (res.kind === "ligand") {
        res.order = order++;
        ligands.push(res);
      }
    }
    const out = [];
    for (const ch of chains.values()) {
      ch.length = ch.residues.length;
      ch.sequence = ch.residues.map((r) => r.one).join("");
      if (ch.length >= 3) out.push(ch);
    }
    return { chains: out, ligands: groupLigands(ligands), nResidues: residues.length };
  }

  function centroid(pts) {
    const c = [0, 0, 0];
    for (const p of pts) { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; }
    return c.map((v) => v / pts.length);
  }
  function mean(a) { return a.length ? a.reduce((x, y) => x + y, 0) / a.length : 0; }

  /**
   * How a folding model tokenises this structure: one token per protein or
   * nucleic residue, one per ligand heavy atom, in the order the entities
   * appear in the file. A PAE matrix is indexed this way, so a complex
   * containing a ligand produces a matrix larger than its residue count.
   */
  function tokenLayout(st) {
    const entities = [];
    for (const ch of st.chains) {
      entities.push({ kind: "chain", name: ch.name, order: ch.order, tokens: ch.residues.length });
    }
    for (const lig of st.ligands) {
      entities.push({ kind: "ligand", name: lig.resname, order: lig.order, tokens: lig.xyz.length });
    }
    entities.sort((a, b) => a.order - b.order);
    let offset = 0;
    for (const e of entities) { e.offset = offset; offset += e.tokens; }
    return { entities, total: offset };
  }

  function parse(text, filename) {
    const name = (filename || "").toLowerCase();
    const looksCif = name.endsWith(".cif") || name.endsWith(".mmcif") || name.endsWith(".bcif") ||
      /^data_/m.test(text.slice(0, 2000)) || /_atom_site\./.test(text.slice(0, 20000));
    const st = looksCif ? parseCIF(text) : parsePDB(text);
    if (!st.chains.length) throw new Error("no protein or nucleic chains found in this file");
    st.proteinChains = st.chains.filter((c) => c.kind === "protein");
    return st;
  }

  /** B-factors hold pLDDT when they are flat within each residue and span 0-100 (or 0-1). */
  function looksLikePLDDT(st) {
    let varied = 0, total = 0, max = 0;
    for (const ch of st.chains) {
      for (const r of ch.residues) {
        const uniq = new Set(r.b.map((v) => Math.round(v * 100) / 100));
        total++; if (uniq.size > 1) varied++;
        for (const v of r.b) if (v > max) max = v;
      }
    }
    if (!total || max === 0) return false;
    return max <= 100.5 && varied / total < 0.2;
  }

  /** Chai and some Boltz outputs store pLDDT as 0-1. */
  function plddtScale(st) {
    let max = 0;
    for (const ch of st.chains) for (const r of ch.residues) for (const v of r.b) if (v > max) max = v;
    return max > 0 && max <= 1.0001 ? 100 : 1;
  }

  const api = { parse, parsePDB, parseCIF, looksLikePLDDT, plddtScale, tokenLayout,
                THREE_TO_ONE, NOT_LIGAND };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Struct = api;
})(typeof window !== "undefined" ? window : globalThis);
