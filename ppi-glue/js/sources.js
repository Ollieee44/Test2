/* Public data sources, fetched directly from the browser.

   Every endpoint used here sends Access-Control-Allow-Origin: *, so no server
   or proxy is needed. Responses are cached in sessionStorage where they are
   small, and in memory otherwise.

   None of these need an account or an API key. Note for the user: a query sent
   to any of them leaves this machine.
*/
(function (root) {
  "use strict";

  const RCSB_FILES = "https://files.rcsb.org/download/";
  const RCSB_DATA = "https://data.rcsb.org/rest/v1/core/";
  const RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query";
  const RCSB_LIGAND = "https://files.rcsb.org/ligands/download/";
  const UNIPROT = "https://rest.uniprot.org/uniprotkb/";
  const AFDB = "https://alphafold.ebi.ac.uk/api/prediction/";
  const CHEMBL = "https://www.ebi.ac.uk/chembl/api/data/";
  const PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/";

  const mem = new Map();

  function cacheGet(key) {
    if (mem.has(key)) return mem.get(key);
    try {
      const v = sessionStorage.getItem("ppig:" + key);
      if (v !== null) return JSON.parse(v);
    } catch (e) { /* private mode, quota, or no storage: ignore */ }
    return undefined;
  }
  function cacheSet(key, value, big) {
    mem.set(key, value);
    if (big) return;
    try { sessionStorage.setItem("ppig:" + key, JSON.stringify(value)); } catch (e) { /* ignore */ }
  }

  async function getText(url, key, opts) {
    if (key) {
      const hit = cacheGet(key);
      if (hit !== undefined) return hit;
    }
    const res = await fetch(url, opts);
    if (!res.ok) {
      const err = new Error(`${shortHost(url)} returned ${res.status}${res.status === 404 ? " (not found)" : ""}`);
      err.status = res.status;
      throw err;
    }
    const text = await res.text();
    if (key) cacheSet(key, text, text.length > 200000);
    return text;
  }

  async function getJSON(url, key, opts) {
    const text = await getText(url, key, opts);
    try { return JSON.parse(text); }
    catch (e) { throw new Error(`${shortHost(url)} sent a reply that could not be read`); }
  }

  const shortHost = (url) => { try { return new URL(url).host.replace(/^www\./, ""); } catch (e) { return "the server"; } };

  const PDB_ID = /^[0-9][A-Za-z0-9]{3}$/;
  const EXT_PDB_ID = /^(pdb_[0-9A-Za-z]{8}|[0-9][A-Za-z0-9]{3})$/;

  function normalisePdbId(text) {
    const id = (text || "").trim().toUpperCase().replace(/[^0-9A-Z_]/g, "");
    return EXT_PDB_ID.test(id) ? id : null;
  }

  /** Structure file for a PDB entry. mmCIF first: PDB format is absent for large entries. */
  async function fetchEntryFile(id) {
    const key = "entry:" + id;
    const hit = cacheGet(key);
    if (hit !== undefined) return hit;
    let text, filename;
    try {
      filename = id + ".cif";
      text = await getText(RCSB_FILES + filename, null);
    } catch (e) {
      filename = id + ".pdb";
      text = await getText(RCSB_FILES + filename, null);
    }
    const out = { text, filename };
    cacheSet(key, out, true);
    return out;
  }

  /** Entry metadata: title, method, resolution, and the polymer entities with
      their full one-letter sequences (which include residues missing from the
      coordinates). */
  async function fetchEntryInfo(id) {
    const entry = await getJSON(RCSB_DATA + "entry/" + id, "einfo:" + id);
    const info = {
      id: entry.rcsb_id || id,
      title: (entry.struct && entry.struct.title) || "",
      method: (entry.exptl && entry.exptl[0] && entry.exptl[0].method) || "",
      resolution: (entry.rcsb_entry_info && entry.rcsb_entry_info.resolution_combined &&
                   entry.rcsb_entry_info.resolution_combined[0]) || null,
      released: (entry.rcsb_accession_info && entry.rcsb_accession_info.initial_release_date) || "",
      entities: [],
      ligands: [],
    };
    // Ligands present in the entry, via its non-polymer entities.
    const nonPoly = (entry.rcsb_entry_container_identifiers &&
                     entry.rcsb_entry_container_identifiers.non_polymer_entity_ids) || [];
    for (const nid of nonPoly) {
      try {
        const np = await getJSON(`${RCSB_DATA}nonpolymer_entity/${id}/${nid}`, `np:${id}:${nid}`);
        const ids = np.rcsb_nonpolymer_entity_container_identifiers || {};
        info.ligands.push({
          code: (ids.nonpolymer_comp_id || "").toUpperCase(),
          chains: ids.auth_asym_ids || [],
          description: (np.rcsb_nonpolymer_entity && np.rcsb_nonpolymer_entity.pdbx_description) || "",
        });
      } catch (e) { /* skip */ }
    }
    const ids = (entry.rcsb_entry_container_identifiers &&
                 entry.rcsb_entry_container_identifiers.polymer_entity_ids) || [];
    for (const eid of ids) {
      try {
        const ent = await getJSON(`${RCSB_DATA}polymer_entity/${id}/${eid}`, `ent:${id}:${eid}`);
        const poly = ent.entity_poly || {};
        const names = (ent.rcsb_polymer_entity && ent.rcsb_polymer_entity.pdbx_description) || "";
        const chains = (ent.rcsb_polymer_entity_container_identifiers &&
                        ent.rcsb_polymer_entity_container_identifiers.auth_asym_ids) || [];
        const uniprots = (ent.rcsb_polymer_entity_container_identifiers &&
                          ent.rcsb_polymer_entity_container_identifiers.uniprot_ids) || [];
        info.entities.push({
          id: eid, description: names, chains,
          type: poly.rcsb_entity_polymer_type || "",
          sequence: (poly.pdbx_seq_one_letter_code_can || "").replace(/\s/g, ""),
          uniprot: uniprots[0] || null,
          organism: ((ent.rcsb_entity_source_organism || [])[0] || {}).ncbi_scientific_name || "",
        });
      } catch (e) { /* one entity failing should not lose the rest */ }
    }
    return info;
  }

  /** Which entity (and so which full sequence) a given author chain belongs to. */
  function entityForChain(info, chainName) {
    return info.entities.find((e) => e.chains.includes(chainName)) || null;
  }

  async function fetchUniProt(accession) {
    const acc = (accession || "").trim().toUpperCase();
    if (!/^[A-Z0-9]{6,10}(-\d+)?$/.test(acc)) throw new Error("that does not look like a UniProt accession");
    const fasta = await getText(`${UNIPROT}${acc}.fasta`, "up:" + acc);
    const lines = fasta.split("\n");
    const header = lines[0] || "";
    const seq = lines.slice(1).join("").replace(/\s/g, "");
    const gene = (header.match(/GN=(\S+)/) || [])[1] || acc;
    const name = (header.match(/^>\S+\s+(.+?)\s+OS=/) || [])[1] || "";
    const organism = (header.match(/OS=(.+?)\s+(OX|GN|PE|SV)=/) || [])[1] || "";
    return { accession: acc, gene, name, organism, sequence: seq, header };
  }

  /** AlphaFold DB model for a UniProt accession (monomer, with pLDDT and PAE). */
  async function fetchAlphaFold(accession) {
    const acc = (accession || "").trim().toUpperCase();
    const list = await getJSON(AFDB + acc, "afdb:" + acc);
    if (!Array.isArray(list) || !list.length) throw new Error("no AlphaFold model for " + acc);
    const e = list[0];
    return { accession: acc, cifUrl: e.cifUrl, pdbUrl: e.pdbUrl, paeUrl: e.paeDocUrl || e.paeImageUrl,
             version: e.latestVersion, organism: e.organismScientificName, gene: e.gene,
             description: e.uniprotDescription };
  }

  /** Text search over PDB entries, returning entry ids. */
  async function searchPDB(text, limit) {
    limit = limit || 25;
    const query = {
      query: { type: "terminal", service: "full_text", parameters: { value: text } },
      return_type: "entry",
      request_options: { paginate: { start: 0, rows: limit }, results_verbosity: "minimal" },
    };
    const res = await fetch(RCSB_SEARCH, {
      method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(query),
    });
    if (res.status === 204) return [];
    if (!res.ok) throw new Error(`the PDB search service returned ${res.status}`);
    const data = await res.json();
    return (data.result_set || []).map((r) => r.identifier);
  }

  /** PDB entries containing two given UniProt accessions (candidate complexes). */
  async function searchComplexes(accA, accB, limit) {
    const term = (acc) => ({
      type: "terminal", service: "text",
      parameters: { attribute: "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    operator: "exact_match", value: acc },
    });
    const query = {
      query: { type: "group", logical_operator: "and", nodes: [term(accA), term(accB)] },
      return_type: "entry",
      request_options: { paginate: { start: 0, rows: limit || 25 }, results_verbosity: "minimal" },
    };
    const res = await fetch(RCSB_SEARCH, {
      method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(query),
    });
    if (res.status === 204) return [];
    if (!res.ok) throw new Error(`the PDB search service returned ${res.status}`);
    const data = await res.json();
    return (data.result_set || []).map((r) => r.identifier);
  }

  /** Idealised coordinates for a PDB chemical component (ligand) by its 3-letter code. */
  async function fetchLigandSDF(code) {
    const c = (code || "").trim().toUpperCase();
    if (!/^[A-Z0-9]{1,5}$/.test(c)) throw new Error("that does not look like a ligand code");
    return getText(`${RCSB_LIGAND}${c}_ideal.sdf`, "lig:" + c);
  }

  async function fetchLigandInfo(code) {
    const c = (code || "").trim().toUpperCase();
    const d = await getJSON(`${RCSB_DATA}chemcomp/${c}`, "liginfo:" + c);
    const comp = d.chem_comp || {};
    const desc = d.rcsb_chem_comp_descriptor || {};
    return { code: c, name: comp.name || "", formula: comp.formula || "",
             weight: comp.formula_weight || null,
             smiles: desc.SMILES_stereo || desc.SMILES || desc.smiles_stereo || desc.smiles || "",
             inchiKey: desc.InChIKey || desc.in_ch_i_key || "" };
  }

  /* ----------------------------------------------------------- chemistry */

  /** ChEMBL similarity search. `threshold` is percent Tanimoto (40-100). */
  async function chemblSimilar(smiles, threshold, limit) {
    threshold = Math.max(40, Math.min(100, threshold || 70));
    const url = `${CHEMBL}similarity/${encodeURIComponent(smiles)}/${threshold}.json?limit=${limit || 25}`;
    const d = await getJSON(url, null);
    return (d.molecules || []).map(chemblMolecule);
  }

  /** ChEMBL substructure search. */
  async function chemblSubstructure(smiles, limit) {
    const url = `${CHEMBL}substructure/${encodeURIComponent(smiles)}.json?limit=${limit || 25}`;
    const d = await getJSON(url, null);
    return (d.molecules || []).map(chemblMolecule);
  }

  /**
   * ChEMBL molecules filtered on computed properties. Used to pull candidate
   * chemical matter sized for a particular pocket.
   */
  async function chemblByProperties(filters, limit) {
    const q = new URLSearchParams();
    for (const [k, v] of Object.entries(filters)) q.set(k, v);
    q.set("limit", String(Math.min(limit || 50, 100)));
    const d = await getJSON(`${CHEMBL}molecule.json?${q}`, null);
    return (d.molecules || []).map(chemblMolecule);
  }

  function chemblMolecule(m) {
    const p = m.molecule_properties || {};
    const s = m.molecule_structures || {};
    return {
      id: m.molecule_chembl_id,
      name: m.pref_name || null,
      smiles: s.canonical_smiles || "",
      inchiKey: s.standard_inchi_key || "",
      mw: num(p.full_mwt), logp: num(p.alogp), tpsa: num(p.psa),
      hbd: num(p.hbd), hba: num(p.hba), rotatable: num(p.rtb),
      aromaticRings: num(p.aromatic_rings), heavyAtoms: num(p.heavy_atoms),
      ro5Violations: num(p.num_ro5_violations),
      maxPhase: m.max_phase === null || m.max_phase === undefined ? null : Number(m.max_phase),
      similarity: m.similarity === undefined ? null : Number(m.similarity),
      url: m.molecule_chembl_id ? `https://www.ebi.ac.uk/chembl/compound_report_card/${m.molecule_chembl_id}/` : null,
      source: "ChEMBL",
    };
  }
  const num = (v) => (v === null || v === undefined || v === "" ? null : Number(v));

  /* PubChem asks for no more than five requests a second and answers a burst
     with 503 PUGREST.ServerBusy, so calls are spaced and retried. */
  let pubchemChain = Promise.resolve();
  const PUBCHEM_GAP = 260;

  function pubchemQueue(fn) {
    const run = pubchemChain.then(async () => {
      for (let attempt = 0; attempt < 3; attempt++) {
        try { return await fn(); }
        catch (e) {
          if (e.status !== 503 || attempt === 2) throw e;
          await wait(700 * (attempt + 1));
        }
      }
    });
    pubchemChain = run.then(() => wait(PUBCHEM_GAP), () => wait(PUBCHEM_GAP));
    return run;
  }
  const wait = (ms) => new Promise((r) => setTimeout(r, ms));

  /**
   * Find a compound by name in ChEMBL.
   *
   * This is the primary name resolver because ChEMBL answers cross-origin
   * requests reliably, whereas PubChem frequently returns 503 PUGREST.ServerBusy
   * to browsers and cannot be depended on.
   */
  async function chemblByName(name) {
    const q = String(name || "").trim();
    if (!q) throw new Error("no compound name given");
    const url = `${CHEMBL}molecule/search?q=${encodeURIComponent(q)}&format=json&limit=5`;
    const d = await getJSON(url, "cbn:" + q.toLowerCase());
    const mols = (d.molecules || []).map(chemblMolecule).filter((m) => m.smiles);
    if (!mols.length) throw new Error(`ChEMBL has no compound called "${q}"`);
    // prefer an exact name match over the search engine's first guess
    const exact = mols.find((m) => (m.name || "").toLowerCase() === q.toLowerCase());
    return exact || mols[0];
  }

  /** Resolve a compound name through whichever service answers. */
  async function resolveCompound(name) {
    try { return await chemblByName(name); }
    catch (chemblError) {
      try { return await pubchemByName(name); }
      catch (pubchemError) { throw chemblError; }
    }
  }

  /** PubChem lookup by name. Kept as a fallback: it rate-limits browsers hard. */
  async function pubchemByName(name) {
    const url = `${PUBCHEM}compound/name/${encodeURIComponent(name)}/property/SMILES,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,HeavyAtomCount/JSON`;
    const d = await pubchemQueue(() => getJSON(url, "pc:" + name.toLowerCase()));
    const p = (d.PropertyTable && d.PropertyTable.Properties && d.PropertyTable.Properties[0]) || null;
    if (!p) throw new Error("PubChem has no compound by that name");
    return {
      id: "CID " + p.CID, name, smiles: p.SMILES || p.CanonicalSMILES || "",
      mw: num(p.MolecularWeight), logp: num(p.XLogP), tpsa: num(p.TPSA),
      hbd: num(p.HBondDonorCount), hba: num(p.HBondAcceptorCount),
      rotatable: num(p.RotatableBondCount), heavyAtoms: num(p.HeavyAtomCount),
      url: `https://pubchem.ncbi.nlm.nih.gov/compound/${p.CID}`, source: "PubChem",
    };
  }

  const api = {
    normalisePdbId, PDB_ID,
    fetchEntryFile, fetchEntryInfo, entityForChain, searchPDB, searchComplexes,
    fetchUniProt, fetchAlphaFold, fetchLigandSDF, fetchLigandInfo,
    chemblSimilar, chemblSubstructure, chemblByProperties,
    chemblByName, resolveCompound, pubchemByName,
    getText, getJSON,
  };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Sources = api;
})(typeof window !== "undefined" ? window : globalThis);
