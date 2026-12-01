/* Inputs for hosted folding services, since a browser cannot fold anything
   itself. The user runs one of these elsewhere and brings the results back.

   Boltz-2 is the default because it is the only free route that accepts an
   arbitrary SMILES string, which ternary (glue) modelling needs.
*/
(function (root) {
  "use strict";

  const COLAB_BOLTZ = "https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/boltz/boltz2.ipynb";
  const COLAB_COLABFOLD = "https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb";
  const AF_SERVER = "https://alphafoldserver.com/";
  const HF_BOLTZ = "https://huggingface.co/spaces/boltz-community/boltz-2";

  const SERVICES = [
    {
      key: "boltz-colab", label: "Boltz-2 on Google Colab", url: COLAB_BOLTZ,
      ligands: true, free: true,
      needs: "a Google account; the free GPU is time-limited and queues at busy times",
      terms: "Boltz-2 is MIT licensed. Colab's free tier is for interactive use.",
      what: "Protein + protein + arbitrary SMILES. The only free route that can model your glue compounds.",
    },
    {
      key: "boltz-hf", label: "Boltz-2 on Hugging Face", url: HF_BOLTZ,
      ligands: true, free: true,
      needs: "no sign-in for most Spaces; shared GPU queue",
      terms: "Subject to the Space owner's terms.",
      what: "Same model, no notebook. Good for one-off jobs; queues can be long.",
    },
    {
      key: "af-server", label: "AlphaFold Server", url: AF_SERVER,
      ligands: false, free: true,
      needs: "a Google account; around 30 jobs a day",
      terms: "Non-commercial research use only — check this against your situation.",
      what: "AlphaFold 3 quality for the protein–protein part. Takes ions and a fixed ligand list, NOT arbitrary SMILES.",
    },
    {
      key: "colabfold", label: "ColabFold (AlphaFold2-Multimer)", url: COLAB_COLABFOLD,
      ligands: false, free: true,
      needs: "a Google account",
      terms: "MIT licensed code; AlphaFold2 weights are CC BY 4.0.",
      what: "Protein–protein only, but well understood and fast. No ligands at all.",
    },
  ];

  /**
   * Boltz-2 YAML for a complex.
   * @param spec.proteins [{id, sequence}]
   * @param spec.ligands  [{id, smiles}] or [{id, ccd}]
   * @param spec.useMSAServer  false writes `msa: empty` (single-sequence mode)
   */
  function boltzYAML(spec) {
    const lines = ["version: 1", "sequences:"];
    for (const p of spec.proteins) {
      lines.push("  - protein:");
      lines.push(`      id: ${p.id}`);
      lines.push(`      sequence: ${p.sequence}`);
      if (!spec.useMSAServer) lines.push("      msa: empty");
    }
    for (const l of spec.ligands || []) {
      lines.push("  - ligand:");
      lines.push(`      id: ${l.id}`);
      if (l.smiles) lines.push(`      smiles: '${l.smiles.replace(/'/g, "''")}'`);
      else if (l.ccd) lines.push(`      ccd: ${l.ccd}`);
    }
    if (spec.affinity && spec.ligands && spec.ligands.length === 1) {
      lines.push("properties:");
      lines.push("  - affinity:");
      lines.push(`      binder: ${spec.ligands[0].id}`);
    }
    return lines.join("\n") + "\n";
  }

  /** Command line to go with the YAML. */
  function boltzCommand(opts) {
    opts = opts || {};
    const parts = ["boltz predict input.yaml", "--out_dir results"];
    parts.push(`--diffusion_samples ${opts.samples || 5}`);
    parts.push(`--recycling_steps ${opts.recycles || 3}`);
    if (opts.seed !== undefined) parts.push(`--seed ${opts.seed}`);
    parts.push("--output_format pdb");
    parts.push("--write_full_pae");
    if (opts.useMSAServer) parts.push("--use_msa_server");
    if (opts.potentials) parts.push("--use_potentials");
    return parts.join(" ");
  }

  /**
   * A sampling plan for exploring alternative arrangements of the same two
   * proteins. Several seeds, each producing several diffusion samples: one seed
   * with many samples explores less than several seeds do, because the initial
   * noise is what separates distinct binding modes.
   */
  function samplingPlan(opts) {
    opts = opts || {};
    const seeds = opts.seeds || [1, 2, 3, 4];
    const samples = opts.samples || 5;
    return {
      seeds, samples, total: seeds.length * samples,
      commands: seeds.map((s) => boltzCommand(Object.assign({}, opts, { seed: s, samples }))
        .replace("--out_dir results", `--out_dir results_seed${s}`)),
      note: `${seeds.length} seeds × ${samples} samples = ${seeds.length * samples} models. ` +
            "Cluster them by interface contacts afterwards to find how many genuinely different arrangements were produced.",
    };
  }

  /** A self-contained Colab cell: installs Boltz, writes the input, runs it, zips the output. */
  function colabCell(spec, opts) {
    opts = opts || {};
    const yaml = boltzYAML(Object.assign({}, spec,
      { useMSAServer: spec.useMSAServer !== undefined ? spec.useMSAServer : opts.useMSAServer }));
    const plan = samplingPlan(opts);
    const body = [
      "# Boltz-2 co-folding - paste into one Google Colab cell and run.",
      "# Runtime > Change runtime type > T4 GPU (or better) first.",
      "!pip install -q boltz",
      "",
      "yaml_text = '''" + yaml.trimEnd() + "\n'''",
      "open('input.yaml', 'w').write(yaml_text)",
      "print(yaml_text)",
      "",
    ];
    for (const cmd of plan.commands) body.push("!" + cmd);
    body.push("", "# Collect everything the analysis page needs: structures, PAE and scores.",
      "!zip -qr boltz_results.zip results_seed*",
      "from google.colab import files",
      "files.download('boltz_results.zip')");
    return body.join("\n") + "\n";
  }

  /** AlphaFold Server job JSON (protein chains only). */
  function alphafoldServerJSON(spec) {
    return JSON.stringify([{
      name: spec.name || "complex",
      modelSeeds: [],
      sequences: spec.proteins.map((p) => ({ proteinChain: { sequence: p.sequence, count: 1 } })),
      dialect: "alphafoldserver", version: 1,
    }], null, 2) + "\n";
  }

  /** ColabFold batch CSV (chains joined by a colon). */
  function colabfoldCSV(spec) {
    const name = (spec.name || "complex").replace(/[^A-Za-z0-9_-]/g, "_");
    return `id,sequence\n${name},${spec.proteins.map((p) => p.sequence).join(":")}\n`;
  }

  /** FASTA with one record per entity, for services that take it. */
  function fasta(spec) {
    let out = "";
    for (const p of spec.proteins) out += `>${p.id}\n${wrap(p.sequence)}\n`;
    return out;
  }
  const wrap = (s, n) => (s.match(new RegExp(`.{1,${n || 60}}`, "g")) || []).join("\n");

  /** Everything for one chosen service, ready to show or download. */
  function build(service, spec, opts) {
    opts = opts || {};
    // the MSA choice may arrive on either object; the spec wins
    spec = Object.assign({}, spec,
      { useMSAServer: spec.useMSAServer !== undefined ? spec.useMSAServer : opts.useMSAServer });
    switch (service) {
      case "boltz-colab":
        return [
          { name: "Colab cell", language: "python", text: colabCell(spec, opts),
            hint: "Paste this into one cell in the Boltz-2 Colab notebook and run it." },
          { name: "input.yaml", language: "yaml", text: boltzYAML(spec), download: "input.yaml" },
        ];
      case "boltz-hf":
        return [
          { name: "input.yaml", language: "yaml", text: boltzYAML(spec), download: "input.yaml",
            hint: "Upload this on the Space, or paste the sequences and SMILES into its form." },
        ];
      case "af-server":
        return [
          { name: "job.json", language: "json", text: alphafoldServerJSON(spec), download: "af_server_job.json",
            hint: "Use 'Upload JSON' on AlphaFold Server. Ligands are not included: this service does not accept arbitrary SMILES." },
        ];
      case "colabfold":
        return [
          { name: "input.csv", language: "text", text: colabfoldCSV(spec), download: "input.csv" },
          { name: "FASTA", language: "text", text: fasta(spec) },
        ];
      default:
        return [];
    }
  }

  const api = { SERVICES, build, boltzYAML, boltzCommand, samplingPlan, colabCell,
                alphafoldServerJSON, colabfoldCSV, fasta,
                urls: { COLAB_BOLTZ, COLAB_COLABFOLD, AF_SERVER, HF_BOLTZ } };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Handoff = api;
})(typeof window !== "undefined" ? window : globalThis);
