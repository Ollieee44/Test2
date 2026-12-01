/* Inputs for hosted folding services, since a browser cannot fold anything
   itself. The user runs one of these elsewhere and brings the results back.

   Boltz-2 is the default because it is the only free route that accepts an
   arbitrary SMILES string, which ternary (glue) modelling needs.
*/
(function (root) {
  "use strict";

  /* A blank notebook, deliberately: the generated cell installs Boltz, writes
     the input and runs it by itself, so it does not depend on a third-party
     notebook staying where it is. */
  const COLAB_BOLTZ = "https://colab.research.google.com/#create=true";
  const COLAB_COLABFOLD = "https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb";
  const AF_SERVER = "https://alphafoldserver.com/";
  /* Community Spaces appear and disappear, so this links to the search rather
     than to one Space that may be gone next month. simonduerr/boltz-1 was
     running on a shared A10G when this was written. */
  const HF_BOLTZ = "https://huggingface.co/spaces?search=boltz";

  const SERVICES = [
    {
      key: "boltz-colab", label: "Boltz-2 on Google Colab", url: COLAB_BOLTZ,
      ligands: true, free: true, linkText: "Open a blank Colab notebook",
      needs: "a Google account, and a GPU runtime (Runtime \u2192 Change runtime type \u2192 T4 GPU). " +
             "The free tier is time-limited and queues at busy times.",
      terms: "Boltz-2 is MIT licensed. Colab's free tier is for interactive use.",
      what: "Protein + protein + arbitrary SMILES. The only free route that can model your glue compounds. " +
            "The cell below is self-contained: it installs Boltz, runs the job and downloads the results.",
    },
    {
      key: "boltz-hf", label: "Boltz on Hugging Face", url: HF_BOLTZ,
      ligands: true, free: true, linkText: "Browse Boltz Spaces on Hugging Face",
      needs: "usually no sign-in; a shared GPU queue. These are community Spaces, so one may be " +
             "asleep, broken or gone \u2014 try another. simonduerr/boltz-1 was running when this was built.",
      terms: "Subject to each Space owner's terms.",
      what: "No notebook and no Colab GPU queue. Paste the sequences and SMILES into the Space's own " +
            "form, or upload the YAML below. Most run Boltz-1 rather than Boltz-2.",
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
    parts.push(`--recycling_steps ${opts.recycles === undefined ? 3 : opts.recycles}`);
    if (opts.seed !== undefined) parts.push(`--seed ${opts.seed}`);
    parts.push("--output_format pdb");
    parts.push("--write_full_pae");
    // Quality is left at the defaults on CPU: measurement showed the sampling
    // loop is not where a workable run is won or lost.
    if (opts.cpu) parts.push("--accelerator cpu");
    if (opts.samplingSteps) parts.push(`--sampling_steps ${opts.samplingSteps}`);
    if (opts.useMSAServer) parts.push("--use_msa_server");
    if (opts.potentials) parts.push("--use_potentials");
    return parts.join(" ");
  }

  /**
   * Settings for a run without a GPU.
   *
   * Measured on a 4-core CPU with Boltz-2 at its default quality (200 sampling
   * steps, 3 recycling steps, 1 diffusion sample):
   *
   *   58 residues  + a 13-atom ligand   ~20 s of sampling
   *   196 residues + a 65-atom ligand   4 min 2 s of sampling
   *
   * Model loading adds about 45 s, and the first run on a fresh machine also
   * downloads several GB of weights. Quality is therefore NOT reduced: cutting
   * the sampling steps saves little and costs accuracy. What is reduced is the
   * number of seeds and samples, since those multiply the whole cost.
   */
  function cpuDefaults(residues) {
    return { cpu: true, samples: 2, seeds: [1], residues: residues || null };
  }

  /**
   * Rough wall-clock estimate for a CPU run, in seconds.
   *
   * Anchored on the 196-residue measurement above and scaled quadratically with
   * length, which is how attention cost grows. Colab's free CPU runtime is
   * slower than the machine this was measured on, so the figure is doubled. It
   * is a guide for deciding whether to bother, not a promise.
   */
  function cpuEstimateSeconds(residues, samples) {
    if (!residues) return null;
    const perSample = 242 * Math.pow(residues / 196, 2);
    const load = 45;
    return Math.round((load + perSample * (samples || 1)) * 2);
  }

  function describeDuration(seconds) {
    if (seconds === null) return "unknown";
    if (seconds < 90) return "under two minutes";
    if (seconds < 3600) return `roughly ${Math.round(seconds / 60)} minutes`;
    const hours = seconds / 3600;
    return hours < 2 ? "an hour or two" : `roughly ${Math.round(hours)} hours`;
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

  /**
   * A self-contained Colab cell: installs Boltz, writes the input, runs every
   * seed and downloads the results.
   *
   * When a ligand is present it also folds the two proteins on their own. That
   * ligand-free control is what makes the ternary model interpretable: without
   * it there is nothing to compare against, and "the ligand touches both
   * chains" says little on its own. The analysis page looks for both in the
   * same import.
   */
  function colabCell(spec, opts) {
    opts = opts || {};
    const useMSA = spec.useMSAServer !== undefined ? spec.useMSAServer : opts.useMSAServer;
    const holo = Object.assign({}, spec, { useMSAServer: useMSA });
    const hasLigand = (spec.ligands || []).length > 0;
    const apo = Object.assign({}, holo, { ligands: [] });
    const plan = samplingPlan(Object.assign({}, opts, { useMSAServer: useMSA }));
    const Q = "'''";

    const body = [
      opts.cpu
        ? "# Boltz-2 co-folding WITHOUT a GPU. Paste this into one Google Colab cell and run it."
        : "# Boltz-2 co-folding. Paste this whole thing into one Google Colab cell and run it.",
      opts.cpu
        ? "# Full quality, one seed: on a CPU it is the seeds and samples that cost, not the steps."
        : "# FIRST: Runtime > Change runtime type > T4 GPU (or better), then Save.",
      opts.cpu
        ? "# Measured: 196 residues plus a 65-atom ligand took about 4 minutes per sample."
        : "# The first run downloads the model weights (a few GB), so it takes a while.",
      "",
      "import torch",
      opts.cpu
        ? "print('Running on CPU' if not torch.cuda.is_available() else 'A GPU is free after all: '"
          + " + torch.cuda.get_device_name(0))"
        : "assert torch.cuda.is_available(), (",
      opts.cpu ? null
        : "    'No GPU attached. Runtime > Change runtime type > T4 GPU, then run this cell again.')",
      opts.cpu ? null : "print('GPU:', torch.cuda.get_device_name(0))",
      "",
      "!pip install -q boltz",
      "",
      "complex_yaml = " + Q + boltzYAML(holo).trimEnd() + "\n" + Q,
      "open('complex.yaml', 'w').write(complex_yaml)",
      "print(complex_yaml)",
    ];
    if (hasLigand) {
      body.push("",
        "# The same two proteins without the ligand: the control the analysis needs.",
        "apo_yaml = " + Q + boltzYAML(apo).trimEnd() + "\n" + Q,
        "open('apo.yaml', 'w').write(apo_yaml)");
    }
    body.push("");

    const run = (file, label, seed) =>
      "!" + boltzCommand(Object.assign({}, opts, { seed, samples: plan.samples, useMSAServer: useMSA }))
        .replace("boltz predict input.yaml", "boltz predict " + file)
        .replace("--out_dir results", "--out_dir results/" + label + "_seed" + seed);

    for (const seed of plan.seeds) body.push(run("complex.yaml", hasLigand ? "withligand" : "complex", seed));
    if (hasLigand) {
      body.push("");
      for (const seed of plan.seeds) body.push(run("apo.yaml", "noligand", seed));
    }
    body.push("",
      "# One zip holding every model, its PAE and its scores. Import this whole file.",
      "!zip -qr boltz_results.zip results",
      "from google.colab import files",
      "files.download('boltz_results.zip')");
    return body.filter((line) => line !== null).join("\n") + "\n";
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
          { name: "Paste this into Colab", language: "python", text: colabCell(spec, opts),
            primary: true,
            hint: (spec.ligands || []).length
              ? "This is the only thing you need. Copy it into one empty cell and run it. It writes " +
                "the input itself, folds the two proteins with your molecule AND without it \u2014 that " +
                "ligand-free control is what makes the result readable \u2014 and downloads one zip to import."
              : "This is the only thing you need. Copy it into one empty cell and run it. It writes the " +
                "input itself and downloads a zip to import." },
          { name: "input.yaml", language: "yaml", text: boltzYAML(spec), download: "input.yaml",
            optional: true,
            hint: "Not needed for Colab: the cell above already contains this and writes it out. " +
                  "Take it if you want to run Boltz somewhere else, such as your own GPU." },
        ];
      case "boltz-hf":
        return [
          { name: "input.yaml", language: "yaml", text: boltzYAML(spec), download: "input.yaml",
            primary: true,
            hint: "Upload this on the Space, or paste the sequences and SMILES into its form." },
        ];
      case "af-server":
        return [
          { name: "job.json", language: "json", text: alphafoldServerJSON(spec), download: "af_server_job.json",
            primary: true,
            hint: "Use 'Upload JSON' on AlphaFold Server. Ligands are not included: this service does not accept arbitrary SMILES." },
        ];
      case "colabfold":
        return [
          { name: "input.csv", language: "text", text: colabfoldCSV(spec), download: "input.csv",
            primary: true, hint: "Upload this in the notebook's batch mode." },
          { name: "FASTA", language: "text", text: fasta(spec), optional: true,
            hint: "The same sequences as FASTA, if a service asks for that instead." },
        ];
      default:
        return [];
    }
  }

  const api = { SERVICES, build, boltzYAML, boltzCommand, cpuDefaults, cpuEstimateSeconds,
                describeDuration, samplingPlan, colabCell,
                alphafoldServerJSON, colabfoldCSV, fasta,
                urls: { COLAB_BOLTZ, COLAB_COLABFOLD, AF_SERVER, HF_BOLTZ } };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.Handoff = api;
})(typeof window !== "undefined" ? window : globalThis);
