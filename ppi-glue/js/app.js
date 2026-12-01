/* Glue Lens: page routing, workflow state and the views.

   Everything runs in the page. The only network calls are to public data
   services (RCSB, UniProt, AlphaFold DB, ChEMBL, PubChem) and they are only
   made when the user asks for a lookup.
*/
(function () {
  "use strict";
  const { el, clear, button, field, table, metric, help, badge, notice, pre,
          download, tabs, busy, busyDetail, done, toast, breathe, fmt } = UI;

  const SAMPLES = [
    { id: "1BRS", chains: ["A", "D"], label: "Barnase + barstar",
      note: "a very tight two-protein interface, no ligand" },
    { id: "1FAP", chains: ["A", "B"], label: "FKBP12 + rapamycin + mTOR",
      note: "the textbook molecular glue" },
    { id: "5T35", chains: ["D", "A"], label: "CRBN + ligand + DDB1",
      note: "degrader chemistry" },
    { id: "1MF8", chains: ["C", "A"], label: "Cyclophilin A + cyclosporin + calcineurin",
      note: "a cyclic peptide glue" },
  ];

  const state = {
    route: "start",
    tab: "interface",
    source: null,          // {kind, id, filename, info}
    structure: null,       // parsed structure
    pick: { A: null, B: null },
    analysis: null,
    pockets: null,
    pocketIndex: 0,
    profile: null,
    candidates: null,
    chemotypes: null,
    ligandInfo: null,      // bridging analysis for a ligand in the structure
    reference: null,       // {structure, pick} for comparison
    comparison: null,
    imported: null,        // {models: [], clusters: []}
    cofold: { A: null, B: null, ligands: [], service: "boltz-colab", useMSAServer: false,
              seeds: [1, 2, 3, 4], samples: 5, cpu: false },
    viewer: null,
    viewOpts: { mode: "chain", style: "cartoon", showPocket: false, showContacts: false, surface: false },
  };
  window.__glueLens = state;   // handy when debugging in the console

  /* ------------------------------------------------------------- routing */
  function route() {
    const hash = (location.hash || "#/").replace(/^#\/?/, "");
    const [page] = hash.split("?");
    state.route = page || "start";
    render();
  }

  function go(page) {
    if (location.hash === "#/" + page) render();
    else location.hash = "#/" + page;
  }

  function render() {
    const main = clear(document.getElementById("main"));
    document.querySelectorAll("[data-nav]").forEach((a) => {
      a.classList.toggle("on", a.dataset.nav === state.route);
    });
    state.viewer = null;
    const page = {
      start: pageStart, chains: pageChains, results: pageResults,
      import: pageImport, cofold: pageCofold, about: pageAbout,
    }[state.route] || pageStart;
    page(main);
  }

  /* ---------------------------------------------------------- start page */
  function pageStart(main) {
    const pdbInput = el("input", { type: "text", placeholder: "e.g. 1FAP", maxlength: "12",
      onKeyDown: (e) => { if (e.key === "Enter") loadEntry(pdbInput.value); } });

    const fileInput = el("input", { type: "file", multiple: true, accept: ".pdb,.cif,.mmcif,.ent,.zip,.gz",
      onChange: (e) => loadFiles(e.target.files) });

    const searchInput = el("input", { type: "text", placeholder: "e.g. cereblon degrader",
      onKeyDown: (e) => { if (e.key === "Enter") searchPDB(searchInput.value, results); } });
    const results = el("div.search-results");

    main.appendChild(el("div.hero", [
      el("h1", "Look at a protein–protein interface, find the pocket, and triage chemistry for it"),
      el("p.lede", "Everything here runs in this page. Nothing is installed, and no structure you " +
        "upload leaves your machine. Folding itself needs a GPU, so that one step is handed off to a " +
        "free hosted service and the results come back here."),
    ]));

    main.appendChild(el("div.start-grid", [
      el("section.card", [
        el("h2", "Analyse an existing complex"),
        el("p.muted", "A PDB entry, or a prediction you already have. Two protein chains that touch."),
        el("div.row", [
          field("PDB entry code", pdbInput, "four characters, e.g. 1FAP"),
          button("Load", { class: "primary", onClick: () => loadEntry(pdbInput.value) }),
        ]),
        el("div.or", "or"),
        field("Upload structure files", fileInput,
          "PDB or mmCIF. Add PAE and score files, or a whole results zip, and they will be read too."),
        el("div.or", "or"),
        el("div.row", [
          field("Search the PDB by words", searchInput),
          button("Search", { onClick: () => searchPDB(searchInput.value, results) }),
        ]),
        results,
      ]),
      el("section.card", [
        el("h2", "Set up a prediction"),
        el("p.muted", "Build the input for a hosted folding run: two proteins, and optionally a " +
          "small molecule to model a ternary complex."),
        el("p", ["Fill each protein slot from a PDB entry, a UniProt accession or a pasted sequence. ",
          "Chains may come from two different entries."]),
        button("Open the co-fold builder →", { class: "primary", onClick: () => go("cofold") }),
        el("div.hr"),
        el("h3", "Known glue systems to start from"),
        el("div.samples", SAMPLES.map((s) =>
          el("button.sample", { type: "button", onClick: () => loadEntry(s.id, s.chains) }, [
            el("strong", s.id), el("span", s.label), el("span.muted", s.note),
          ]))),
      ]),
    ]));

    main.appendChild(el("div.caveat", [
      el("strong", "What this does not do. "),
      "It does not predict whether a compound works. Co-folding models are unreliable for glue " +
      "ternary complexes, and no scoring here is a substitute for an assay. ",
      el("a", { href: "#/about" }, "The full list of limits is here."),
    ]));
  }

  async function searchPDB(text, container) {
    if (!text || text.trim().length < 2) return;
    clear(container);
    busy("Searching the PDB", text);
    try {
      const ids = await Sources.searchPDB(text.trim(), 12);
      if (!ids.length) { container.appendChild(notice("Nothing matched that search.")); return; }
      const rows = [];
      for (const id of ids.slice(0, 8)) {
        try {
          const info = await Sources.fetchEntryInfo(id);
          rows.push(info);
        } catch (e) { /* skip */ }
      }
      container.appendChild(el("div.hits", rows.map((info) =>
        el("button.hit", { type: "button", onClick: () => loadEntry(info.id) }, [
          el("strong", info.id),
          el("span", info.title || "(untitled)"),
          el("span.muted", [info.method, info.resolution ? `${info.resolution} Å` : null,
            fmt.plural(info.entities.length, "entity")].filter(Boolean).join(" · ")),
        ]))));
    } catch (e) {
      container.appendChild(notice(e.message, "err"));
    } finally { done(); }
  }

  async function loadEntry(code, preferChains) {
    const id = Sources.normalisePdbId(code);
    if (!id) { toast("That does not look like a PDB entry code.", "err"); return; }
    busy("Fetching " + id, "from RCSB");
    try {
      const [file, info] = await Promise.all([
        Sources.fetchEntryFile(id),
        Sources.fetchEntryInfo(id).catch(() => null),
      ]);
      busyDetail("reading the coordinates");
      await breathe();
      const structure = Struct.parse(file.text, file.filename);
      state.source = { kind: "pdb", id, filename: file.filename, info, text: file.text };
      state.structure = structure;
      resetDerived();
      const prot = structure.proteinChains;
      const want = preferChains && preferChains.every((c) => prot.some((p) => p.name === c))
        ? preferChains : null;
      state.pick.A = want ? want[0] : (prot[0] ? prot[0].name : null);
      state.pick.B = want ? want[1] : (prot[1] ? prot[1].name : null);
      go("chains");
    } catch (e) {
      toast(e.message, "err");
    } finally { done(); }
  }

  async function loadFiles(files) {
    if (!files || !files.length) return;
    busy("Reading files", `${files.length} file${files.length === 1 ? "" : "s"}`);
    try {
      const ingested = await Predictions.ingest(Array.from(files), window.fflate);
      if (!ingested.structures.length) {
        toast("No structure file was found among those files.", "err");
        return;
      }
      if (ingested.structures.length > 1 || ingested.confidences.length) {
        state.imported = { raw: ingested, models: null, clusters: null, pick: { A: null, B: null } };
        go("import");
        return;
      }
      const s = ingested.structures[0];
      const structure = Struct.parse(s.text, s.name);
      state.source = { kind: "file", id: s.name, filename: s.name, info: null, text: s.text };
      state.structure = structure;
      resetDerived();
      const prot = structure.proteinChains;
      state.pick.A = prot[0] ? prot[0].name : null;
      state.pick.B = prot[1] ? prot[1].name : null;
      go("chains");
    } catch (e) {
      toast(e.message, "err");
    } finally { done(); }
  }

  function resetDerived() {
    state.analysis = null; state.pockets = null; state.profile = null;
    state.candidates = null; state.comparison = null; state.ligandInfo = null;
    state.pocketIndex = 0; state.tab = "interface";
  }

  /* --------------------------------------------------------- chain picker */
  function pageChains(main) {
    if (!state.structure) { go("start"); return; }
    const st = state.structure;
    const info = state.source.info;
    const prot = st.proteinChains;

    main.appendChild(el("div.page-head", [
      el("div", [
        el("h1", info ? `${state.source.id} — ${info.title || ""}` : state.source.filename),
        el("div.sub", info
          ? [info.method, info.resolution ? `${info.resolution} Å resolution` : null,
             info.released ? `released ${info.released.slice(0, 10)}` : null].filter(Boolean).join(" · ")
          : `${fmt.plural(prot.length, "protein chain")} in this file`),
      ]),
      el("div.actions", [
        button("Start again", { onClick: () => go("start") }),
      ]),
    ]));

    if (Struct.looksLikePLDDT(st)) {
      main.appendChild(notice("The B-factor column looks like pLDDT, so this is treated as a " +
        "prediction and confidence scores will be reported.", "info"));
    }

    const rows = prot.map((c) => {
      const entity = info ? Sources.entityForChain(info, c.name) : null;
      return { name: c.name, length: c.length, description: entity ? entity.description : "",
               uniprot: entity ? entity.uniprot : null, organism: entity ? entity.organism : "",
               sequence: c.sequence, full: entity ? entity.sequence : null };
    });

    const pickRow = (which, name) => {
      if (state.pick[which === "A" ? "B" : "A"] === name) {
        // swap rather than let both slots hold the same chain
        state.pick[which === "A" ? "B" : "A"] = state.pick[which];
      }
      state.pick[which] = name;
      render();
    };

    main.appendChild(el("section.card", [
      el("h2", "Choose the two chains to compare"),
      table([
        { label: "", cell: (r) => el("div.pickers", [
            el("button.pick" + (state.pick.A === r.name ? ".on.a" : ""), { type: "button",
              onClick: () => pickRow("A", r.name), title: "Use as protein A" }, "A"),
            el("button.pick" + (state.pick.B === r.name ? ".on.b" : ""), { type: "button",
              onClick: () => pickRow("B", r.name), title: "Use as protein B" }, "B"),
          ]) },
        { label: "Chain", cell: (r) => el("strong", r.name) },
        { label: "Residues", num: true, key: "length" },
        { label: "Description", cell: (r) => el("div", [
            r.description || el("span.muted", "—"),
            r.organism ? el("div.muted.small", r.organism) : null,
          ]) },
        { label: "UniProt", cell: (r) => r.uniprot
            ? el("a", { href: `https://www.uniprot.org/uniprotkb/${r.uniprot}`, target: "_blank",
                        rel: "noopener" }, r.uniprot)
            : el("span.muted", "—") },
        { label: "Sequence", cell: (r) => el("code.seq-snip", { title: r.sequence },
            r.sequence.slice(0, 18) + (r.sequence.length > 18 ? "…" : "")) },
      ], rows),
    ]));

    if (st.ligands.length) {
      main.appendChild(el("section.card", [
        el("h2", "Small molecules in this structure"),
        el("p.muted", "These are removed before pocket detection, so a known ligand's own site can " +
          "be found independently. Ions and common additives are ignored."),
        el("div.chips", st.ligands.map((l) =>
          el("span.chip", [el("strong", l.resname), ` chain ${l.chain} · ${l.xyz.length} atoms`,
            l.composite ? el("span.muted", " (joined residues)") : null]))),
      ]));
    }

    const canGo = state.pick.A && state.pick.B && state.pick.A !== state.pick.B;
    main.appendChild(el("div.cta-row", [
      button("Analyse the interface", { class: "primary", disabled: !canGo ? true : null,
        onClick: () => runAnalysis() }),
      button("Use these sequences to set up a prediction", {
        disabled: !canGo ? true : null,
        onClick: () => {
          const a = rows.find((r) => r.name === state.pick.A);
          const b = rows.find((r) => r.name === state.pick.B);
          state.cofold.A = { label: `${state.source.id || "chain"} ${a.name}`,
                             sequence: a.full || a.sequence,
                             note: a.full && a.full !== a.sequence
                               ? "full construct sequence from the entry, including residues missing from the coordinates"
                               : null };
          state.cofold.B = { label: `${state.source.id || "chain"} ${b.name}`,
                             sequence: b.full || b.sequence,
                             note: b.full && b.full !== b.sequence
                               ? "full construct sequence from the entry, including residues missing from the coordinates"
                               : null };
          go("cofold");
        } }),
      !canGo ? el("span.muted", "Pick a different chain for each slot.") : null,
    ]));
  }

  /* ------------------------------------------------------------ analysis */
  async function runAnalysis() {
    const st = state.structure;
    const A = st.chains.find((c) => c.name === state.pick.A);
    const B = st.chains.find((c) => c.name === state.pick.B);
    busy("Analysing the interface", `${A.name} against ${B.name}`);
    try {
      await breathe();
      const hasPLDDT = Struct.looksLikePLDDT(st);
      const opts = { hasPLDDT, plddtScale: hasPLDDT ? Struct.plddtScale(st) : 1 };
      if (state.source.pae) opts.pae = state.source.pae;
      if (state.source.scores) opts.scores = state.source.scores;
      state.analysis = Iface.analyse(A, B, opts);

      // if a ligand sits at this interface, describe how it bridges
      state.ligandInfo = null;
      if (st.ligands.length) {
        const scored = st.ligands.map((l) => ({ ligand: l, contacts: Iface.ligandContacts(l, A, B) }))
          .sort((x, y) => (y.contacts.A + y.contacts.B) - (x.contacts.A + x.contacts.B));
        const best = scored.find((s) => s.contacts.bridging) || scored[0];
        if (best && (best.contacts.A || best.contacts.B)) state.ligandInfo = best;
      }

      busyDetail("looking for pockets at the interface");
      await breathe();
      state.pockets = Pockets.detect([A, B], { spacing: 0.9 });
      state.pocketIndex = 0;
      state.profile = state.pockets.pockets.length
        ? Chem.pocketProfile(state.pockets.pockets[0]) : null;
      state.tab = "interface";
      go("results");
    } catch (e) {
      toast(e.message, "err");
      console.error(e);
    } finally { done(); }
  }

  /* ------------------------------------------------------------- results */
  function pageResults(main) {
    if (!state.analysis) { go(state.structure ? "chains" : "start"); return; }
    const a = state.analysis;
    const names = { A: state.pick.A, B: state.pick.B };

    main.appendChild(el("div.page-head", [
      el("div", [
        el("h1", [
          el("span.chain-dot.a"), ` ${state.pick.A} `,
          el("span.muted", "+"), el("span.chain-dot.b"), ` ${state.pick.B} `,
          el("span.muted.small", state.source.id || state.source.filename),
        ]),
        el("div.sub", `${fmt.plural(a.metrics.nResiduesA, "residue")} and ${a.metrics.nResiduesB} residues; ` +
          `${fmt.plural(a.metrics.nContacts, "residue contact")} across the interface`),
      ]),
      el("div.actions", [
        button("Change chains", { onClick: () => go("chains") }),
        button("Export", { onClick: () => exportMenu() }),
      ]),
    ]));

    main.appendChild(verdictBox(a.metrics.verdict, a.metrics));
    main.appendChild(tabs([
      { key: "interface", label: "Interface" },
      { key: "pockets", label: "Pockets", count: state.pockets ? state.pockets.pockets.length : 0 },
      { key: "chemistry", label: "Chemistry" },
      { key: "compare", label: "Compare" },
      { key: "confidence", label: "Confidence" },
    ], state.tab, (k) => { state.tab = k; render(); }));

    const body = el("div.tab-body");
    main.appendChild(body);
    ({ interface: tabInterface, pockets: tabPockets, chemistry: tabChemistry,
       compare: tabCompare, confidence: tabConfidence }[state.tab] || tabInterface)(body, a, names);
  }

  function verdictBox(verdict, metrics) {
    const label = { high: "Looks like a real interface", medium: "Mixed signals",
                    low: "Weak or unconvincing", na: "Experimental structure" }[verdict.level];
    return el("div.verdict." + verdict.level, [
      el("strong", label),
      el("ul", verdict.notes.map((n) => el("li", n))),
    ]);
  }

  /* ----------------------------------------------------- interface tab */
  function tabInterface(body, a, names) {
    const m = a.metrics;
    const left = el("div.stack");
    const right = el("div.stack");

    left.appendChild(viewerCard({
      interface: { A: a.interface.A.map((r) => parseInt(r.seqid, 10)),
                   B: a.interface.B.map((r) => parseInt(r.seqid, 10)) },
      contacts: a.hbonds.concat(a.saltBridges.map((s) => Object.assign({ kind: "salt" }, s))),
    }));

    const cards = [
      metric("Residue contacts", m.nContacts, { help: "Residue pairs with heavy atoms within 5 Å." }),
      metric("Buried surface", fmt.area(m.bsaTotal), { help:
        "Total surface area buried on both sides when the two chains come together. " +
        "A typical specific interface buries 1200–2000 Å² in total." }),
      metric("Hydrogen bonds", m.nHbonds, { help:
        "Donor–acceptor heavy atoms within 3.5 Å. Geometry is not checked, so this is an upper bound." }),
      metric("Salt bridges", m.nSaltBridges, { help:
        "Asp/Glu carboxylate oxygen within 4 Å of a Lys/Arg/His nitrogen." }),
    ];
    if (m.nClashes) cards.push(metric("Clashes", m.nClashes, { level: m.nClashes > 10 ? "low" : "medium",
      help: "Inter-chain heavy atoms closer than 2.2 Å." }));
    if (m.pdockq !== undefined) cards.push(metric("pDockQ", fmt.num(m.pdockq, 2),
      { level: m.pdockq >= 0.5 ? "high" : m.pdockq >= 0.23 ? "medium" : "low",
        help: "Predicted interface quality from interface pLDDT and contact count (Bryant 2022). " +
              "0.23 and 0.5 are the usual thresholds." }));
    if (m.ipsae !== undefined) cards.push(metric("ipSAE", fmt.num(m.ipsae, 2),
      { level: m.ipsae >= 0.6 ? "high" : m.ipsae >= 0.3 ? "medium" : "low",
        help: "Interface score from PAE between interacting residues (Dunbrack 2025). " +
              "More discriminating than ipTM for small interfaces." }));
    if (m.iptm !== undefined) cards.push(metric("ipTM", fmt.num(m.iptm, 2),
      { level: m.iptm >= 0.8 ? "high" : m.iptm >= 0.6 ? "medium" : "low",
        help: "Interface predicted TM-score, as reported by the folding model." }));
    if (m.lis !== undefined) cards.push(metric("LIS", fmt.num(m.lis, 2),
      { help: "Local interaction score: mean inverted PAE over contacts below 12 Å (Kim 2024)." }));
    if (m.interfacePlddt !== null && m.interfacePlddt !== undefined) {
      cards.push(metric("Interface pLDDT", fmt.num(m.interfacePlddt, 1),
        { help: "Mean pLDDT over interface residues." }));
    }
    right.appendChild(el("section.card", [el("h2", "Interface measures"), el("div.metrics", cards)]));

    if (state.ligandInfo) right.appendChild(ligandCard(state.ligandInfo, names));

    const resTable = (side, chainName) => {
      const rows = a.interface[side];
      return el("section.card", [
        el("h2", [el("span.chain-dot." + side.toLowerCase()), ` Chain ${chainName}: ` +
          fmt.plural(rows.length, "interface residue")]),
        rows.length ? table([
          { label: "Residue", cell: (r) => el("strong", r.resname + r.seqid) },
          { label: "Buried", num: true, cell: (r) => fmt.area(r.bsa) },
          state.analysis.hasPLDDT ? { label: "pLDDT", num: true, cell: (r) => fmt.num(r.plddt, 1) } : null,
          { label: "Touches", cell: (r) => r.partners.join(", ") || el("span.muted", "—") },
          { label: "Bonds", cell: (r) => r.interactions.length
              ? el("span", r.interactions.map((i) => badge(i, i === "clash" ? "low" : null)))
              : el("span.muted", "—") },
        ].filter(Boolean), rows, {
          onRow: (r) => { if (state.viewer) state.viewer.focusOn(chainName, r.seqid); },
        }) : notice("No residues are in contact on this side."),
      ]);
    };

    const bonds = a.hbonds.concat(a.saltBridges.map((s) => Object.assign({}, s, { salt: true })));
    const bondCard = el("section.card", [
      el("h2", "Polar contacts across the interface"),
      bonds.length ? table([
        { label: "Type", cell: (b) => badge(b.salt ? "salt bridge" : "H-bond", b.salt ? "low" : null) },
        { label: `Chain ${names.A}`, cell: (b) => `${b.resA.resname}${b.resA.seqid} ${b.atomA}` },
        { label: `Chain ${names.B}`, cell: (b) => `${b.resB.resname}${b.resB.seqid} ${b.atomB}` },
        { label: "Distance", num: true, cell: (b) => `${fmt.num(b.dist, 2)} Å` },
      ], bonds.sort((x, y) => x.dist - y.dist)) : notice("No hydrogen bonds or salt bridges found."),
    ]);

    body.appendChild(el("div.result-grid", [left, right]));
    body.appendChild(el("div.grid2", [resTable("A", names.A), resTable("B", names.B)]));
    body.appendChild(bondCard);
  }

  function ligandCard(info, names) {
    const c = info.contacts;
    const lig = info.ligand;
    return el("section.card.ligand-card", [
      el("h2", [el("span.chain-dot.lig"), ` ${lig.resname} in the structure`]),
      c.bridging
        ? notice(`This molecule touches both proteins — ${fmt.plural(c.A, "residue")} on ` +
            `${names.A} and ${c.B} on ${names.B} — so it sits across the interface.`, "good")
        : notice(`This molecule only touches ${c.A ? names.A : names.B}, so it is not bridging ` +
            "the two proteins in this structure.", "warn"),
      el("div.metrics", [
        metric(`Contacts on ${names.A}`, c.A),
        metric(`Contacts on ${names.B}`, c.B),
        metric("Ligand buried", fmt.pct(c.ligandBuriedFraction),
          { help: "Fraction of the ligand's own surface hidden by the two proteins." }),
        metric("Atoms", lig.xyz.length),
      ]),
      el("details", [
        el("summary", "Which residues it touches"),
        el("div.kv", [
          el("dt", names.A), el("dd", c.detail.A.residues.map((r) => r.resname + r.seqid).join(", ") || "—"),
          el("dt", names.B), el("dd", c.detail.B.residues.map((r) => r.resname + r.seqid).join(", ") || "—"),
        ]),
      ]),
      button("Look this compound up", { class: "small", onClick: () => lookupLigand(lig.resname) }),
    ]);
  }

  async function lookupLigand(code) {
    busy("Looking up " + code, "RCSB chemical component dictionary");
    try {
      const info = await Sources.fetchLigandInfo(code);
      state.cofold.ligands = state.cofold.ligands.filter((l) => l.code !== code);
      state.cofold.ligands.push({ code, name: info.name, smiles: info.smiles, mw: info.weight });
      toast(`${code}: ${info.name} — added to the co-fold builder.`);
    } catch (e) { toast(e.message, "err"); } finally { done(); }
  }

  /* ------------------------------------------------------ viewer widget */
  function viewerCard(extra) {
    const host = el("div.viewer");
    const card = el("section.card.viewer-card", [host]);
    const modes = [
      { key: "chain", label: "By chain" },
      state.analysis && state.analysis.hasPLDDT ? { key: "plddt", label: "By pLDDT" } : null,
      { key: "interface", label: "Interface" },
    ].filter(Boolean);

    const toolbar = el("div.viewer-tools", [
      el("div.seg", modes.map((m) => el("button" + (state.viewOpts.mode === m.key ? ".on" : ""),
        { type: "button", onClick: () => { state.viewOpts.mode = m.key; paint(); } }, m.label))),
      el("label.check", [
        el("input", { type: "checkbox", checked: state.viewOpts.showContacts ? true : null,
          onChange: (e) => { state.viewOpts.showContacts = e.target.checked; paint(); } }),
        "Polar contacts",
      ]),
      state.pockets && state.pockets.pockets.length ? el("label.check", [
        el("input", { type: "checkbox", checked: state.viewOpts.showPocket ? true : null,
          onChange: (e) => { state.viewOpts.showPocket = e.target.checked; paint(); } }),
        "Pocket",
      ]) : null,
      el("label.check", [
        el("input", { type: "checkbox", checked: state.viewOpts.surface ? true : null,
          onChange: (e) => { state.viewOpts.surface = e.target.checked; paint(); } }),
        "Surface",
      ]),
      button("Fit", { class: "small", onClick: () => state.viewer && state.viewer.zoomAll() }),
      button("Spin", { class: "small", onClick: (e) => {
        const on = e.target.dataset.on !== "1";
        e.target.dataset.on = on ? "1" : "0";
        e.target.classList.toggle("on", on);
        if (state.viewer) state.viewer.spin(on);
      } }),
      button("PNG", { class: "small", onClick: () => {
        if (!state.viewer) return;
        const a = el("a", { href: state.viewer.png(), download: `${state.source.id || "model"}_view.png` });
        document.body.appendChild(a); a.click(); document.body.removeChild(a);
      } }),
    ]);
    card.appendChild(toolbar);
    card.appendChild(el("div.legend", legendFor()));

    function paint() {
      if (!state.viewer) return;
      const pocket = state.pockets && state.pockets.pockets[state.pocketIndex];
      state.viewer.render(Object.assign({}, state.viewOpts, {
        chains: { A: state.pick.A, B: state.pick.B }, pocket,
        ligandNames: ligandResidueNames(),
      }, extra || {}));
      clear(card.querySelector(".legend"));
      UI.append(card.querySelector(".legend"), legendFor());
      card.querySelectorAll(".seg button").forEach((b) => {
        b.classList.toggle("on", b.textContent === (modes.find((m) => m.key === state.viewOpts.mode) || {}).label);
      });
    }

    setTimeout(() => {
      try {
        state.viewer = new View.Viewer(host);
        const fmtName = /\.cif$/i.test(state.source.filename || "") ? "cif" : "pdb";
        state.viewer.load(state.source.text, fmtName, "main");
        paint();
        state.viewer.zoomAll();
      } catch (e) {
        clear(host).appendChild(notice("The 3D viewer could not start: " + e.message, "err"));
      }
    }, 0);

    return card;
  }

  /** Residue names the parser treated as ligands, for the viewer to style.
      A composite ligand (a cyclic peptide, say) carries the names of its parts. */
  function ligandResidueNames() {
    if (!state.structure) return [];
    const names = new Set();
    for (const l of state.structure.ligands) {
      if (l.composite && l.parts) l.parts.forEach((p) => names.add(p.replace(/[0-9]+$/, "")));
      else names.add(l.resname);
    }
    return [...names];
  }

  function legendFor() {
    if (state.viewOpts.mode === "plddt") {
      return View.PLDDT_BANDS.map((b) =>
        el("span", [el("i", { style: `background:${b.colour}` }), b.label]));
    }
    const items = [
      el("span", [el("i", { style: `background:${View.CHAIN_A}` }), `chain ${state.pick.A}`]),
      el("span", [el("i", { style: `background:${View.CHAIN_B}` }), `chain ${state.pick.B}`]),
    ];
    if (state.structure && state.structure.ligands.length) {
      items.push(el("span", [el("i", { style: `background:${View.LIGAND}` }), "ligand"]));
    }
    if (state.viewOpts.showPocket) items.push(el("span", [el("i", { style: "background:#22c55e" }), "pocket"]));
    if (state.viewOpts.showContacts) {
      items.push(el("span", [el("i", { style: "background:#eab308" }), "H-bond"]));
      items.push(el("span", [el("i", { style: "background:#ef4444" }), "salt bridge"]));
    }
    return items;
  }

  /* -------------------------------------------------------- pockets tab */
  function tabPockets(body, a, names) {
    const found = state.pockets;
    if (!found || !found.pockets.length) {
      body.appendChild(notice("No enclosed pocket was found at this interface. Flat interfaces are " +
        "common and are the hard case for glue discovery: there is nowhere for a small molecule to sit."));
      return;
    }
    const pockets = found.pockets;
    const current = pockets[state.pocketIndex] || pockets[0];

    body.appendChild(el("p.lede", [
      `${fmt.plural(pockets.length, "pocket")} found. `,
      "Ranked by how suitable each looks for a molecule that bridges both proteins: size in a " +
      "tractable band, how enclosed it is, and how evenly the two chains line it. ",
      el("strong", "This ranking is geometry only"), " — it says nothing about whether a ligand would bind.",
    ]));

    const left = el("div.stack");
    state.viewOpts.showPocket = true;
    left.appendChild(viewerCard({
      interface: { A: a.interface.A.map((r) => parseInt(r.seqid, 10)),
                   B: a.interface.B.map((r) => parseInt(r.seqid, 10)) },
    }));

    const right = el("div.stack", [
      el("section.card", [
        el("h2", "Pockets at this interface"),
        table([
          { label: "#", cell: (p) => el("strong", String(p.rank)) },
          { label: "Volume", num: true, cell: (p) => `${Math.round(p.volume)} Å³` },
          { label: "Enclosed", num: true, cell: (p) => fmt.pct(p.buriedness) },
          { label: "Spans both", cell: (p) => p.spanning
              ? badge("yes", "high") : badge("one chain only", "low") },
          { label: "Priority", num: true, cell: (p) => fmt.num(p.glueScore, 2) },
        ], pockets, {
          tableClass: "models-table",
          rowClass: (p) => p === current ? "on" : "",
          onRow: (p) => {
            state.pocketIndex = pockets.indexOf(p);
            state.profile = Chem.pocketProfile(p);
            state.candidates = null;
            render();
          },
        }),
      ]),
    ]);

    const prof = Chem.pocketProfile(current);
    right.appendChild(el("section.card", [
      el("h2", `Pocket ${current.rank} in detail`),
      el("p", Pockets.describe(current, { [state.pick.A]: `chain ${state.pick.A}`,
                                          [state.pick.B]: `chain ${state.pick.B}` })),
      el("div.metrics", [
        metric("Volume", `${Math.round(current.volume)} Å³`),
        metric("Longest axis", `${current.extent.longest} Å`),
        metric("Enclosed", fmt.pct(current.buriedness), { help:
          "Mean fraction of the seven scan directions that hit protein on both sides. " +
          "Higher means more of a hole and less of a dent." }),
        metric("Lining carbon", fmt.pct(current.hydrophobicFraction)),
      ]),
      el("h3", "What could fit"),
      el("p", Chem.describeProfile(prof)),
      el("h3", "Residues lining it"),
      el("div.chips", current.residues.slice(0, 28).map((r) =>
        el("span.chip" + (r.chain === state.pick.A ? ".a" : ".b"),
          { onClick: () => state.viewer && state.viewer.focusOn(r.chain, r.seqid) },
          `${r.resname}${r.seqid} ${r.chain}`))),
      current.residues.length > 28 ? el("p.muted.small", `and ${current.residues.length - 28} more`) : null,
      el("div.cta-row", [
        button("Find chemical matter for this pocket →", { class: "primary",
          onClick: () => { state.profile = prof; state.tab = "chemistry"; render(); } }),
      ]),
    ]));

    body.appendChild(el("div.result-grid", [left, right]));
  }

  /* ------------------------------------------------------ chemistry tab */
  function tabChemistry(body, a, names) {
    if (!state.pockets || !state.pockets.pockets.length) {
      body.appendChild(notice("Chemical triage needs a pocket. None was found at this interface."));
      return;
    }
    const pocket = state.pockets.pockets[state.pocketIndex];
    const profile = state.profile || Chem.pocketProfile(pocket);
    state.profile = profile;

    body.appendChild(el("div.caveat.strong", [
      el("strong", "Read this first. "),
      "Nothing below predicts activity. The score is a filter on whether a molecule could physically " +
      "occupy this pocket, plus its resemblance to compounds already known to stabilise an interface. " +
      "Measured on known glue complexes, pocket chemistry does not predict ligand chemistry: the carbon " +
      "fraction and hydrogen-bonding counts of these pockets are nearly identical across very different " +
      "ligands, so they are shown but never scored. Real triage happens when you co-fold a candidate " +
      "and test whether it bridges both proteins.",
    ]));

    body.appendChild(el("section.card", [
      el("h2", `Searching for pocket ${pocket.rank}`),
      el("p", Chem.describeProfile(profile)),
      el("div.notice.warn", [
        el("strong", "Privacy: "),
        "a similarity or substructure search sends the query structure to ChEMBL or PubChem, which is " +
        "a disclosure. Property searches send only numbers. A local SMILES file is never uploaded.",
      ]),
      el("div.search-row", [
        button("Compounds sized for this pocket (ChEMBL)", { class: "primary",
          onClick: () => searchBySize(profile) }),
        button("Known glue compounds", { onClick: () => searchChemotypes(profile) }),
        button("Search by a structure I have", { onClick: () => promptSimilarity(profile) }),
        button("Load my own SMILES list", { onClick: () => promptLocalLibrary(profile) }),
      ]),
    ]));

    if (state.candidates) body.appendChild(candidateTable(state.candidates, profile));
  }

  function candidateTable(cands, profile) {
    if (!cands.length) return notice("Nothing came back from that search.");
    return el("section.card", [
      el("h2", `${fmt.plural(cands.length, "candidate")}, best fit first`),
      table([
        { label: "Compound", cell: (m) => el("div", [
            m.url ? el("a", { href: m.url, target: "_blank", rel: "noopener" }, m.name || m.id)
                  : el("strong", m.name || m.id),
            m.system ? el("div.muted.small", m.system) : null,
            m.note ? el("div.muted.small", m.note) : null,
          ]) },
        { label: "Fit", num: true, cell: (m) => el("span.fit" + fitLevel(m.fit), fmt.num(m.fit, 2)) },
        { label: "Why", cell: (m) => el("div.why", (m.terms || []).map((t) =>
            el("div.small", [el("span.muted", t.label + ": "), t.text]))) },
        { label: "MW", num: true, cell: (m) => fmt.num(m.mw, 0) },
        { label: "Properties", cell: (m) => el("div.small",
            (m.descriptive || []).map((d) => el("div", [
              el("span.muted", d.label + " "), String(d.value),
              d.note ? el("span.muted", ` — ${d.note}`) : null,
            ]))) },
        { label: "Notes", cell: (m) => el("div.notes", (m.flags || []).map((f) =>
            el("div.note." + (f.kind || "note"), f.text))) },
        { label: "", cell: (m) => m.smiles
            ? button("Co-fold →", { class: "small", onClick: () => {
                state.cofold.ligands = [{ code: m.id, name: m.name || m.id, smiles: m.smiles }];
                prepareCofoldFromCurrent();
                go("cofold");
              } })
            : el("span.muted", "no structure") },
      ], cands.slice(0, 60)),
      cands.length > 60 ? el("p.muted.small", `showing the top 60 of ${cands.length}`) : null,
    ]);
  }

  const fitLevel = (v) => v >= 0.75 ? ".high" : v >= 0.4 ? ".medium" : ".low";

  async function searchBySize(profile) {
    busy("Searching ChEMBL", `${profile.mw[0]}–${profile.mw[1]} Da`);
    try {
      const hits = await Sources.chemblByProperties(Chem.chemblFilters(profile), 100);
      state.candidates = Chem.triage(hits, profile);
      toast(`${hits.length} compounds in that size range.`);
      render();
    } catch (e) { toast(e.message, "err"); } finally { done(); }
  }

  function searchChemotypes(profile) {
    state.chemotypes = state.chemotypes || Chem.loadChemotypes();
    state.candidates = Chem.triage(state.chemotypes, profile);
    render();
  }

  function promptSimilarity(profile) {
    const input = el("input", { type: "text", placeholder: "SMILES, or a compound name" });
    const thresh = el("input", { type: "number", value: "70", min: "40", max: "100" });
    const dialog = modal("Search by structure", [
      el("p.muted", "Paste a SMILES string, or type a name to look up first. This query is sent to " +
        "ChEMBL, so do not use a proprietary structure here."),
      field("Structure or name", input),
      field("Minimum similarity (%)", thresh),
    ], async () => {
      const text = input.value.trim();
      if (!text) return;
      busy("Searching ChEMBL", "similarity");
      try {
        let smiles = text;
        if (!/[=#\[\]()]/.test(text) && /[a-z]{3}/i.test(text) && !/^[A-Za-z0-9@+\-\\\/%]+$/.test(text)) {
          const pc = await Sources.resolveCompound(text);
          smiles = pc.smiles;
          busyDetail(`${text} → ${smiles.slice(0, 30)}…`);
        }
        const hits = await Sources.chemblSimilar(smiles, Number(thresh.value), 50);
        state.candidates = Chem.triage(hits.map((h) => Object.assign(h, {
          chemotypeSimilarity: h.similarity, chemotypeMatch: "your query" })), profile);
        render();
      } catch (e) { toast(e.message, "err"); } finally { done(); dialog.close(); }
    });
  }

  function promptLocalLibrary(profile) {
    const area = el("textarea.seq", { placeholder: "One per line: SMILES, optionally a name after a space or comma\nCC(=O)Oc1ccccc1C(=O)O aspirin" });
    const dialog = modal("Your own compounds", [
      el("p.muted", "Pasted here, these never leave the page. Properties are computed from the " +
        "SMILES string locally, so the fit filter still works."),
      area,
    ], () => {
      const mols = parseSmilesList(area.value);
      if (!mols.length) { toast("No SMILES found in that text.", "err"); return; }
      state.candidates = Chem.triage(mols, profile);
      toast(`${mols.length} compounds read locally.`);
      render();
      dialog.close();
    });
  }

  /** Heavy-atom count straight from a SMILES string: enough for the size filter. */
  function parseSmilesList(text) {
    const out = [];
    for (const line of (text || "").split(/\r?\n/)) {
      const trimmed = line.trim();
      if (!trimmed || trimmed.startsWith("#")) continue;
      const parts = trimmed.split(/[\s,\t]+/);
      const smiles = parts[0];
      const name = parts.slice(1).join(" ") || null;
      const ha = countHeavyAtoms(smiles);
      if (!ha) continue;
      out.push({ id: name || smiles.slice(0, 24), name, smiles, heavyAtoms: ha,
                 mw: Math.round(ha * 13.3), source: "your list", url: null });
    }
    return out;
  }

  function countHeavyAtoms(smiles) {
    let n = 0;
    for (let i = 0; i < smiles.length; i++) {
      const c = smiles[i];
      if (c === "[") { const close = smiles.indexOf("]", i); if (close < 0) break; n++; i = close; continue; }
      if (/[A-Z]/.test(c)) {
        const two = smiles.slice(i, i + 2);
        if (/^(Cl|Br|Si|Se)$/.test(two)) { n++; i++; continue; }
        if (c === "H") continue;
        n++;
        continue;
      }
      if (/[cnops]/.test(c)) n++;      // aromatic atoms in lower case
    }
    return n;
  }

  /* -------------------------------------------------------- compare tab */
  function tabCompare(body, a, names) {
    body.appendChild(el("p.lede", "Compare this structure with a reference complex — usually an " +
      "experimental structure of the same two proteins — to see whether the binding mode matches."));

    const input = el("input", { type: "text", placeholder: "PDB entry code, e.g. 1BRS" });
    body.appendChild(el("section.card", [
      el("h2", "Reference complex"),
      el("div.row", [
        field("Load a reference from the PDB", input),
        button("Load and compare", { class: "primary", onClick: () => compareWith(input.value) }),
      ]),
      el("div.notice.warn", [
        el("strong", "A caution on benchmarking: "),
        "if the reference structure was published before the folding model was trained, the model may " +
        "have seen it. A good score here can reflect memorisation rather than prediction.",
      ]),
    ]));

    if (state.comparison) {
      const c = state.comparison;
      if (c.error) { body.appendChild(notice(c.error, "err")); return; }
      const level = c.quality === "high" ? "high" : c.quality === "medium" ? "high"
        : c.quality === "acceptable" ? "medium" : "low";
      body.appendChild(el("section.card", [
        el("h2", `Against ${c.referenceLabel}`),
        el("div.verdict." + level, [
          el("strong", `DockQ ${fmt.num(c.dockq, 3)} — ${c.quality} by CAPRI standards`),
          el("ul", [
            el("li", `${fmt.pct(c.fnat)} of the reference's residue contacts are reproduced ` +
              `(${c.commonContacts} of ${c.nativeContacts}).`),
            el("li", `Interface RMSD ${fmt.num(c.irms, 2)} Å, ligand RMSD ${fmt.num(c.lrms, 2)} Å ` +
              `after superposing on chain ${c.receptor}.`),
            el("li", `Sequence identity used for the mapping: ${fmt.pct(c.identityA)} and ${fmt.pct(c.identityB)}.`),
          ]),
        ]),
        el("div.metrics", [
          metric("DockQ", fmt.num(c.dockq, 3), { level,
            help: "Composite of Fnat, interface RMSD and ligand RMSD. ≥ 0.23 acceptable, " +
                  "≥ 0.49 medium, ≥ 0.80 high (Basu & Wallner 2016)." }),
          metric("Fnat", fmt.num(c.fnat, 2), { help: "Fraction of native contacts recovered." }),
          metric("Interface RMSD", `${fmt.num(c.irms, 2)} Å`),
          metric("Ligand RMSD", `${fmt.num(c.lrms, 2)} Å`),
          metric("Backbone RMSD", `${fmt.num(c.globalRmsd, 2)} Å`,
            { help: "All mapped CA atoms after a single superposition of both chains." }),
          metric("Non-native contacts", fmt.pct(c.fnonnat),
            { help: "Share of this model's contacts that are absent from the reference." }),
        ]),
      ]));
    }
  }

  async function compareWith(code) {
    const id = Sources.normalisePdbId(code);
    if (!id) { toast("That does not look like a PDB entry code.", "err"); return; }
    busy("Fetching " + id, "reference structure");
    try {
      const file = await Sources.fetchEntryFile(id);
      const ref = Struct.parse(file.text, file.filename);
      // choose the reference chains that align best with the current pair
      const model = {
        A: state.structure.chains.find((c) => c.name === state.pick.A),
        B: state.structure.chains.find((c) => c.name === state.pick.B),
      };
      busyDetail("matching chains by sequence");
      await breathe();
      const best = bestChainPair(model, ref);
      if (!best) { state.comparison = { error: `No chains in ${id} match these sequences.` }; render(); return; }
      busyDetail("computing DockQ");
      await breathe();
      const result = Align.compare(model, best.pair);
      result.referenceLabel = `${id} chains ${best.pair.A.name} and ${best.pair.B.name}`;
      state.comparison = result;
      render();
    } catch (e) { toast(e.message, "err"); } finally { done(); }
  }

  function bestChainPair(model, ref) {
    let best = null;
    for (const ca of ref.proteinChains) {
      for (const cb of ref.proteinChains) {
        if (ca === cb) continue;
        const ia = Align.mapChains(model.A, ca).identity * Math.min(1, ca.length / model.A.length);
        const ib = Align.mapChains(model.B, cb).identity * Math.min(1, cb.length / model.B.length);
        const score = ia + ib;
        if (!best || score > best.score) best = { score, pair: { A: ca, B: cb } };
      }
    }
    return best && best.score > 1.0 ? best : null;
  }

  /* ----------------------------------------------------- confidence tab */
  function tabConfidence(body, a, names) {
    if (!a.hasPLDDT && !a.hasPAE) {
      body.appendChild(notice("This structure carries no prediction confidence values. " +
        "pLDDT and PAE come from a folding model; an experimental structure has neither " +
        "(its B-factor column means something else entirely)."));
      return;
    }
    if (a.hasPLDDT) {
      body.appendChild(el("section.card", [
        el("h2", "pLDDT along each chain"),
        plddtPlot(a.chainA, View.CHAIN_A, names.A),
        plddtPlot(a.chainB, View.CHAIN_B, names.B),
        el("p.muted.small", "pLDDT is per-residue confidence in the local structure. It says nothing " +
          "about whether two chains are placed correctly relative to each other — that is what PAE " +
          "and the interface scores are for."),
      ]));
    }
    if (a.hasPAE && state.source.pae) {
      body.appendChild(el("section.card", [
        el("h2", "Predicted aligned error"),
        el("p.muted", "Low error in the off-diagonal blocks is the signal that the two chains are " +
          "positioned confidently with respect to each other."),
        paeHeatmap(state.source.pae, a.metrics.nResiduesA, names),
      ]));
    }
  }

  function plddtPlot(chain, colour, name) {
    if (!chain.plddt) return null;
    const w = 760, h = 92, pad = 26;
    const canvas = el("canvas", { width: String(w), height: String(h), class: "plot" });
    const ctx = canvas.getContext("2d");
    const n = chain.plddt.length;
    const x = (i) => pad + (i / Math.max(1, n - 1)) * (w - pad - 8);
    const y = (v) => h - 18 - (v / 100) * (h - 30);
    ctx.strokeStyle = "rgba(128,128,128,.35)";
    ctx.fillStyle = "rgba(128,128,128,.8)";
    ctx.font = "10px system-ui";
    for (const level of [50, 70, 90]) {
      ctx.beginPath(); ctx.moveTo(pad, y(level)); ctx.lineTo(w - 8, y(level)); ctx.stroke();
      ctx.fillText(String(level), 4, y(level) + 3);
    }
    ctx.beginPath();
    chain.plddt.forEach((v, i) => { i ? ctx.lineTo(x(i), y(v)) : ctx.moveTo(x(i), y(v)); });
    ctx.strokeStyle = colour;
    ctx.lineWidth = 1.6;
    ctx.stroke();
    return el("div.plot-wrap", [el("div.plot-title", `Chain ${name}`), canvas]);
  }

  function paeHeatmap(pae, nA, names) {
    const size = Math.min(520, pae.n * 2 + 40);
    const canvas = el("canvas", { width: String(size), height: String(size), class: "plot" });
    const ctx = canvas.getContext("2d");
    const img = ctx.createImageData(pae.n, pae.n);
    let max = 0;
    for (let i = 0; i < pae.values.length; i++) if (pae.values[i] > max) max = pae.values[i];
    max = max || 31.75;
    for (let i = 0; i < pae.n; i++) {
      for (let j = 0; j < pae.n; j++) {
        const v = pae.get(i, j) / max;
        const k = (i * pae.n + j) * 4;
        // dark green = confident, white = uncertain
        img.data[k] = Math.round(11 + 244 * v);
        img.data[k + 1] = Math.round(79 + 176 * v);
        img.data[k + 2] = Math.round(28 + 227 * v);
        img.data[k + 3] = 255;
      }
    }
    const off = document.createElement("canvas");
    off.width = pae.n; off.height = pae.n;
    off.getContext("2d").putImageData(img, 0, 0);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(off, 0, 0, size, size);
    // chain divider
    const d = (nA / pae.n) * size;
    ctx.strokeStyle = "rgba(0,0,0,.55)";
    ctx.setLineDash([4, 3]);
    ctx.beginPath(); ctx.moveTo(d, 0); ctx.lineTo(d, size); ctx.moveTo(0, d); ctx.lineTo(size, d); ctx.stroke();

    const tip = el("div.pae-tip", { hidden: true });
    const wrap = el("div.pae-wrap", [canvas, tip]);
    canvas.addEventListener("mousemove", (e) => {
      const r = canvas.getBoundingClientRect();
      const i = Math.floor(((e.clientY - r.top) / r.height) * pae.n);
      const j = Math.floor(((e.clientX - r.left) / r.width) * pae.n);
      if (i < 0 || j < 0 || i >= pae.n || j >= pae.n) { tip.hidden = true; return; }
      const label = (k) => k < nA ? `${names.A}:${k + 1}` : `${names.B}:${k - nA + 1}`;
      tip.hidden = false;
      tip.textContent = `${label(i)} ↔ ${label(j)}: ${pae.get(i, j).toFixed(1)} Å`;
      tip.style.left = (e.clientX - r.left) + "px";
      tip.style.top = (e.clientY - r.top) + "px";
    });
    canvas.addEventListener("mouseleave", () => { tip.hidden = true; });
    return el("div", [wrap, el("div.scale", [
      "confident", el("div.bar"), `uncertain (${Math.round(max)} Å)`,
    ])]);
  }

  /* --------------------------------------------------------- import page */
  function pageImport(main) {
    main.appendChild(el("div.page-head", [
      el("div", [
        el("h1", "Import predicted models"),
        el("div.sub", "Structures, PAE matrices and score files from Boltz, Chai-1, ColabFold, " +
          "AlphaFold or the AlphaFold Server. Drop a whole results folder or zip."),
      ]),
    ]));

    const fileInput = el("input", { type: "file", multiple: true,
      accept: ".pdb,.cif,.mmcif,.ent,.json,.npz,.npy,.zip,.gz",
      onChange: (e) => loadFiles(e.target.files) });
    const drop = el("div.dropzone", [
      el("strong", "Drop files here"),
      el("p.muted", "or choose them below. Everything is read in the page; nothing is uploaded."),
      fileInput,
    ]);
    drop.addEventListener("dragover", (e) => { e.preventDefault(); drop.classList.add("over"); });
    drop.addEventListener("dragleave", () => drop.classList.remove("over"));
    drop.addEventListener("drop", (e) => {
      e.preventDefault();
      drop.classList.remove("over");
      loadFiles(e.dataTransfer.files);
    });
    main.appendChild(el("section.card", [drop]));

    const imp = state.imported;
    if (!imp) return;

    const raw = imp.raw;
    main.appendChild(el("section.card", [
      el("h2", "What was read"),
      el("div.kv", [
        el("dt", "Structures"), el("dd", String(raw.structures.length)),
        el("dt", "Confidence files"), el("dd", String(raw.confidences.length)),
        el("dt", "PAE matrices"), el("dd", String(raw.confidences.filter((c) => c.pae).length)),
      ]),
      raw.skipped.length ? el("details", [
        el("summary", `${raw.skipped.length} file(s) skipped`),
        el("ul", raw.skipped.map((s) => el("li", `${s.name} — ${s.why}`))),
      ]) : null,
    ]));

    // chain picker, from the first structure
    let first;
    try { first = Struct.parse(raw.structures[0].text, raw.structures[0].name); }
    catch (e) { main.appendChild(notice("Could not read " + raw.structures[0].name + ": " + e.message, "err")); return; }
    if (first.proteinChains.length < 2) {
      main.appendChild(notice("These models have only one protein chain, so there is no interface to analyse.", "err"));
      return;
    }
    if (!imp.pick.A) { imp.pick.A = first.proteinChains[0].name; imp.pick.B = first.proteinChains[1].name; }

    const select = (which) => el("select", {
      onChange: (e) => { imp.pick[which] = e.target.value; imp.models = null; render(); },
    }, first.proteinChains.map((c) => el("option", {
      value: c.name, selected: imp.pick[which] === c.name ? true : null,
    }, `${c.name} (${c.length} residues)`)));

    main.appendChild(el("section.card", [
      el("h2", "Which two chains"),
      el("div.row", [field("Protein A", select("A")), field("Protein B", select("B"))]),
      el("div.cta-row", [
        button(`Analyse all ${raw.structures.length} model${raw.structures.length === 1 ? "" : "s"}`,
          { class: "primary", disabled: imp.pick.A === imp.pick.B ? true : null,
            onClick: () => analyseImported() }),
      ]),
    ]));

    if (imp.models) main.appendChild(importedResults(imp));
  }

  async function analyseImported() {
    const imp = state.imported;
    const raw = imp.raw;
    busy("Analysing models", `0 of ${raw.structures.length}`);
    try {
      const models = [];
      for (let i = 0; i < raw.structures.length; i++) {
        const s = raw.structures[i];
        busyDetail(`${i + 1} of ${raw.structures.length}: ${s.name}`);
        await breathe();
        let st;
        try { st = Struct.parse(s.text, s.name); }
        catch (e) { models.push({ name: s.name, error: e.message }); continue; }
        const A = st.chains.find((c) => c.name === imp.pick.A);
        const B = st.chains.find((c) => c.name === imp.pick.B);
        if (!A || !B) { models.push({ name: s.name, error: "chains not found in this model" }); continue; }
        const hasPLDDT = Struct.looksLikePLDDT(st);
        const layout = Struct.tokenLayout(st);
        const conf = Predictions.collectConfidence(s.name, [A.length + B.length, layout.total],
                                                   raw.confidences);
        const opts = { hasPLDDT, plddtScale: hasPLDDT ? Struct.plddtScale(st) : 1 };
        if (conf) {
          opts.pae = Predictions.sliceToChains(conf.pae, layout, A.name, B.name);
          opts.scores = conf.scores;
        }
        const analysis = Iface.analyse(A, B, opts);
        if (conf && conf.pae && !opts.pae) {
          analysis.metrics.paeUnusable = { got: conf.pae.n, expected: layout.total };
        }
        let ligand = null;
        if (st.ligands.length) {
          const scored = st.ligands.map((l) => ({ ligand: l, contacts: Iface.ligandContacts(l, A, B) }))
            .sort((x, y) => (y.contacts.A + y.contacts.B) - (x.contacts.A + x.contacts.B));
          ligand = scored[0];
        }
        models.push({ name: s.name, text: s.text, structure: st, A, B, analysis, ligand,
                      confidenceFile: conf ? conf.filename : null, pae: opts.pae || null });
      }
      busyDetail("grouping models by interface");
      await breathe();
      const good = models.filter((m) => !m.error);
      imp.clusters = good.length > 1
        ? Align.clusterByContacts(good.map((m, i) => ({ id: m.name, A: m.A, B: m.B })), 0.5)
        : null;
      // rank the readable models, keeping any unreadable ones at the end
      const ranked = models.filter((m) => !m.error).sort((x, y) => scoreOf(y) - scoreOf(x));
      imp.models = ranked.concat(models.filter((m) => m.error));
      render();
    } catch (e) { toast(e.message, "err"); console.error(e); } finally { done(); }
  }

  function scoreOf(m) {
    const x = m.analysis.metrics;
    return x.ipsae !== undefined ? x.ipsae
      : x.iptm !== undefined ? x.iptm
      : x.pdockq !== undefined ? x.pdockq : x.nContacts / 100;
  }

  function importedResults(imp) {
    const good = imp.models.filter((m) => !m.error);
    const failed = imp.models.filter((m) => m.error);
    const anyLigand = good.some((m) => m.ligand);
    const apo = good.find((m) => !m.ligand);

    const section = el("section.card", [el("h2", "Models")]);

    if (imp.clusters && imp.clusters.length) {
      section.appendChild(el("div.clusters", [
        el("h3", "Distinct arrangements"),
        el("p.muted", `${fmt.plural(good.length, "model")} fall into ` +
          `${fmt.plural(imp.clusters.length, "group")} by interface. Models in a group place the two ` +
          "proteins the same way; separate groups are genuinely different arrangements."),
        el("div.chips", imp.clusters.map((c) =>
          el("span.chip", [el("strong", `Group ${c.rank}`), ` ${fmt.plural(c.size, "model")}, ` +
            `${c.contactCount} contacts`]))),
      ]));
    }

    const clusterOf = (name) => {
      if (!imp.clusters) return null;
      const c = imp.clusters.find((cl) => cl.members.includes(name));
      return c ? c.rank : null;
    };

    section.appendChild(table([
      { label: "Model", cell: (m) => el("div", [
          el("strong", m.name),
          m.confidenceFile ? el("div.muted.small", "scores: " + m.confidenceFile) : null,
        ]) },
      imp.clusters ? { label: "Group", num: true, cell: (m) => clusterOf(m.name) || "—" } : null,
      { label: "Verdict", cell: (m) => badge(m.analysis.metrics.verdict.level,
          m.analysis.metrics.verdict.level) },
      { label: "ipTM", num: true, cell: (m) => fmt.num(m.analysis.metrics.iptm, 2) },
      { label: "ipSAE", num: true, cell: (m) => fmt.num(m.analysis.metrics.ipsae, 2) },
      { label: "pDockQ", num: true, cell: (m) => fmt.num(m.analysis.metrics.pdockq, 2) },
      { label: "Contacts", num: true, cell: (m) => m.analysis.metrics.nContacts },
      { label: "Buried", num: true, cell: (m) => fmt.area(m.analysis.metrics.bsaTotal) },
      anyLigand ? { label: "Ligand bridges", cell: (m) => !m.ligand ? el("span.muted", "no ligand")
          : m.ligand.contacts.bridging ? badge(`${m.ligand.contacts.A} + ${m.ligand.contacts.B}`, "high")
          : badge("one side only", "low") } : null,
      { label: "", cell: (m) => button("Open", { class: "small", onClick: () => openImported(m) }) },
    ].filter(Boolean), good, { tableClass: "models-table" }));

    if (failed.length) {
      section.appendChild(el("details", [
        el("summary", `${failed.length} model(s) could not be read`),
        el("ul", failed.map((m) => el("li", `${m.name} — ${m.error}`))),
      ]));
    }

    if (anyLigand) {
      const best = good.filter((m) => m.ligand && m.ligand.contacts.bridging)
        .sort((x, y) => scoreOf(y) - scoreOf(x))[0];
      const evidence = best ? Chem.glueEvidence(apo ? apo.analysis.metrics : null, {
        ligandContacts: best.ligand.contacts, metrics: best.analysis.metrics,
      }) : null;
      section.appendChild(el("div.glue-box", [
        el("h3", "Does the ligand look like it is holding the two proteins together?"),
        !best ? notice("In none of these models does the ligand touch both proteins, so none of them " +
          "shows it bridging the interface.", "warn")
          : el("div", [
            el("p", [el("strong", best.name), ": ", evidence.verdict]),
            el("ul", evidence.checks.map((c) => el("li", [
              el("span", { class: c.ok ? "tick" : "cross" }, c.ok ? "✓ " : "✗ "), c.text,
            ]))),
            !apo ? el("p.muted", "No ligand-free model of the same pair was imported, so the " +
              "comparison that matters most — what changes when the ligand is there — could not be made. " +
              "Run the same two proteins without the ligand and import both together.") : null,
            el("p.caveat-inline", evidence.caveat),
          ]),
      ]));
    }
    return section;
  }

  function openImported(m) {
    state.source = { kind: "model", id: m.name, filename: m.name, info: null, text: m.text,
                     pae: m.pae, scores: m.analysis.metrics };
    state.structure = m.structure;
    state.pick = { A: m.A.name, B: m.B.name };
    resetDerived();
    state.analysis = m.analysis;
    state.ligandInfo = m.ligand && (m.ligand.contacts.A || m.ligand.contacts.B) ? m.ligand : null;
    busy("Looking for pockets", m.name);
    setTimeout(() => {
      try {
        state.pockets = Pockets.detect([m.A, m.B], { spacing: 0.9 });
        state.profile = state.pockets.pockets.length ? Chem.pocketProfile(state.pockets.pockets[0]) : null;
      } catch (e) { state.pockets = { pockets: [] }; }
      done();
      go("results");
    }, 0);
  }

  /* --------------------------------------------------------- co-fold page */
  function pageCofold(main) {
    const cf = state.cofold;
    main.appendChild(el("div.page-head", [
      el("div", [
        el("h1", "Set up a hosted folding run"),
        el("div.sub", "A browser cannot fold anything: it needs a GPU and gigabytes of weights. " +
          "Build the input here, run it on a free service, bring the results back."),
      ]),
    ]));

    main.appendChild(el("div.grid2", [slotCard("A", cf), slotCard("B", cf)]));

    // ligands
    const smilesInput = el("input", { type: "text", placeholder: "SMILES, a compound name, or a PDB ligand code" });
    main.appendChild(el("section.card", [
      el("h2", "Small molecules (optional)"),
      el("p.muted", "Add one to model a ternary complex. Only Boltz-2 accepts an arbitrary SMILES " +
        "string; AlphaFold Server and ColabFold will ignore this."),
      el("div.row", [
        field("Add a molecule", smilesInput),
        button("Add", { onClick: () => addLigand(smilesInput.value) }),
      ]),
      cf.ligands.length ? el("div.chips", cf.ligands.map((l, i) =>
        el("span.chip.lig", [
          el("strong", l.name || l.code || "ligand"),
          l.mw ? ` ${Math.round(l.mw)} Da` : null,
          l.unverified ? badge("unverified", "low") : null,
          el("code.small", l.smiles ? l.smiles.slice(0, 28) + (l.smiles.length > 28 ? "…" : "") : l.ccd),
          button("×", { class: "small bare", onClick: () => {
            cf.ligands.splice(i, 1); render();
          } }),
        ]))) : el("p.muted.small", "none added"),
    ]));

    // service + options
    main.appendChild(el("section.card", [
      el("h2", "Where to run it"),
      el("div.services", Handoff.SERVICES.map((s) =>
        el("label.service" + (cf.service === s.key ? ".sel" : "") + (cf.ligands.length && !s.ligands ? ".dim" : ""), [
          el("input", { type: "radio", name: "service", checked: cf.service === s.key ? true : null,
            onChange: () => { cf.service = s.key; render(); } }),
          el("div", [
            el("div.sn", [s.label, s.ligands ? badge("takes SMILES", "high") : badge("proteins only", "low")]),
            el("div.sd", s.what),
            el("div.muted.small", ["Needs: ", s.needs]),
            el("div.muted.small", s.terms),
          ]),
        ]))),
      el("div.form-grid", [
        field("Diffusion samples per seed", el("input", { type: "number", min: "1", max: "25",
          value: String(cf.samples), onChange: (e) => { cf.samples = Number(e.target.value) || 5; render(); } })),
        field("Seeds", el("input", { type: "text", value: cf.seeds.join(", "),
          onChange: (e) => {
            const v = e.target.value.split(/[\s,]+/).map(Number).filter((n) => Number.isFinite(n));
            cf.seeds = v.length ? v : [1];
            render();
          } }), "different seeds explore different arrangements"),
      ]),
      el("label.check", [
        el("input", { type: "checkbox", checked: cf.useMSAServer ? true : null,
          onChange: (e) => { cf.useMSAServer = e.target.checked; render(); } }),
        "Use the public MSA server",
      ]),
      cf.service === "boltz-colab" ? el("label.check", [
        el("input", { type: "checkbox", checked: cf.cpu ? true : null,
          onChange: (e) => { cf.cpu = e.target.checked; render(); } }),
        "No GPU available \u2014 build a CPU run instead",
      ]) : null,
      cf.cpu && cf.service === "boltz-colab" ? cpuNotice(cf) : null,
      cf.useMSAServer
        ? notice("Your sequences will be sent to the ColabFold MSA server (colabfold.com) to build " +
            "alignments. Do not use this for proprietary sequences. Alignments substantially improve " +
            "multimer predictions, so without them expect weaker interfaces.", "warn")
        : notice("Single-sequence mode: nothing is sent to the MSA server, but interface predictions " +
            "are noticeably worse. Reasonable for a first look at a known pair.", "info"),
    ]));

    const ready = cf.A && cf.A.sequence && cf.B && cf.B.sequence;
    if (!ready) {
      main.appendChild(notice("Fill both protein slots to generate the input.", "info"));
      return;
    }

    const spec = {
      name: `${(cf.A.label || "A").replace(/\s+/g, "_")}__${(cf.B.label || "B").replace(/\s+/g, "_")}`,
      proteins: [{ id: "A", sequence: cf.A.sequence }, { id: "B", sequence: cf.B.sequence }],
      ligands: cf.ligands.map((l, i) => ({ id: String.fromCharCode(67 + i),
        smiles: l.smiles || null, ccd: l.smiles ? null : l.code })).filter((l) => l.smiles || l.ccd),
      useMSAServer: cf.useMSAServer,
    };
    const service = Handoff.SERVICES.find((s) => s.key === cf.service);
    const residues = (cf.A.sequence.length || 0) + (cf.B.sequence.length || 0);
    const runOpts = cf.cpu && cf.service === "boltz-colab"
      ? Handoff.cpuDefaults(residues)
      : { samples: cf.samples, seeds: cf.seeds, useMSAServer: cf.useMSAServer };
    runOpts.useMSAServer = cf.useMSAServer;
    const built = Handoff.build(cf.service, spec, runOpts);
    const plan = Handoff.samplingPlan(runOpts);

    main.appendChild(el("section.card", [
      el("h2", "Your input"),
      el("p", [
        el("a", { href: service.url, target: "_blank", rel: "noopener" },
           service.linkText || `Open ${service.label}`),
        ", then use what follows. ",
        cf.ligands.length && !service.ligands
          ? el("strong", "This service cannot take your small molecule, so the input below is the two proteins only.")
          : null,
      ]),
      el("p.muted", cf.cpu && cf.service === "boltz-colab"
        ? "One seed and two samples, to keep a CPU run finite. You lose the wider comparison " +
          "between alternative arrangements that several seeds would give you."
        : plan.note),
      built.map((b, i) => el("div.built" + (b.optional ? ".optional" : "") + (b.primary ? ".primary" : ""), [
        el("div.built-head", [
          el("strong", [
            b.primary ? el("span.step", String(i + 1)) : null,
            b.name,
            b.optional ? badge("optional", null) : null,
          ]),
          b.download ? button("Download", { class: "small",
            onClick: () => download(b.download, b.text) }) : null,
        ]),
        b.hint ? el("p.muted.small", b.hint) : null,
        b.optional ? el("details", [el("summary", "Show it"), pre(b.text, b.language)])
                   : pre(b.text, b.language),
      ])),
      el("div.cta-row", [
        button("I have the results — import them →", { class: "primary", onClick: () => go("import") }),
      ]),
    ]));
  }

  /** What to expect from a CPU run, sized to the complex in hand. */
  function cpuNotice(cf) {
    const residues = (cf.A && cf.A.sequence ? cf.A.sequence.length : 0) +
                     (cf.B && cf.B.sequence ? cf.B.sequence.length : 0);
    const seconds = Handoff.cpuEstimateSeconds(residues, 2);
    const slow = seconds !== null && seconds > 3600;
    return el("div.notice." + (slow ? "warn" : "info"), [
      el("strong", "Running without a GPU. "),
      "Boltz works perfectly well on a CPU for a complex of modest size, at full quality. " +
      "Measured here: 196 residues plus a 65-atom ligand took four minutes per sample, and the " +
      "resulting model matched the crystal structure at DockQ 0.77. ",
      residues ? el("span", [
        el("strong", `Your pair is ${residues} residues: expect ${Handoff.describeDuration(seconds)}`),
        " for two samples, plus the one-off download of the weights. ",
        slow ? "That is long enough to be worth waiting for a GPU, or trying a Hugging Face Space instead."
             : "That is well worth running.",
      ]) : null,
      el("div.muted.small", "One seed and two samples, so you see a couple of guesses rather than a " +
        "survey of arrangements. Estimates assume Colab's CPU is about half the speed of the machine " +
        "this was measured on."),
    ]);
  }

  function slotCard(which, cf) {
    const slot = cf[which];
    const pdb = el("input", { type: "text", placeholder: "PDB code, e.g. 1FAP" });
    const chainSel = el("select", { class: "inline" });
    const uni = el("input", { type: "text", placeholder: "UniProt, e.g. P62942" });
    const seq = el("textarea.seq", { placeholder: "or paste a sequence or FASTA",
      onChange: (e) => {
        const cleaned = cleanSequence(e.target.value);
        if (cleaned) { cf[which] = { label: `pasted (${cleaned.length} aa)`, sequence: cleaned }; render(); }
      } });

    return el("section.card", [
      el("h2", [el("span.chain-dot." + which.toLowerCase()), ` Protein ${which}`]),
      slot ? el("div.slot-filled", [
        el("div", [el("strong", slot.label), el("span.muted", ` · ${slot.sequence.length} aa`)]),
        slot.note ? el("div.muted.small", slot.note) : null,
        el("code.seq-snip", slot.sequence.slice(0, 60) + (slot.sequence.length > 60 ? "…" : "")),
        button("Clear", { class: "small", onClick: () => { cf[which] = null; render(); } }),
      ]) : el("p.muted", "empty"),
      el("div.hr"),
      el("div.row", [
        field("From a PDB entry", pdb),
        button("Look up", { onClick: () => fillFromPDB(which, pdb.value, chainSel) }),
      ]),
      el("div.chain-pick", { hidden: true }, [field("Chain", chainSel)]),
      el("div.row", [
        field("From UniProt", uni),
        button("Fetch", { onClick: () => fillFromUniProt(which, uni.value) }),
      ]),
      field("Paste a sequence", seq),
    ]);
  }

  function cleanSequence(text) {
    let t = (text || "").trim();
    if (t.startsWith(">")) {
      const lines = t.split(/\r?\n/);
      const body = [];
      for (const line of lines.slice(1)) { if (line.startsWith(">")) break; body.push(line); }
      t = body.join("");
    }
    return t.replace(/[\s\d*\-]/g, "").toUpperCase();
  }

  async function fillFromPDB(which, code, chainSel) {
    const id = Sources.normalisePdbId(code);
    if (!id) { toast("That does not look like a PDB entry code.", "err"); return; }
    busy("Fetching " + id, "entity sequences");
    try {
      const info = await Sources.fetchEntryInfo(id);
      const proteins = info.entities.filter((e) => /protein/i.test(e.type) && e.sequence);
      if (!proteins.length) { toast(`${id} has no protein entity.`, "err"); return; }
      const wrap = chainSel.closest(".chain-pick");
      clear(chainSel);
      proteins.forEach((e) => {
        e.chains.forEach((ch) => {
          chainSel.appendChild(el("option", { value: `${e.id}|${ch}` },
            `${ch} — ${e.description || e.type} (${e.sequence.length} aa)`));
        });
      });
      wrap.hidden = false;
      const apply = () => {
        const [eid, ch] = chainSel.value.split("|");
        const ent = proteins.find((e) => e.id === eid);
        state.cofold[which] = {
          label: `${id} chain ${ch}`, sequence: ent.sequence,
          note: `${ent.description || ""}${ent.uniprot ? ` · ${ent.uniprot}` : ""} · ` +
                "full construct sequence from the entry",
        };
        render();
      };
      chainSel.addEventListener("change", apply);
      apply();
    } catch (e) { toast(e.message, "err"); } finally { done(); }
  }

  async function fillFromUniProt(which, acc) {
    if (!acc || !acc.trim()) return;
    busy("Fetching " + acc.trim().toUpperCase(), "from UniProt");
    try {
      const up = await Sources.fetchUniProt(acc);
      state.cofold[which] = { label: `${up.gene} (${up.accession})`, sequence: up.sequence,
        note: [up.name, up.organism].filter(Boolean).join(" · ") };
      render();
    } catch (e) { toast(e.message, "err"); } finally { done(); }
  }

  /**
   * Work out whether the user typed a PDB chemical component code, a SMILES
   * string or a compound name, and resolve it to a structure.
   *
   * Order matters: a name like "rapamycin" is all letters, and so is a valid
   * SMILES such as "CCCCCCCC". Guessing by shape alone silently turns a name
   * into a nonsense SMILES string, so anything that is not unmistakably SMILES
   * is looked up by name first and only treated as a structure if that fails.
   */
  async function addLigand(text) {
    const value = (text || "").trim();
    if (!value) return;

    const definitelySmiles = /[=#\[\]()@%.+]/.test(value) ||
      (/\d/.test(value) && /[A-Z]/.test(value) && !/\s/.test(value) && /^[A-Za-z0-9@+\-\\\/\[\]()=#$%.]+$/.test(value) &&
        !/^[A-Za-z]+\d*$/.test(value));
    const couldBeCode = /^[A-Za-z0-9]{2,5}$/.test(value);

    if (definitelySmiles) {
      state.cofold.ligands.push({ name: value.slice(0, 24), smiles: value });
      render();
      return;
    }

    busy("Looking up " + value, couldBeCode ? "PDB chemical components" : "ChEMBL");
    try {
      if (couldBeCode) {
        try {
          const info = await Sources.fetchLigandInfo(value);
          if (info.smiles) {
            state.cofold.ligands.push({ code: info.code, name: info.name || info.code,
                                        smiles: info.smiles, mw: info.weight });
            render();
            return;
          }
        } catch (e) { /* not a component code; try it as a name */ }
      }
      try {
        const mol = await Sources.resolveCompound(value);
        if (!mol.smiles) throw new Error("no structure returned");
        state.cofold.ligands.push({ name: mol.name || value, smiles: mol.smiles, mw: mol.mw,
                                    cid: mol.id });
        render();
        return;
      } catch (e) {
        // last resort: accept it as a structure, but say so rather than
        // writing an unresolved word into the job input
        const confirmed = window.confirm(
          `"${value}" was not found as a compound name or a PDB ligand code.\n\n` +
          "Add it as a SMILES string anyway? If it is not valid SMILES the folding job will fail.");
        if (confirmed) {
          state.cofold.ligands.push({ name: value.slice(0, 24), smiles: value, unverified: true });
          render();
        } else {
          toast(`"${value}" was not recognised.`, "err");
        }
      }
    } finally { done(); }
  }

  function prepareCofoldFromCurrent() {
    if (!state.structure) return;
    const A = state.structure.chains.find((c) => c.name === state.pick.A);
    const B = state.structure.chains.find((c) => c.name === state.pick.B);
    const info = state.source.info;
    const full = (chain) => {
      const ent = info ? Sources.entityForChain(info, chain.name) : null;
      return ent && ent.sequence ? ent.sequence : chain.sequence;
    };
    if (!state.cofold.A) state.cofold.A = { label: `${state.source.id || "chain"} ${A.name}`, sequence: full(A) };
    if (!state.cofold.B) state.cofold.B = { label: `${state.source.id || "chain"} ${B.name}`, sequence: full(B) };
  }

  /* -------------------------------------------------------------- export */
  function exportMenu() {
    const a = state.analysis;
    const names = { A: state.pick.A, B: state.pick.B };
    const stem = `${(state.source.id || "model").replace(/[^A-Za-z0-9]/g, "_")}_${names.A}${names.B}`;
    modal("Export", [
      el("p.muted", "Everything is generated in the page."),
      el("div.export-list", [
        exportRow("Interface residues (CSV)", "a table of both sides with buried area and partners",
          () => download(`${stem}_interface.csv`, interfaceCSV(a, names), "text/csv")),
        exportRow("Polar contacts (CSV)", "hydrogen bonds and salt bridges with distances",
          () => download(`${stem}_contacts.csv`, contactsCSV(a, names), "text/csv")),
        exportRow("Full analysis (JSON)", "every number on this page",
          () => download(`${stem}_analysis.json`, JSON.stringify({
            source: { id: state.source.id, filename: state.source.filename },
            chains: names, metrics: a.metrics, interface: a.interface,
            hbonds: a.hbonds, saltBridges: a.saltBridges,
            pockets: state.pockets ? state.pockets.pockets.map(pocketForExport) : null,
            comparison: state.comparison || null,
            generated: new Date().toISOString(),
          }, null, 1), "application/json")),
        state.pockets && state.pockets.pockets.length
          ? exportRow("Pockets (CSV)", "volume, enclosure and lining residues",
              () => download(`${stem}_pockets.csv`, pocketsCSV(), "text/csv")) : null,
        exportRow("PyMOL script", "loads your structure and shows the interface",
          () => download(`${stem}.pml`, pymolScript(a, names), "text/plain")),
        exportRow("Structure file", "the coordinates as loaded",
          () => download(state.source.filename || `${stem}.pdb`, state.source.text, "chemical/x-pdb")),
      ].filter(Boolean)),
    ]);
  }

  function exportRow(title, detail, onClick) {
    return el("div.export-row", [
      el("div", [el("strong", title), el("div.muted.small", detail)]),
      button("Download", { class: "small", onClick }),
    ]);
  }

  const csvCell = (v) => {
    const s = v === null || v === undefined ? "" : String(v);
    return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
  };
  const csvRows = (rows) => rows.map((r) => r.map(csvCell).join(",")).join("\n") + "\n";

  function interfaceCSV(a, names) {
    const rows = [["chain", "residue", "number", "plddt", "buried_sasa_A2", "partners", "interactions"]];
    for (const side of ["A", "B"]) {
      for (const r of a.interface[side]) {
        rows.push([names[side], r.resname, r.seqid, r.plddt ?? "", r.bsa,
                   r.partners.join(" "), r.interactions.join("; ")]);
      }
    }
    return csvRows(rows);
  }

  function contactsCSV(a, names) {
    const rows = [["type", "chain_a", "residue_a", "atom_a", "chain_b", "residue_b", "atom_b", "distance_A"]];
    for (const h of a.hbonds) {
      rows.push(["hydrogen bond", names.A, h.resA.resname + h.resA.seqid, h.atomA,
                 names.B, h.resB.resname + h.resB.seqid, h.atomB, h.dist]);
    }
    for (const s of a.saltBridges) {
      rows.push(["salt bridge", names.A, s.resA.resname + s.resA.seqid, s.atomA,
                 names.B, s.resB.resname + s.resB.seqid, s.atomB, s.dist]);
    }
    return csvRows(rows);
  }

  function pocketsCSV() {
    const rows = [["rank", "volume_A3", "enclosed", "spans_both_chains", "priority",
                   "longest_axis_A", "lining_residues"]];
    for (const p of state.pockets.pockets) {
      rows.push([p.rank, p.volume, p.buriedness, p.spanning ? "yes" : "no", p.glueScore,
                 p.extent.longest, p.residues.map((r) => `${r.chain}:${r.resname}${r.seqid}`).join(" ")]);
    }
    return csvRows(rows);
  }

  function pocketForExport(p) {
    return { rank: p.rank, volume: p.volume, buriedness: p.buriedness, spanning: p.spanning,
             glueScore: p.glueScore, centre: p.centre, extent: p.extent,
             hydrophobicFraction: p.hydrophobicFraction,
             residues: p.residues.map((r) => ({ chain: r.chain, resname: r.resname, seqid: r.seqid })) };
  }

  function pymolScript(a, names) {
    const file = state.source.filename || "structure.pdb";
    const ia = a.interface.A.map((r) => r.seqid).join("+") || "none";
    const ib = a.interface.B.map((r) => r.seqid).join("+") || "none";
    const lines = [
      `# Generated by Glue Lens for ${state.source.id || file}`,
      `load ${file}, complex`,
      "hide everything", "show cartoon", "set cartoon_transparency, 0.25",
      "bg_color white", "set ray_opaque_background, 0",
      `color skyblue, chain ${names.A}`, `color lightorange, chain ${names.B}`,
      `select iface_A, chain ${names.A} and resi ${ia}`,
      `select iface_B, chain ${names.B} and resi ${ib}`,
      "show sticks, (iface_A or iface_B) and sidechain",
      "color marine, iface_A and elem C", "color orange, iface_B and elem C",
      "show sticks, hetatm and not solvent", "color purple, hetatm and elem C",
    ];
    a.hbonds.forEach((h, i) => {
      lines.push(`distance hb_${i}, chain ${names.A} and resi ${h.resA.seqid} and name ${h.atomA}, ` +
                 `chain ${names.B} and resi ${h.resB.seqid} and name ${h.atomB}`);
    });
    a.saltBridges.forEach((s, i) => {
      lines.push(`distance sb_${i}, chain ${names.A} and resi ${s.resA.seqid} and name ${s.atomA}, ` +
                 `chain ${names.B} and resi ${s.resB.seqid} and name ${s.atomB}`);
    });
    if (a.hbonds.length) lines.push("group hbonds, hb_*", "color yellow, hbonds", "hide labels, hbonds");
    if (a.saltBridges.length) lines.push("group saltbridges, sb_*", "color red, saltbridges", "hide labels, saltbridges");
    if (state.pockets && state.pockets.pockets.length) {
      const p = state.pockets.pockets[state.pocketIndex];
      lines.push(`# pocket ${p.rank}: ${Math.round(p.volume)} A^3 at ${p.centre.map((v) => v.toFixed(1)).join(", ")}`);
      lines.push(`pseudoatom pocket_centre, pos=[${p.centre.map((v) => v.toFixed(2)).join(", ")}]`);
      lines.push("show spheres, pocket_centre", "color green, pocket_centre");
    }
    lines.push("orient iface_A or iface_B", "deselect");
    return lines.join("\n") + "\n";
  }

  /* --------------------------------------------------------------- modal */
  function modal(title, content, onConfirm) {
    const back = el("div.modal-back");
    const close = () => back.remove();
    const card = el("div.modal", [
      el("div.modal-head", [el("h2", title), button("×", { class: "bare", onClick: close })]),
      el("div.modal-body", content),
      onConfirm ? el("div.modal-foot", [
        button("Cancel", { onClick: close }),
        button("Go", { class: "primary", onClick: onConfirm }),
      ]) : null,
    ]);
    back.appendChild(card);
    back.addEventListener("click", (e) => { if (e.target === back) close(); });
    document.addEventListener("keydown", function esc(e) {
      if (e.key === "Escape") { close(); document.removeEventListener("keydown", esc); }
    });
    document.body.appendChild(back);
    return { close };
  }

  /* ---------------------------------------------------------- about page */
  function pageAbout(main) {
    main.appendChild(el("div.page-head", el("h1", "About, and what this cannot do")));
    main.appendChild(el("div.prose", [
      el("h2", "What runs where"),
      el("p", ["Every calculation on a structure — interfaces, buried area, pockets, DockQ, the " +
        "chemical filter — happens in this page, in JavaScript. No structure or sequence you load " +
        "is sent anywhere by this app."]),
      el("p", ["Four public services are called, and only when you ask for a lookup: ",
        el("strong", "RCSB"), " for structures and ligand definitions, ", el("strong", "UniProt"),
        " for sequences, ", el("strong", "the AlphaFold database"), " for predicted monomers, and ",
        el("strong", "ChEMBL"), " or ", el("strong", "PubChem"), " for compounds. Those queries do " +
        "leave your machine."]),
      el("p", ["Folding needs a GPU and gigabytes of weights, so it cannot run here. The co-fold " +
        "page builds the input for a free hosted service; anything you send there leaves your machine too."]),

      el("h2", "The honest limits"),
      el("ul.limits", [
        el("li", [el("strong", "Nothing here predicts activity."), " The chemical fit score asks only " +
          "whether a molecule could physically occupy the pocket, and whether it resembles a compound " +
          "already known to glue an interface."]),
        el("li", [el("strong", "Pocket chemistry does not predict ligand chemistry."), " Measured across " +
          "three known glue complexes, the carbon fraction of the pocket varied only between 0.63 and " +
          "0.68, and hydrogen-bond site counts between 50 and 61, while the true ligands ranged from " +
          "logP 6 to 7.5. Scoring on those properties ranked aspirin above rapamycin for rapamycin's " +
          "own site, so they are now reported but never scored."]),
        el("li", [el("strong", "Co-folding models are weak on glue ternary complexes."), " They were " +
          "trained largely on structures with the ligand already present, they do not reliably predict " +
          "induced or cryptic pockets, and they will produce a confident-looking ternary complex for a " +
          "molecule that does nothing."]),
        el("li", [el("strong", "Benchmarks may be memorised."), " If a reference structure predates the " +
          "model's training data, a good DockQ score may reflect recall rather than prediction."]),
        el("li", [el("strong", "Hydrogen bonds here are distance-only."), " No angle or hydrogen " +
          "geometry is checked, so the count is an upper bound."]),
        el("li", [el("strong", "Pocket detection sees only the structure you give it."), " Side chains " +
          "move, and a cryptic pocket that opens on binding will not appear in an apo structure."]),
        el("li", [el("strong", "pLDDT is not interface confidence."), " A pair of chains can each be " +
          "modelled beautifully and still be placed wrongly relative to each other. That is what PAE, " +
          "ipTM, ipSAE and pDockQ are for."]),
      ]),

      el("h2", "Where the methods come from"),
      el("ul.refs", [
        el("li", "pDockQ — Bryant, Pozzati & Elofsson, Nature Communications 13:1265 (2022)"),
        el("li", "pDockQ2 — Zhu et al., Bioinformatics 39:btad424 (2023)"),
        el("li", "ipSAE — Dunbrack, bioRxiv 2025.02.10.637595"),
        el("li", "LIS — Kim et al., bioRxiv 2024.02.19.580970"),
        el("li", "DockQ — Basu & Wallner, PLoS ONE 11:e0161879 (2016)"),
        el("li", "Pocket detection follows LIGSITE — Hendlich, Rippmann & Barnickel, " +
          "Journal of Molecular Graphics and Modelling 15:359 (1997)"),
        el("li", "Solvent-accessible surface — Shrake & Rupley, Journal of Molecular Biology 79:351 (1973)"),
        el("li", "Superposition — Kabsch, Acta Crystallographica A32:922 (1976)"),
      ]),

      el("h2", "How it was checked"),
      el("p", ["The analysis core has a test suite (", el("code", "node tests/run.js"), ") covering ",
        "50 checks: interface numbers against barnase–barstar, DockQ against known-good and " +
        "known-wrong chain pairings, and interface pocket detection on three glue ternary complexes " +
        "— FKBP12/rapamycin/mTOR, CRBN/DDB1 and cyclophilin A/cyclosporin/calcineurin — where " +
        "the ligand is stripped out and its own site must still rank first."]),
      el("p.muted", ["Rendering uses ", el("a", { href: "https://3dmol.csb.pitt.edu", target: "_blank",
        rel: "noopener" }, "3Dmol.js"), "; zip and NumPy reading uses fflate. " +
        "PDB data is in the public domain."]),
    ]));
  }

  /* ----------------------------------------------------------- start-up */
  window.addEventListener("hashchange", route);
  window.addEventListener("resize", () => { if (state.viewer) state.viewer.resize(); });
  if (window.matchMedia) {
    window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => {
      if (state.viewer) { state.viewer.applyTheme(); state.viewer.render({}); }
    });
  }
  route();
})();
