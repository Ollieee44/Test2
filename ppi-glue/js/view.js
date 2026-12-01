/* 3D viewer: a thin wrapper over 3Dmol.js with the colouring modes this app
   needs (chain, pLDDT, interface, pocket) plus contact and pocket overlays. */
(function (root) {
  "use strict";

  const CHAIN_A = "#3b82f6";
  const CHAIN_B = "#f59e0b";
  const LIGAND = "#a855f7";
  const PLDDT_BANDS = [
    { min: 90, colour: "#0053d6", label: "very high (90+)" },
    { min: 70, colour: "#65cbf3", label: "confident (70–90)" },
    { min: 50, colour: "#ffdb13", label: "low (50–70)" },
    { min: 0, colour: "#ff7d45", label: "very low (< 50)" },
  ];

  function plddtColour(v) {
    for (const b of PLDDT_BANDS) if (v >= b.min) return b.colour;
    return PLDDT_BANDS[PLDDT_BANDS.length - 1].colour;
  }

  function Viewer(element) {
    if (!root.$3Dmol) throw new Error("the 3D viewer library did not load");
    this.el = element;
    this.viewer = root.$3Dmol.createViewer(element, { backgroundColor: "white", antialias: true });
    this.models = [];
    this.shapes = [];
    this.state = { mode: "chain", showPocket: false, showContacts: false, style: "cartoon" };
    this.applyTheme();
  }

  Viewer.prototype.applyTheme = function () {
    const dark = root.matchMedia && root.matchMedia("(prefers-color-scheme: dark)").matches &&
      document.documentElement.dataset.theme !== "light";
    this.viewer.setBackgroundColor(dark ? "#0e1117" : "#ffffff");
    this.dark = dark;
  };

  /** Load one structure. `format` is "pdb" or "cif". */
  Viewer.prototype.load = function (text, format, tag) {
    const m = this.viewer.addModel(text, format === "cif" ? "cif" : "pdb");
    this.models.push({ model: m, tag: tag || "model" });
    return m;
  };

  Viewer.prototype.clear = function () {
    this.viewer.removeAllModels();
    this.viewer.removeAllShapes();
    this.viewer.removeAllSurfaces();
    this.viewer.removeAllLabels();
    this.models = [];
    this.shapes = [];
  };

  /**
   * Colour and style everything.
   * @param opts.chains      {A: "A", B: "B"}
   * @param opts.mode        "chain" | "plddt" | "interface" | "pocket"
   * @param opts.interface   {A: [seqid...], B: [seqid...]}
   * @param opts.pocket      pocket object from pockets.js
   * @param opts.ligands     true to show HET groups as sticks
   */
  Viewer.prototype.render = function (opts) {
    opts = Object.assign({}, this.state, opts);
    this.state = opts;
    const v = this.viewer;
    v.removeAllSurfaces();
    v.removeAllShapes();
    v.removeAllLabels();
    v.setStyle({}, {});

    const cartoon = opts.style !== "sticks";
    // a pocket sits inside the protein, so fade the cartoon to let it show
    const cartoonOpacity = opts.showPocket && opts.pocket ? 0.45 : 1;
    const base = {};
    const { A, B } = opts.chains || {};

    if (opts.mode === "plddt") {
      const colourFn = (atom) => plddtColour(atom.b);
      if (cartoon) v.setStyle({ chain: [A, B] }, { cartoon: { colorfunc: colourFn, opacity: cartoonOpacity } });
      else v.setStyle({ chain: [A, B] }, { stick: { radius: 0.15, colorfunc: colourFn } });
    } else if (opts.mode === "interface" && opts.interface) {
      const faded = this.dark ? "#39414d" : "#d8dde4";
      if (cartoon) {
        v.setStyle({ chain: A }, { cartoon: { color: faded, opacity: 0.75 * cartoonOpacity } });
        v.setStyle({ chain: B }, { cartoon: { color: faded, opacity: 0.75 * cartoonOpacity } });
        v.addStyle({ chain: A, resi: opts.interface.A }, { cartoon: { color: CHAIN_A, opacity: cartoonOpacity } });
        v.addStyle({ chain: B, resi: opts.interface.B }, { cartoon: { color: CHAIN_B, opacity: cartoonOpacity } });
      }
      v.addStyle({ chain: A, resi: opts.interface.A }, { stick: { radius: 0.17, color: CHAIN_A } });
      v.addStyle({ chain: B, resi: opts.interface.B }, { stick: { radius: 0.17, color: CHAIN_B } });
    } else {
      if (cartoon) {
        v.setStyle({ chain: A }, { cartoon: { color: CHAIN_A, opacity: cartoonOpacity } });
        v.setStyle({ chain: B }, { cartoon: { color: CHAIN_B, opacity: cartoonOpacity } });
      } else {
        v.setStyle({ chain: A }, { stick: { radius: 0.15, color: CHAIN_A } });
        v.setStyle({ chain: B }, { stick: { radius: 0.15, color: CHAIN_B } });
      }
    }

    /* Only real ligands: selecting every HETATM would paint waters and ions
       across the whole surface. The caller passes the residue names that the
       parser classified as ligands. */
    if (opts.ligandNames && opts.ligandNames.length) {
      const sel = { hetflag: true, resn: opts.ligandNames };
      v.addStyle(sel, { stick: { radius: 0.2, color: LIGAND } });
      v.addStyle(sel, { sphere: { radius: 0.33, color: LIGAND } });
    }

    if (opts.pocket && opts.showPocket) this.addPocket(opts.pocket);
    if (opts.showContacts && opts.contacts) this.addContacts(opts.contacts, opts.chains);
    if (opts.surface) {
      v.addSurface(root.$3Dmol.SurfaceType.VDW,
        { opacity: 0.55, color: CHAIN_A }, { chain: A });
      v.addSurface(root.$3Dmol.SurfaceType.VDW,
        { opacity: 0.55, color: CHAIN_B }, { chain: B });
    }
    v.render();
  };

  /** Pocket shown as a translucent cloud of spheres at its grid points. */
  Viewer.prototype.addPocket = function (pocket) {
    const step = Math.max(1, Math.floor(pocket.points.length / 1200));
    for (let i = 0; i < pocket.points.length; i += step) {
      const p = pocket.points[i];
      this.viewer.addSphere({ center: { x: p[0], y: p[1], z: p[2] }, radius: 0.6,
                              color: "#16a34a", opacity: 0.8 });
    }
    const c = pocket.centre;
    this.viewer.addLabel(`pocket ${pocket.rank || pocket.id}`, {
      position: { x: c[0], y: c[1], z: c[2] }, backgroundColor: "#15803d",
      backgroundOpacity: 0.75, fontColor: "white", fontSize: 11,
    });
  };

  /** Dashed lines for hydrogen bonds and salt bridges. */
  Viewer.prototype.addContacts = function (contacts, chains) {
    for (const c of contacts) {
      if (!c.resA || !c.resB) continue;
      const a = this.atomPos(chains.A, c.resA.seqid, c.atomA);
      const b = this.atomPos(chains.B, c.resB.seqid, c.atomB);
      if (!a || !b) continue;
      this.viewer.addLine({ start: a, end: b, color: c.kind === "salt" ? "#ef4444" : "#eab308",
                            dashed: true, radius: 0.04 });
    }
  };

  Viewer.prototype.atomPos = function (chain, seqid, atomName) {
    const resi = parseInt(seqid, 10);
    const sel = { chain, resi };
    if (atomName) sel.atom = atomName;
    const atoms = this.viewer.selectedAtoms(sel);
    if (!atoms.length) return null;
    const a = atoms[0];
    return { x: a.x, y: a.y, z: a.z };
  };

  Viewer.prototype.focusOn = function (chain, seqid) {
    const resi = parseInt(seqid, 10);
    this.viewer.zoomTo({ chain, resi }, 600);
    this.viewer.addStyle({ chain, resi }, { stick: { radius: 0.3, color: "#22c55e" } });
    this.viewer.render();
  };

  Viewer.prototype.focusPocket = function (pocket) {
    const c = pocket.centre;
    this.viewer.zoomTo({}, 0);
    this.viewer.center({ x: c[0], y: c[1], z: c[2] }, 600);
    this.viewer.zoom(1.6, 600);
  };

  Viewer.prototype.zoomAll = function () { this.viewer.zoomTo(); this.viewer.render(); };
  Viewer.prototype.resize = function () { this.viewer.resize(); this.viewer.render(); };
  Viewer.prototype.spin = function (on) { this.viewer.spin(on ? "y" : false); };

  Viewer.prototype.png = function () {
    return this.viewer.pngURI();
  };

  const api = { Viewer, plddtColour, PLDDT_BANDS, CHAIN_A, CHAIN_B, LIGAND };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.View = api;
})(typeof window !== "undefined" ? window : globalThis);
