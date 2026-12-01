/* Small DOM helpers and shared widgets. No framework: the pages are rebuilt
   from state, which is fast enough at this size and keeps the code readable. */
(function (root) {
  "use strict";

  /** el("div.card", {id: "x"}, [children]) */
  function el(spec, attrs, children) {
    const [tag, ...classes] = String(spec).split(".");
    const node = document.createElement(tag || "div");
    if (classes.length) node.className = classes.join(" ");
    if (attrs && (Array.isArray(attrs) || attrs instanceof Node || typeof attrs === "string")) {
      children = attrs; attrs = null;
    }
    for (const [k, v] of Object.entries(attrs || {})) {
      if (v === null || v === undefined || v === false) continue;
      if (k === "onClick") node.addEventListener("click", v);
      else if (k === "onInput") node.addEventListener("input", v);
      else if (k === "onChange") node.addEventListener("change", v);
      else if (k === "onKeyDown") node.addEventListener("keydown", v);
      else if (k === "html") node.innerHTML = v;
      else if (k === "text") node.textContent = v;
      else if (k === "dataset") Object.assign(node.dataset, v);
      else if (k === "class") node.className += " " + v;
      else if (v === true) node.setAttribute(k, "");
      else node.setAttribute(k, v);
    }
    append(node, children);
    return node;
  }

  function append(node, children) {
    if (children === null || children === undefined || children === false) return;
    if (Array.isArray(children)) { children.forEach((c) => append(node, c)); return; }
    node.appendChild(children instanceof Node ? children : document.createTextNode(String(children)));
  }

  const clear = (node) => { while (node.firstChild) node.removeChild(node.firstChild); return node; };

  function button(label, attrs) {
    return el("button.btn", Object.assign({ type: "button" }, attrs), label);
  }

  function field(label, control, hint) {
    return el("label.f", [el("span", label), control, hint ? el("span.hint", hint) : null]);
  }

  function table(columns, rows, opts) {
    opts = opts || {};
    const head = el("tr", columns.map((c) => el(c.num ? "th.num" : "th", { title: c.title || null }, c.label)));
    const body = rows.map((r, i) => {
      const tr = el("tr", { dataset: { index: String(i) },
                            onClick: opts.onRow ? () => opts.onRow(r, i) : null },
        columns.map((c) => el(c.num ? "td.num" : "td", c.cell ? c.cell(r) : String(r[c.key] ?? ""))));
      if (opts.rowClass) tr.className = opts.rowClass(r, i) || "";
      return tr;
    });
    return el("div.table-wrap" + (opts.wrapClass ? "." + opts.wrapClass : ""),
      el("table" + (opts.tableClass ? "." + opts.tableClass : ""),
        [el("thead", head), el("tbody", body)]));
  }

  function metric(label, value, opts) {
    opts = opts || {};
    return el("div.metric" + (opts.level ? "." + opts.level : ""), [
      el("div.mv", value === null || value === undefined ? "—" : String(value)),
      el("div.ml", [label, opts.help ? help(opts.help) : null]),
    ]);
  }

  function help(text) {
    return el("span.help", { title: text, tabindex: "0", "aria-label": text }, "?");
  }

  function badge(text, level) {
    return el("span.badge" + (level ? "." + level : ""), text);
  }

  function notice(text, kind) {
    return el("div.notice" + (kind ? "." + kind : ""), text);
  }

  function pre(text, lang) {
    const box = el("div.codebox", [
      el("div.codebar", [
        el("span.muted", lang || "text"),
        button("Copy", { class: "small", onClick: (e) => {
          copy(text);
          e.target.textContent = "Copied";
          setTimeout(() => { e.target.textContent = "Copy"; }, 1200);
        } }),
      ]),
      el("pre", el("code", text)),
    ]);
    return box;
  }

  function copy(text) {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).catch(() => fallbackCopy(text));
    } else fallbackCopy(text);
  }
  function fallbackCopy(text) {
    const ta = el("textarea", { style: "position:fixed;opacity:0" });
    ta.value = text;
    document.body.appendChild(ta);
    ta.select();
    try { document.execCommand("copy"); } catch (e) { /* ignore */ }
    document.body.removeChild(ta);
  }

  function download(filename, text, mime) {
    const blob = new Blob([text], { type: mime || "text/plain" });
    const url = URL.createObjectURL(blob);
    const a = el("a", { href: url, download: filename });
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  }

  function tabs(items, active, onSelect) {
    return el("div.tabs", items.map((it) =>
      el("button" + (it.key === active ? ".on" : ""), {
        type: "button", onClick: () => onSelect(it.key),
      }, [it.label, it.count !== undefined ? el("span.tabcount", String(it.count)) : null])));
  }

  let busyDepth = 0;
  function busy(title, detail) {
    busyDepth++;
    document.getElementById("busy-title").textContent = title || "Working";
    document.getElementById("busy-detail").textContent = detail || "";
    document.getElementById("busy").hidden = false;
  }
  function busyDetail(detail) {
    document.getElementById("busy-detail").textContent = detail || "";
  }
  function done() {
    busyDepth = Math.max(0, busyDepth - 1);
    if (!busyDepth) document.getElementById("busy").hidden = true;
  }

  let toastTimer = null;
  function toast(message, kind) {
    const node = document.getElementById("toast");
    node.textContent = message;
    node.className = "toast" + (kind ? " " + kind : "");
    node.hidden = false;
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => { node.hidden = true; }, kind === "err" ? 7000 : 3500);
  }

  /** Progress bar for long client-side work. */
  function progress(value, max) {
    const pct = Math.round(100 * value / Math.max(1, max));
    return el("div.progress", el("div.bar", { style: `width:${pct}%` }));
  }

  /** Let the browser paint before continuing a heavy computation. */
  const breathe = () => new Promise((r) => setTimeout(r, 0));

  const fmt = {
    num: (v, d) => v === null || v === undefined || Number.isNaN(v) ? "—"
      : (d === undefined ? String(v) : Number(v).toFixed(d)),
    area: (v) => v === null || v === undefined ? "—" : Math.round(v) + " Å²",
    pct: (v) => v === null || v === undefined ? "—" : Math.round(v * 100) + "%",
    plural: (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`,
  };

  const api = { el, append, clear, button, field, table, metric, help, badge, notice, pre,
                copy, download, tabs, busy, busyDetail, done, toast, progress, breathe, fmt };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.UI = api;
})(typeof window !== "undefined" ? window : globalThis);
