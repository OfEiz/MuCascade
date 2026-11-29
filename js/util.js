// Small UI helpers shared by the views.
export const $ = (sel, root = document) => root.querySelector(sel);
export const $$ = (sel, root = document) => [...root.querySelectorAll(sel)];
export const h = (html) => { const t = document.createElement("template"); t.innerHTML = html.trim(); return t.content.firstElementChild; };
export const esc = s => String(s).replace(/[&<>"]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]));
export function fmt(x, sig = 3) {
  if (x === null || x === undefined || Number.isNaN(x)) return "–";
  if (x === 0) return "0";
  const a = Math.abs(x);
  if (a >= 1e5 || a < 1e-3) return x.toExponential(sig - 1).replace("e", "e");
  return x.toPrecision(sig).replace(/\.?0+e/, "e").replace(/(\.\d*?)0+$/, "$1").replace(/\.$/, "");
}
export const fix = (x, d = 3) => (x === null || x === undefined || Number.isNaN(x)) ? "–" : x.toFixed(d);
export function pullClass(p) { const a = Math.abs(p); return a < 2 ? "pull-ok" : a < 4 ? "pull-mid" : "pull-bad"; }
export function debounce(fn, ms = 120) { let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; }
export function download(name, text, type = "text/csv") {
  const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], {type})); a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
export function toCSV(rows, cols) { return [cols.map(c => c.h).join(","), ...rows.map(r => cols.map(c => { const v = c.v(r); return typeof v === "string" && /[,"]/.test(v) ? `"${v.replace(/"/g, '""')}"` : v; }).join(","))].join("\n"); }
export const readFile = f => new Promise((res, rej) => { const r = new FileReader(); r.onload = () => res(r.result); r.onerror = rej; r.readAsText(f); });
export function cssVar(name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim(); }
// Plotly layout matching the page theme
export function layout(extra = {}) {
  const ink = cssVar("--ink"), line = cssVar("--line"), muted = cssVar("--muted");
  const ax = {gridcolor: line, zerolinecolor: line, linecolor: line, tickfont: {color: muted}, title: {font: {color: muted}}};
  return {paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)", font: {family: cssVar("--sans") || "sans-serif", size: 12, color: ink},
    margin: {l: 60, r: 16, t: 26, b: 46}, legend: {orientation: "h", y: 1.12, x: 0}, hovermode: "closest",
    ...extra, xaxis: {...ax, ...(extra.xaxis || {})}, yaxis: {...ax, ...(extra.yaxis || {})}};
}
export const PCONF = {displaylogo: false, responsive: true, modeBarButtonsToRemove: ["lasso2d", "select2d"]};
export const COLORS = ["#2f5fa7", "#c0504d", "#2e7d4f", "#a86a00", "#7a5195", "#00838f", "#6d4c41", "#d81b60"];
export function plot(el, data, lay) { if (!window.Plotly) { el.innerHTML = '<p class="note">Plotly did not load (offline?).</p>'; return; } Plotly.react(el, data, layout(lay), PCONF); }

// Observable text syntax for the comparison tables:
//   "3p-2s", "3p->2s", "3p→2s" one transition; "4-3" all 4->3; "2s-2p1/2", "2s-2p3/2"; sums with "+"
const LET = "spdfghiklmnoq";
export function parseObs(s) {
  const terms = s.split("+").map(x => x.trim()).filter(Boolean).map(term => {
    const t = term.replace(/→|->|–/g, "-").replace(/\s+/g, "");
    let m = /^2s(?:1\/2)?-2p(1\/2|3\/2)$/i.exec(t);
    if (m) return {t: "2s", j2: m[1] === "1/2" ? 0.5 : 1.5};
    m = /^(\d+)([a-z])-(\d+)([a-z])$/i.exec(t);
    if (m) { const l = LET.indexOf(m[2].toLowerCase()), l2 = LET.indexOf(m[4].toLowerCase()); if (l < 0 || l2 < 0) throw new Error(`bad l in "${term}"`); return {t: "T", n: +m[1], l, n2: +m[3], l2}; }
    m = /^(\d+)-(\d+)$/.exec(t);
    if (m) return {t: "S", n: +m[1], n2: +m[2]};
    throw new Error(`cannot read "${term}" (use e.g. 3p-2s, 4-3, 2s-2p1/2)`);
  });
  return terms.length === 1 ? terms[0] : {t: "sum", terms};
}
