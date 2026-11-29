// Experiment design: j-resolved line list with expected counts, a line of interest and everything that falls into its window.
import {SYM, ZMIN, ZMAX} from "../physics.js";
import {PRESETS} from "../presets.js";
import {MAIN_A} from "../data.js";
import {DET, allLines, fwhm, gaussFrac, eff, totalStops} from "../detector.js";
import {fmt, fix, plot, download, toCSV, esc, readFile, debounce, COLORS} from "../util.js";

let ui = {target: null, win: 1.0, emin: 0, emax: 0, ymin: 1e-5, filter: ""};
let helpers;
export function init(state, h) { helpers = h; }

export function settingsPanel() {
  const d = DET;
  return `<div class="grid3">
    <label class="f">Stops per second <input data-k="stopRate" type="number" value="${d.stopRate}" min="0"></label>
    <label class="f">Live time (h) <input data-k="hours" type="number" value="${d.hours}" min="0" step="0.5"></label>
    <label class="f">Solid angle Ω/4π <input data-k="omega" type="number" value="${d.omega}" min="0" max="1" step="0.001"></label>
    <label class="f">FWHM at 0 (keV) <input data-k="fwhm0" type="number" value="${d.fwhm0}" min="0" step="0.005"></label>
    <label class="f">FWHM slope (keV/keV) <input data-k="fwhm1" type="number" value="${d.fwhm1}" min="0" step="0.0001"></label>
    <label class="f">Flat background (counts/keV) <input data-k="bkg" type="number" value="${d.bkg}" min="0"></label>
    <label class="f">Intrinsic efficiency
      <select data-k="effMode"><option value="const" ${d.effMode === "const" ? "selected" : ""}>constant</option><option value="table" ${d.effMode === "table" ? "selected" : ""}>table</option></select></label>
    <label class="f">constant value <input data-k="effConst" type="number" value="${d.effConst}" min="0" max="1" step="0.01"></label>
    <label class="f">Main target share of stops <input data-k="mainFrac" type="number" value="${d.mainFrac}" min="0" max="1" step="0.01"></label>
  </div>
  <details class="adv"><summary>Efficiency table (E in keV, efficiency; log-log interpolation) ${d.effTable ? `— ${d.effTable.length} points loaded` : ""}</summary>
    <textarea data-eff placeholder="10 0.98\n50 0.62\n100 0.21">${d.effTable ? d.effTable.map(r => r.join(" ")).join("\n") : ""}</textarea>
    <p class="note">Paste two columns, or drop a CSV. Choose “table” above to use it.</p></details>
  <details class="adv"><summary>Other materials in the beam (contaminant lines) — ${d.components.length} added</summary>
    <div data-comps>${d.components.map((c, i) => compRow(c, i)).join("")}</div>
    <button class="btn" data-addcomp>+ add material</button>
    <p class="note">Each material runs its own cascade with the chosen preset; its lines are weighted by its share of stops (Fermi–Teller or measured capture ratios are up to you).</p></details>
  <details class="adv"><summary>Escape peaks (Au absorber) ${d.escOn ? "— on" : "— off"}</summary>
    <label class="f"><span>Show escape peaks</span><input type="checkbox" data-k="escOn" ${d.escOn ? "checked" : ""}></label>
    <label class="f">Escape fraction (free amplitude) <input data-k="escFrac" type="number" value="${d.escFrac}" min="0" step="0.005"></label>
    <p class="note">For lines above the Au K edge (${d.escEdge} keV). The amplitude is a free parameter (fraction of the parent's counts in all K escape peaks together);
    only the ratios between the escape lines of one parent are fixed: ${d.escLines.map(e => `${e.name} ${e.E} keV × ${e.rel}`).join(", ")}.</p></details>`;
}
const compRow = (c, i) => `<div class="row" data-ci="${i}" style="margin:4px 0">
  <select data-cz>${Array.from({length: ZMAX - ZMIN + 1}, (_, k) => k + ZMIN).map(Z => `<option value="${Z}" ${Z === c.Z ? "selected" : ""}>${SYM[Z]}</option>`).join("")}</select>
  <input data-ca type="number" value="${c.A}" style="width:70px">
  <select data-cp>${Object.entries(PRESETS).map(([k, v]) => `<option value="${k}" ${k === c.preset ? "selected" : ""}>${v.label}</option>`).join("")}</select>
  share <input data-cf type="number" value="${c.frac}" step="0.01" min="0" style="width:80px"> <button class="btn" data-cdel>✕</button></div>`;
export function bindSettings(root, onChange) {
  const go = debounce(onChange, 200);
  root.querySelectorAll("[data-k]").forEach(inp => inp.addEventListener(inp.type === "checkbox" || inp.tagName === "SELECT" ? "change" : "input", () => {
    const k = inp.dataset.k; DET[k] = inp.type === "checkbox" ? inp.checked : inp.tagName === "SELECT" ? inp.value : +inp.value; go();
  }));
  const ta = root.querySelector("[data-eff]");
  if (ta) {
    const parse = txt => txt.split(/\r?\n/).map(l => l.replace(/#.*/, "").trim().split(/[\s,;]+/).map(Number)).filter(r => r.length >= 2 && r.every(Number.isFinite)).sort((a, b) => a[0] - b[0]);
    ta.addEventListener("input", () => { const t = parse(ta.value); DET.effTable = t.length ? t : null; go(); });
    ta.addEventListener("dragover", e => e.preventDefault());
    ta.addEventListener("drop", async e => { e.preventDefault(); const f = e.dataTransfer.files[0]; if (f) { ta.value = await readFile(f); ta.dispatchEvent(new Event("input")); } });
  }
  root.querySelector("[data-addcomp]")?.addEventListener("click", () => { DET.components.push({Z: 8, A: 16, preset: "insulator", frac: 0.1}); onChange(true); });
  root.querySelectorAll("[data-ci]").forEach(row => {
    const i = +row.dataset.ci, c = DET.components[i];
    row.querySelector("[data-cz]").addEventListener("change", e => { c.Z = +e.target.value; c.A = MAIN_A[c.Z]; onChange(true); });
    row.querySelector("[data-ca]").addEventListener("change", e => { c.A = +e.target.value; go(); });
    row.querySelector("[data-cp]").addEventListener("change", e => { c.preset = e.target.value; go(); });
    row.querySelector("[data-cf]").addEventListener("input", e => { c.frac = +e.target.value; go(); });
    row.querySelector("[data-cdel]").addEventListener("click", () => { DET.components.splice(i, 1); onChange(true); });
  });
}

export async function render(state, el) {
  const m = state.model;
  if (!el.dataset.built || el.dataset.built !== "1") {
    el.innerHTML = `<h2>Lines and experiment design</h2>
    <p class="sub">j-resolved lines (statistical fine-structure weights; no hyperfine structure) with expected counts for your beam and detector.
    Pick a line of interest to see every line, contaminant and escape peak that lands in its window.</p>
    <div class="panel" id="dSet"></div>
    <div class="panel"><div class="row">
      <label>Line of interest <select id="dTarget" style="min-width:300px"></select></label>
      <label>window ± <input id="dWin" type="number" step="0.1" min="0.1" value="${ui.win}" style="width:70px"> FWHM</label></div>
      <div id="dRes" style="margin-top:8px"></div></div>
    <div class="panel"><h4 style="margin-top:0">Stick spectrum (expected counts)</h4><div class="plot" id="dPlot" style="min-height:360px"></div></div>
    <div class="panel"><div class="row">
      <h4 style="margin:0">Line table</h4><span class="spacer"></span>
      <label>E from <input id="dEmin" type="number" step="1" style="width:80px"> to <input id="dEmax" type="number" step="1" style="width:80px"> keV</label>
      <label>yield ≥ <input id="dYmin" type="number" value="${ui.ymin}" step="any" style="width:90px"> /μ</label>
      <label><input id="dFilt" placeholder="filter, e.g. 2s or 3d" value="${esc(ui.filter)}" style="width:140px"></label>
      <button class="btn" id="dDl">CSV</button></div>
      <div class="tablewrap" id="dTable" style="margin-top:8px"></div></div>`;
    el.dataset.built = "1";
    el.querySelector("#dTarget").addEventListener("change", e => { ui.target = e.target.value; render(state, el); });
    el.querySelector("#dWin").addEventListener("input", e => { ui.win = +e.target.value || 1; update(state, el); });
    for (const id of ["dEmin", "dEmax", "dYmin", "dFilt"]) el.querySelector("#" + id).addEventListener("input", debounce(() => {
      ui.emin = +el.querySelector("#dEmin").value || 0; ui.emax = +el.querySelector("#dEmax").value || 0; ui.ymin = +el.querySelector("#dYmin").value || 0; ui.filter = el.querySelector("#dFilt").value; update(state, el); }, 200));
  }
  const set = el.querySelector("#dSet"); set.innerHTML = settingsPanel(); bindSettings(set, rebuild => rebuild ? render(state, el) : update(state, el));
  await update(state, el);
}

async function update(state, el) {
  const lines = await allLines(state), N = totalStops();
  const main = lines.filter(l => l.kind === "line" && l.comp === `${SYM[state.Z]}-${state.A}`);
  // target selector: strongest 300 lines of the main target plus the 2s lines
  const sel = el.querySelector("#dTarget"), keyOf = l => `${l.comp}|${l.label}`;
  const cands = [...main].sort((a, b) => b.y - a.y).slice(0, 300).sort((a, b) => a.E - b.E);
  if (!ui.target || !lines.some(l => keyOf(l) === ui.target)) { const t = main.find(l => l.label === "2s1/2→2p1/2") || cands[0]; ui.target = t ? keyOf(t) : null; }
  sel.innerHTML = cands.map(l => `<option value="${esc(keyOf(l))}" ${keyOf(l) === ui.target ? "selected" : ""}>${fix(l.E, 3)} keV  ${esc(l.label)}  (${fmt(l.y, 3)}/μ)</option>`).join("");
  const T = lines.find(l => keyOf(l) === ui.target);
  // window analysis
  let res = "";
  if (T) {
    const w = fwhm(T.E), a = T.E - ui.win * w, b = T.E + ui.win * w;
    const inWin = lines.map(l => ({...l, inw: l.counts * gaussFrac(l.E, fwhm(l.E), a, b)})).filter(l => l.inw > 1e-3 * Math.max(T.counts, 1e-30) || (l.E > a - 3 * w && l.E < b + 3 * w && l.inw > 0));
    const sig = T.counts * gaussFrac(T.E, w, a, b), bk = DET.bkg * (b - a), tot = inWin.reduce((s, l) => s + l.inw, 0) + bk;
    inWin.sort((p, q) => Math.abs(p.E - T.E) - Math.abs(q.E - T.E));
    res = `<div class="cards">
      <div class="card"><div class="k">Line of interest</div><div class="v" style="font-size:15px">${esc(T.label)}</div><div class="u">${fix(T.E, 3)} keV, ${esc(T.comp)}, ε = ${fmt(eff(T.E), 3)}</div></div>
      <div class="card"><div class="k">Yield</div><div class="v">${fmt(T.y, 3)}</div><div class="u">per stopped muon</div></div>
      <div class="card"><div class="k">Expected counts</div><div class="v">${fmt(T.counts, 3)}</div><div class="u">${fmt(N, 3)} stops × Ω × ε</div></div>
      <div class="card"><div class="k">Window ±${ui.win}·FWHM</div><div class="v">${fix(2 * ui.win * w * 1e3, 0)} eV</div><div class="u">FWHM ${fix(w * 1e3, 1)} eV</div></div>
      <div class="card"><div class="k">Purity in window</div><div class="v">${(100 * sig / tot).toFixed(1)} %</div><div class="u">target / (all lines + background)</div></div>
      <div class="card"><div class="k">Counting precision</div><div class="v">${sig > 0 ? (100 * Math.sqrt(tot) / sig).toFixed(2) : "–"} %</div><div class="u">√(window counts) / target counts</div></div></div>
      <div class="tablewrap" style="max-height:300px"><table class="t"><tr><th class="l">line</th><th class="l">material</th><th>E (keV)</th><th>ΔE (eV)</th><th>ΔE / FWHM</th><th>yield /μ</th><th>counts</th><th>counts in window</th></tr>
      ${inWin.slice(0, 60).map(l => `<tr class="${l === T || keyOf(l) === ui.target ? "hl" : ""}"><td class="l">${esc(l.label)}${l.kind === "escape" ? " <span class='muted'>(escape)</span>" : ""}</td><td class="l">${esc(l.comp)}</td>
        <td>${fix(l.E, 3)}</td><td>${fix((l.E - T.E) * 1e3, 1)}</td><td>${fix((l.E - T.E) / w, 2)}</td><td>${fmt(l.y, 3)}</td><td>${fmt(l.counts, 3)}</td><td>${fmt(l.inw, 3)}</td></tr>`).join("")}
      ${bk ? `<tr><td class="l">flat background</td><td></td><td></td><td></td><td></td><td></td><td></td><td>${fmt(bk, 3)}</td></tr>` : ""}</table></div>
      <p class="note">Lines whose Gaussian tails put at least 0.1 % of the target's counts into the window are listed. Energies: ${esc(state.model.lev.note)}.
      The counting precision ignores any fit of overlapping lines; a fit with fixed relative positions does better.</p>`;
  }
  el.querySelector("#dRes").innerHTML = res;
  // table
  const f = ui.filter.trim().toLowerCase();
  const rows = lines.filter(l => l.y >= ui.ymin && (!ui.emin || l.E >= ui.emin) && (!ui.emax || l.E <= ui.emax) && (!f || l.label.toLowerCase().includes(f) || l.comp.toLowerCase().includes(f)));
  el.querySelector("#dTable").innerHTML = `<table class="t"><tr><th>E (keV)</th><th class="l">transition</th><th class="l">group</th><th class="l">material</th><th>yield /μ</th><th>ε</th><th>counts</th></tr>
    ${rows.slice(0, 1500).map(l => `<tr class="${keyOf(l) === ui.target ? "hl" : ""}"><td>${fix(l.E, 3)}</td><td class="l">${esc(l.label)}${l.kind === "escape" ? " <span class='muted'>esc.</span>" : ""}</td><td class="l">${esc(l.group || "")}</td><td class="l">${esc(l.comp)}</td><td>${fmt(l.y, 3)}</td><td>${fmt(eff(l.E), 3)}</td><td>${fmt(l.counts, 3)}</td></tr>`).join("")}
    </table>${rows.length > 1500 ? `<p class="note">first 1500 of ${rows.length} rows shown; the CSV has all.</p>` : ""}`;
  el.querySelector("#dDl").onclick = () => download(`lines_${SYM[state.Z]}${state.A}.csv`, toCSV(rows, [{h: "E_keV", v: l => l.E.toFixed(4)}, {h: "transition", v: l => l.label}, {h: "group", v: l => l.group || ""},
    {h: "material", v: l => l.comp}, {h: "kind", v: l => l.kind}, {h: "yield_per_mu", v: l => l.y.toExponential(5)}, {h: "efficiency", v: l => eff(l.E).toPrecision(4)}, {h: "counts", v: l => l.counts.toPrecision(5)}]));
  // stick plot
  const byComp = new Map(); for (const l of rows) { const k = l.kind === "escape" ? `${l.comp} escape` : l.comp; if (!byComp.has(k)) byComp.set(k, []); byComp.get(k).push(l); }
  const data = [...byComp].map(([k, ls], i) => ({name: k, type: "scatter", mode: "lines", marker: {color: COLORS[i % COLORS.length]}, x: ls.flatMap(l => [l.E, l.E, null]), y: ls.flatMap(l => [1e-300, Math.max(l.counts, 1e-300), null]),
    hoverinfo: "skip", line: {width: 1.2, color: COLORS[i % COLORS.length], dash: k.endsWith("escape") ? "dot" : "solid"}}))
    .concat([...byComp].map(([k, ls], i) => ({name: k, showlegend: false, type: "scatter", mode: "markers", marker: {size: 4, color: COLORS[i % COLORS.length]}, x: ls.map(l => l.E), y: ls.map(l => l.counts),
      text: ls.map(l => `${l.label}<br>${l.comp}<br>${fix(l.E, 3)} keV<br>${fmt(l.counts, 3)} counts`), hovertemplate: "%{text}<extra></extra>"})));
  const ys = rows.map(l => l.counts).filter(x => x > 0), ymax = ys.length ? Math.max(...ys) : 1;
  plot(el.querySelector("#dPlot"), data, {xaxis: {title: {text: "energy (keV)"}}, yaxis: {title: {text: "expected counts"}, type: "log", range: [Math.log10(ymax) - 6, Math.log10(ymax) + 0.3]},
    shapes: T ? [{type: "rect", xref: "x", yref: "paper", x0: T.E - ui.win * fwhm(T.E), x1: T.E + ui.win * fwhm(T.E), y0: 0, y1: 1, fillcolor: "rgba(47,95,167,0.12)", line: {width: 0}}] : []});
}
