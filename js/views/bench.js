// Benchmarks: every data set with its stated parameter preset, measured vs model, and a table of predictions for 2s yields.
import {SYM} from "../physics.js";
import {BENCHMARKS, evaluate, runModel} from "../benchmarks.js";
import {PRESETS} from "../presets.js";
import {fmt, fix, plot, esc, pullClass, download, toCSV} from "../util.js";

let bs = {override: false, floor: 0, open: new Set(["mg82", "ratios"])};
const PRED = [["Ca", 20, 43], ["Sc", 21, 45], ["V", 23, 51], ["Cr", 24, 53], ["Mn", 25, 55], ["Co", 27, 59], ["Ni", 28, 61], ["Cu", 29, 63], ["Cu", 29, 65], ["Zn", 30, 67],
  ["Ga", 31, 69], ["Ga", 31, 71], ["As", 33, 75], ["Br", 35, 79], ["Br", 35, 81], ["Rb", 37, 87], ["Nb", 41, 93]];

export async function render(state, el) {
  el.innerHTML = `<h2>Benchmarks</h2>
  <p class="sub">Every data set the model can be confronted with, each evaluated with the parameter preset stated on it (sidebar parameters only if you tick the box).
  <span class="badge calibration">calibration</span> the preset was fitted to these data; <span class="badge prediction">prediction</span> no parameter was adjusted to them;
  <span class="badge consistency">consistency</span> parameters taken from the same authors' fit with their own code. Pulls use the experimental errors only unless you add a model-error floor.</p>
  <div class="row panel">
    <label><input type="checkbox" id="bOv" ${bs.override ? "checked" : ""}> evaluate constant-availability benchmarks with the <b>sidebar</b> parameters instead of their presets</label>
    <label>model-error floor <input id="bFl" type="number" min="0" max="1" step="0.05" value="${bs.floor}" style="width:70px"> × measured</label>
    <span class="note">levels: ${state.levelSource === "user" ? "user table is used only for the sidebar target; benchmarks use MuDirac" : "MuDirac tables + hybrid"}</span></div>
  <div class="callout"><b>Reading guide (default presets).</b>
  The Fe-calibrated constant-availability model reproduces most of its own calibration set within 20 % (known misfits: ns→2p for n = 4, 5 and the highest nd→2p, np→2s lines), the Fe and Mg (3p→2s)/(3d→2p) ratios within 1–2σ, and
  most of the Nb and Zn ratios within ~30 %. It <b>fails</b> as a prediction for light metals (Mg, Al: high-n Lyman lines ×3–4 too strong, Kα 40 % too weak) and for
  liquid Ar and N₂: the Fe fit's nearly flat initial l-distribution and constant outer-shell availability do not transfer to low Z. The authors of those measurements needed a
  strongly circular start ((2l+1)e<sup>αl</sup>, α ≈ +0.1 to +0.15) plus shell-by-shell electron depletion; this code has neither.
  Use the model for metals near Fe–Nb, and treat low-Z predictions as qualitative until the electron-tracking extension exists.</div>
  <div id="bSum" class="panel"></div>
  <div id="bList"></div>
  <div class="panel"><h4 style="margin-top:0">Predictions: 2s population and 2s→2p yields (metal preset, MuDirac energies)</h4>
    <div class="tablewrap" id="bPred"></div>
    <p class="note">v2 cascade with the metal preset and this site's 2s-decay module. For Z ≤ 25 the conversion of the 2s level depends on how full the K and L shells are while the muon sits in 2s; the yields there are uncertain by up to ×2.</p>
    <button class="btn" id="bPredDl">CSV</button></div>`;
  el.querySelector("#bOv").onchange = e => { bs.override = e.target.checked; render(state, el); };
  el.querySelector("#bFl").onchange = e => { bs.floor = +e.target.value || 0; render(state, el); };
  const override = bs.override ? state.params : null, sum = [];
  const list = el.querySelector("#bList");
  for (const b of BENCHMARKS) {
    const ev = await evaluate(b, {floor: bs.floor, override});
    const ratios = ev.rows.map(r => r.ratio).sort((a, b) => a - b), med = ratios[Math.floor(ratios.length / 2)];
    const within2 = ev.rows.filter(r => Math.abs(r.pull) < 2).length;
    sum.push({b, ev, med, within2, lo: ratios[0], hi: ratios[ratios.length - 1]});
    const preset = b.preset ? PRESETS[b.preset].label : b.params ? `reservoir n_e = ${b.params.ne0}, α = ${b.params.statAlpha}, n₀ = ${b.params.n0}` : "per row";
    const card = document.createElement("div"); card.className = "panel"; card.id = `b-${b.id}`;
    card.innerHTML = `<div class="row"><h4 style="margin:0">${esc(b.title)}</h4><span class="badge ${b.status}">${b.status}</span><span class="spacer"></span>
      <span class="note">χ²/N = ${fix(ev.chi2, 1)}/${ev.n}; median meas/model ${fix(med, 2)}; ${within2}/${ev.n} within 2σ</span>
      <button class="btn" data-tog>${bs.open.has(b.id) ? "hide" : "show"} details</button></div>
      <p class="note" style="margin:4px 0">${esc(b.ref)} · model: ${esc(bs.override && preset !== "per row" && !b.params ? "sidebar parameters" : preset)} · unit: ${esc(b.unit)}${b.note ? ` · ${esc(b.note)}` : ""}</p>
      <div data-body ${bs.open.has(b.id) ? "" : "hidden"}><div class="grid2"><div class="plot" data-plot style="min-height:300px"></div><div class="tablewrap" style="max-height:340px">${table(b, ev)}</div></div></div>`;
    list.append(card);
    card.querySelector("[data-tog]").onclick = () => { bs.open.has(b.id) ? bs.open.delete(b.id) : bs.open.add(b.id); render(state, el); };
    if (bs.open.has(b.id)) ratioPlot(card.querySelector("[data-plot]"), ev.rows);
  }
  el.querySelector("#bSum").innerHTML = `<table class="t"><tr><th class="l">data set</th><th class="l">status</th><th>N</th><th>χ²/N</th><th>within 2σ</th><th>median meas/model</th><th>range meas/model</th></tr>
    ${sum.map(s => `<tr><td class="l"><a href="#b-${s.b.id}" onclick="document.getElementById('b-${s.b.id}').scrollIntoView();return false">${esc(s.b.title)}</a></td><td class="l"><span class="badge ${s.b.status}">${s.b.status}</span></td>
      <td>${s.ev.n}</td><td>${fix(s.ev.chi2 / s.ev.n, 1)}</td><td>${s.within2}/${s.ev.n}</td><td>${fix(s.med, 2)}</td><td>${fix(s.lo, 2)} – ${fix(s.hi, 2)}</td></tr>`).join("")}</table>`;
  // predictions
  const rows = [];
  for (const [el_, Z, A] of PRED) {
    const c = await runModel({Z, A, params: bs.override && state.params.model !== "iso" ? state.params : PRESETS.metal});
    const t = c.twoS;
    rows.push({el: el_, Z, A, E: t.comp[0].E, P2s: c.P2s, conv: t.convOverRad, br12: t.comp[0].brX, br32: t.comp[1].brX, y12: c.P2s * t.comp[0].brX, y32: c.P2s * t.comp[1].brX});
  }
  el.querySelector("#bPred").innerHTML = `<table class="t"><tr><th class="l">nucleus</th><th>E(2s→2p₁/₂) keV</th><th>P(2s) %</th><th>conv/rad</th><th>BR→2p₁/₂ %</th><th>BR→2p₃/₂ %</th>
    <th>Y(2s→2p₁/₂) 10⁻³/μ</th><th>Y(2s→2p₃/₂) 10⁻³/μ</th></tr>
    ${rows.map(r => `<tr><td class="l">${A_(r.A)}${r.el}</td><td>${fix(r.E, 2)}</td><td>${fix(100 * r.P2s, 2)}</td><td>${fmt(r.conv, 3)}</td>
      <td>${fix(100 * r.br12, 1)}</td><td>${fix(100 * r.br32, 1)}</td><td><b>${fix(1e3 * r.y12, 2)}</b></td><td>${fix(1e3 * r.y32, 2)}</td></tr>`).join("")}</table>`;
  el.querySelector("#bPredDl").onclick = () => download("2s_predictions.csv", toCSV(rows, [{h: "nucleus", v: r => `${r.A}${r.el}`}, {h: "E_2s_2p12_keV", v: r => r.E.toFixed(3)}, {h: "P2s", v: r => r.P2s.toFixed(5)},
    {h: "conv_over_rad", v: r => r.conv.toPrecision(4)}, {h: "BR_2p12", v: r => r.br12.toFixed(4)}, {h: "BR_2p32", v: r => r.br32.toFixed(4)}, {h: "Y_2p12_per_mu", v: r => r.y12.toExponential(4)}, {h: "Y_2p32_per_mu", v: r => r.y32.toExponential(4)}]));
}
const A_ = A => String(A).split("").map(d => "⁰¹²³⁴⁵⁶⁷⁸⁹"[+d]).join("");
function table(b, ev) {
  const ho = ev.rows.some(r => r.modelHO !== null), perItem = b.perItem;
  let lastG = null, t = `<table class="t"><tr><th class="l">observable</th>${perItem ? '<th class="l">status</th>' : ""}<th>measured</th><th>±</th><th>model</th>${ho ? "<th>model (HO BR)</th>" : ""}<th>m/M</th><th>pull</th></tr>`;
  for (const r of ev.rows) {
    if (r.grp !== lastG) { t += `<tr class="grp"><td colspan="${7 + (ho ? 1 : 0) + (perItem ? 1 : 0)}">${esc(r.grp || "")}</td></tr>`; lastG = r.grp; }
    t += `<tr><td class="l">${esc(r.label)}</td>${perItem ? `<td class="l"><span class="badge ${r.status}">${r.status}</span></td>` : ""}<td>${fmt(r.meas, 3)}</td><td>${fmt(r.err, 2)}</td><td>${fmt(r.model, 3)}</td>
      ${ho ? `<td>${r.modelHO !== null ? fmt(r.modelHO, 3) : ""}</td>` : ""}<td>${fix(r.ratio, 2)}</td><td class="${pullClass(r.pull)}">${fix(r.pull, 1)}</td></tr>`;
  }
  return t + "</table>";
}
function ratioPlot(div, rows) {
  const groups = [...new Set(rows.map(r => r.grp))];
  const data = groups.map(g => { const rs = rows.filter(r => r.grp === g); return {name: g, type: "scatter", mode: "markers", x: rs.map(r => `${r.label}${groups.length > 1 && rows.filter(q => q.label === r.label).length > 1 ? ` [${g.slice(0, 10)}]` : ""}`),
    y: rs.map(r => r.ratio), error_y: {type: "data", array: rs.map(r => r.err / r.model), visible: true, thickness: 1}, marker: {size: 7},
    text: rs.map(r => `${r.label}: ${fmt(r.meas, 3)} ± ${fmt(r.err, 2)} vs ${fmt(r.model, 3)}`), hovertemplate: "%{text}<extra></extra>"}; });
  plot(div, data, {yaxis: {title: {text: "measured / model"}, type: "log"}, xaxis: {type: "category", tickangle: -50, tickfont: {size: 9}},
    shapes: [{type: "line", xref: "paper", x0: 0, x1: 1, y0: 1, y1: 1, line: {dash: "dot", width: 1}}], margin: {l: 56, r: 10, t: 30, b: 90}, showlegend: groups.length > 1});
}
