// Direct comparison of measured line intensities with the current model: no parameter is adjusted.
import {SYM} from "../physics.js";
import {evalObs, obsLabel} from "../benchmarks.js";
import {fmt, fix, plot, parseObs, esc, pullClass, download, toCSV, debounce} from "../util.js";

const cmp = {text: `# transition   intensity   uncertainty      (lines starting with # are ignored)
# examples: 3p-2s   4-3   3d-2p+3s-2p   2s-2p1/2   2p-1s
2p-1s      100    2
3d-2p       60    2
3p-2s      1.8    0.3
4-3         35    3
2s-2p1/2   0.9    0.2`, norm: "first", unit: 100};

export function render(state, el) {
  if (el.dataset.built !== "1") {
    el.innerHTML = `<h2>Measured intensities against the model</h2>
    <p class="sub">Paste your efficiency-corrected line intensities. Each row is compared with the current model (sidebar settings) after one normalization you choose;
    nothing is fitted. Use it to see which lines, not which parameters, disagree.</p>
    <div class="grid2"><div class="panel">
      <textarea id="cText" style="min-height:220px">${esc(cmp.text)}</textarea>
      <div class="row" style="margin-top:6px">
        <label>normalization <select id="cNorm">
          <option value="first">relative: scale so the first row matches</option>
          <option value="abs">absolute: intensities per muon × </option></select></label>
        <input id="cUnit" type="number" value="${cmp.unit}" style="width:80px" title="e.g. 100 for 'per 100 stopped muons'">
        <button class="btn" id="cDl">CSV</button></div>
      <p class="note">Syntax: <code>3p-2s</code> one (n,l)→(n′,l′) transition summed over j; <code>4-3</code> all 4→3; <code>2s-2p1/2</code>; sums with <code>+</code>.
      Fine-structure components are not separate observables here (their split is statistical in the model).</p></div>
      <div class="panel"><div class="plot" id="cPlot"></div></div></div>
    <div class="panel"><div class="tablewrap" id="cTable"></div><p class="note" id="cNote"></p></div>`;
    el.dataset.built = "1";
    const go = debounce(() => update(state, el), 250);
    el.querySelector("#cText").addEventListener("input", e => { cmp.text = e.target.value; go(); });
    el.querySelector("#cNorm").addEventListener("change", e => { cmp.norm = e.target.value; go(); });
    el.querySelector("#cUnit").addEventListener("input", e => { cmp.unit = +e.target.value || 1; go(); });
  }
  el.querySelector("#cNorm").value = cmp.norm;
  update(state, el);
}
function update(state, el) {
  const m = state.model, ctx = {X: m.res.X, P2s: m.res.P2s, twoS: m.twoS}, rows = [], errs = [];
  for (const raw of cmp.text.split(/\r?\n/)) {
    const line = raw.replace(/#.*/, "").trim(); if (!line) continue;
    const f = line.split(/\s+/);
    try {
      const obs = parseObs(f[0]), meas = +f[1], err = f[2] !== undefined ? +f[2] : NaN;
      if (!Number.isFinite(meas)) throw new Error(`no number in "${raw}"`);
      rows.push({obs, label: obsLabel(obs), meas, err, model: evalObs(obs, ctx)});
    } catch (e) { errs.push(e.message); }
  }
  let k = 1;
  if (cmp.norm === "abs") k = cmp.unit; else if (rows.length && rows[0].model > 0) k = rows[0].meas / rows[0].model;
  for (const r of rows) { r.mod = r.model * k; r.ratio = r.meas / r.mod; r.pull = (r.meas - r.mod) / r.err; }
  el.querySelector("#cTable").innerHTML = `<table class="t"><tr><th class="l">observable</th><th>measured</th><th>±</th><th>model (normalized)</th><th>model per μ</th><th>meas / model</th><th>pull</th></tr>
    ${rows.map((r, i) => `<tr${i === 0 && cmp.norm === "first" ? ' class="hl"' : ""}><td class="l">${esc(r.label)}</td><td>${fmt(r.meas, 4)}</td><td>${Number.isFinite(r.err) ? fmt(r.err, 2) : "–"}</td>
      <td>${fmt(r.mod, 4)}</td><td>${fmt(r.model, 4)}</td><td>${fix(r.ratio, 3)}</td><td class="${Number.isFinite(r.pull) ? pullClass(r.pull) : ""}">${Number.isFinite(r.pull) ? fix(r.pull, 1) : "–"}</td></tr>`).join("")}</table>`;
  el.querySelector("#cNote").innerHTML = (errs.length ? `<span class="pull-bad">${errs.map(esc).join("<br>")}</span><br>` : "") +
    `Model: ${SYM[m.Z]}-${m.A}, ${esc(m.lev.note)}. ${cmp.norm === "first" ? "The first row defines the normalization (its ratio is 1 by construction)." : `Model intensities multiplied by ${cmp.unit}.`}`;
  plot(el.querySelector("#cPlot"), [{type: "scatter", mode: "markers", x: rows.map(r => r.label), y: rows.map(r => r.ratio),
    error_y: {type: "data", array: rows.map(r => Number.isFinite(r.err) ? r.err / r.mod : 0), visible: true}, marker: {size: 8}}],
    {yaxis: {title: {text: "measured / model"}, type: "log"}, xaxis: {type: "category"}, shapes: [{type: "line", xref: "paper", x0: 0, x1: 1, y0: 1, y1: 1, line: {dash: "dot", width: 1}}], margin: {l: 60, r: 10, t: 10, b: 80}});
  el.querySelector("#cDl").onclick = () => download(`comparison_${SYM[m.Z]}${m.A}.csv`, toCSV(rows, [{h: "observable", v: r => r.label}, {h: "measured", v: r => r.meas}, {h: "err", v: r => r.err},
    {h: "model_normalized", v: r => r.mod.toPrecision(5)}, {h: "model_per_mu", v: r => r.model.toExponential(5)}, {h: "ratio", v: r => r.ratio.toFixed(4)}]));
}
