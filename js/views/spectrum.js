// Synthetic spectrum (Gaussian lines, detector settings shared with the design tab) and overlay of a measured spectrum.
// The only free number when comparing with data is one overall scale (or none: absolute normalization from the beam settings).
import {SYM} from "../physics.js";
import {DET, allLines, fwhm, gaussFrac} from "../detector.js";
import {settingsPanel, bindSettings} from "./design.js";
import {fmt, fix, plot, readFile, download, toCSV, esc, debounce} from "../util.js";

const sp = {emin: 0, emax: 0, bin: 0.01, log: true, data: null, dataName: "", unit: "keV", norm: "abs", nlo: 0, nhi: 0, scale: 1};

function parseSpectrum(txt) {
  const rows = [];
  for (const raw of txt.split(/\r?\n/)) {
    const f = raw.replace(/#.*/, "").trim().split(/[\s,;]+/).map(Number);
    if (f.length >= 2 && f.slice(0, 2).every(Number.isFinite)) rows.push(f.length >= 3 && Number.isFinite(f[2]) ? f.slice(0, 3) : f.slice(0, 2));
  }
  return rows.sort((a, b) => a[0] - b[0]);
}
export async function render(state, el) {
  if (el.dataset.built !== "1") {
    el.innerHTML = `<h2>Spectrum</h2>
    <p class="sub">Model spectrum = Σ lines × Gaussian(FWHM(E)) × efficiency, binned; plus optional escape peaks and flat background. Load a measured spectrum
    to overlay it. Comparison uses either the absolute normalization from the beam settings or one scale factor fitted over a window you choose — no cascade parameter is fitted here.</p>
    <div class="panel" id="sSet"></div>
    <div class="panel"><div class="row">
      <label>E from <input id="sEmin" type="number" step="any" style="width:90px"> to <input id="sEmax" type="number" step="any" style="width:90px"> keV</label>
      <label>model bin <input id="sBin" type="number" step="any" value="${sp.bin}" style="width:80px"> keV</label>
      <label><input type="checkbox" id="sLog" ${sp.log ? "checked" : ""}> log y</label>
      <button class="btn" id="sDl">model CSV</button></div>
      <div class="plot" id="sPlot" style="min-height:440px"></div><div class="plot" id="sRes" style="min-height:180px"></div>
      <div id="sInfo" class="note"></div></div>
    <div class="panel"><h4 style="margin-top:0">Measured spectrum</h4>
      <div class="dropzone" id="sDrop">Drop a text/CSV file here (columns: energy, counts[, σ]) or <input type="file" id="sFile" style="width:auto"></div>
      <div class="row" style="margin-top:8px">
        <label>energy unit <select id="sUnit"><option value="keV">keV</option><option value="eV">eV</option></select></label>
        <label>normalization <select id="sNorm"><option value="abs">absolute (beam settings)</option><option value="win">one scale fitted in window</option></select></label>
        <label>window <input id="sLo" type="number" step="any" style="width:90px"> – <input id="sHi" type="number" step="any" style="width:90px"> keV</label>
        <button class="btn" id="sClear">remove data</button></div>
      <p class="note">Model counts per data bin are integrated over each bin (bin edges halfway between the given energies), so the data binning is respected.</p></div>`;
    el.dataset.built = "1";
    const go = debounce(() => update(state, el), 200);
    el.querySelector("#sEmin").addEventListener("input", e => { sp.emin = +e.target.value || 0; go(); });
    el.querySelector("#sEmax").addEventListener("input", e => { sp.emax = +e.target.value || 0; go(); });
    el.querySelector("#sBin").addEventListener("input", e => { sp.bin = Math.max(+e.target.value || 0.01, 1e-4); go(); });
    el.querySelector("#sLog").addEventListener("change", e => { sp.log = e.target.checked; go(); });
    el.querySelector("#sUnit").addEventListener("change", e => { sp.unit = e.target.value; go(); });
    el.querySelector("#sNorm").addEventListener("change", e => { sp.norm = e.target.value; go(); });
    el.querySelector("#sLo").addEventListener("input", e => { sp.nlo = +e.target.value || 0; go(); });
    el.querySelector("#sHi").addEventListener("input", e => { sp.nhi = +e.target.value || 0; go(); });
    el.querySelector("#sClear").addEventListener("click", () => { sp.data = null; sp.dataName = ""; go(); });
    const load = async f => { sp.data = parseSpectrum(await readFile(f)); sp.dataName = f.name; if (!sp.data.length) alert("No numeric columns found."); go(); };
    el.querySelector("#sFile").addEventListener("change", e => e.target.files[0] && load(e.target.files[0]));
    const dz = el.querySelector("#sDrop");
    dz.addEventListener("dragover", e => { e.preventDefault(); dz.classList.add("drag"); });
    dz.addEventListener("dragleave", () => dz.classList.remove("drag"));
    dz.addEventListener("drop", e => { e.preventDefault(); dz.classList.remove("drag"); e.dataTransfer.files[0] && load(e.dataTransfer.files[0]); });
  }
  const set = el.querySelector("#sSet"); set.innerHTML = settingsPanel(); bindSettings(set, rebuild => rebuild ? render(state, el) : update(state, el));
  await update(state, el);
}

async function update(state, el) {
  const lines = (await allLines(state)).filter(l => l.counts > 0);
  const data = sp.data ? sp.data.map(r => [sp.unit === "eV" ? r[0] / 1e3 : r[0], r[1], r[2]]) : null;
  let lo = sp.emin, hi = sp.emax;
  if (!lo && !hi) {
    if (data?.length) { lo = data[0][0]; hi = data[data.length - 1][0]; }
    else { const strong = lines.filter(l => l.kind === "line").sort((a, b) => b.counts - a.counts).slice(0, 40); lo = Math.max(0, Math.min(...strong.map(l => l.E)) * 0.9); hi = Math.max(...strong.map(l => l.E)) * 1.05; }
  } else if (!hi) hi = lo * 2; else if (!lo) lo = 0;
  // model on a fine grid (counts per bin of width sp.bin)
  const bin = Math.max(sp.bin, (hi - lo) / 20000), nb = Math.ceil((hi - lo) / bin), x = [], y = [];
  // lines are sorted by energy: only visit those within 5 FWHM of the bin
  const Es = lines.map(l => l.E), W = lines.map(l => fwhm(l.E)), wmax = Math.max(...W, 1e-4);
  const first = e => { let a = 0, b = Es.length; while (a < b) { const m = (a + b) >> 1; if (Es[m] < e) a = m + 1; else b = m; } return a; };
  const binCounts = (a, b) => {
    let s = DET.bkg * (b - a);
    for (let i = first(a - 5 * wmax); i < Es.length && Es[i] <= b + 5 * wmax; i++) { const w = W[i]; if (Es[i] < a - 5 * w || Es[i] > b + 5 * w) continue; s += lines[i].counts * gaussFrac(Es[i], w, a, b); }
    return s;
  };
  for (let i = 0; i < nb; i++) { const a = lo + i * bin; x.push(a + bin / 2); y.push(binCounts(a, a + bin)); }
  const traces = [], info = [];
  let scale = 1, res = null;
  if (data?.length) {
    const ed = data.map((r, i) => [i ? 0.5 * (data[i - 1][0] + r[0]) : r[0] - 0.5 * (data[1]?.[0] - r[0] || sp.bin), i < data.length - 1 ? 0.5 * (r[0] + data[i + 1][0]) : r[0] + 0.5 * (r[0] - (data[i - 1]?.[0] ?? r[0] - sp.bin))]);
    const inR = data.map((r, i) => r[0] >= lo && r[0] <= hi ? i : -1).filter(i => i >= 0);
    const mod = new Map(inR.map(i => [i, binCounts(ed[i][0], ed[i][1])]));
    const sig = i => data[i][2] ?? Math.sqrt(Math.max(data[i][1], 1));
    if (sp.norm === "win") {
      const wlo = sp.nlo || lo, whi = sp.nhi || hi; let num = 0, den = 0;
      for (const i of inR) if (data[i][0] >= wlo && data[i][0] <= whi) { const m = mod.get(i), s2 = sig(i) ** 2; num += data[i][1] * m / s2; den += m * m / s2; }
      scale = den > 0 ? num / den : 1;
      info.push(`fitted scale = ${fmt(scale, 4)} ± ${fmt(den > 0 ? 1 / Math.sqrt(den) : NaN, 2)} over ${fix(wlo, 3)}–${fix(whi, 3)} keV (equivalent to ${fmt(scale * DET.stopRate * DET.hours * 3600 * DET.omega, 3)} stops × Ω × ε-scale)`);
    }
    let chi2 = 0, nn = 0; const rx = [], ry = [];
    for (const i of inR) { const p = (data[i][1] - scale * mod.get(i)) / sig(i); rx.push(data[i][0]); ry.push(p); chi2 += p * p; nn++; }
    info.push(`${esc(sp.dataName)}: ${data.length} bins, χ²/N = ${fix(chi2, 1)}/${nn} in the plotted range (statistical errors ${data[0][2] !== undefined ? "from file" : "√N"}).`);
    traces.push({name: "measured", type: "scatter", mode: "lines", line: {shape: "hvh", width: 1, color: "#888"}, x: inR.map(i => data[i][0]), y: inR.map(i => data[i][1])});
    traces.push({name: `model × ${fmt(scale, 3)} (data bins)`, type: "scatter", mode: "lines", line: {shape: "hvh", width: 1.4, color: "#c0504d"}, x: inR.map(i => data[i][0]), y: inR.map(i => scale * mod.get(i))});
    res = [{type: "scatter", mode: "lines", x: rx, y: ry, line: {shape: "hvh", width: 1}, name: "pull"}];
  } else {
    traces.push({name: `model (${fix(bin * 1e3, 0)} eV bins)`, type: "scatter", mode: "lines", line: {shape: "hvh", width: 1.3, color: "#2f5fa7"}, x, y});
  }
  // label the strongest lines in view
  const vis = lines.filter(l => l.E >= lo && l.E <= hi && l.kind === "line").sort((a, b) => b.counts - a.counts).slice(0, 14);
  const pk = vis.map(l => scale * binCounts(l.E - bin / 2, l.E + bin / 2));
  traces.push({name: "strongest lines", type: "scatter", mode: "markers+text", x: vis.map(l => l.E), y: pk.map(v => v * 1.15 + 1e-9), text: vis.map(l => l.label.replace(/1\/2|3\/2|5\/2|7\/2|9\/2/g, m => ({"1/2": "₁/₂", "3/2": "₃/₂", "5/2": "₅/₂", "7/2": "₇/₂", "9/2": "₉/₂"}[m]))),
    textposition: "top center", textfont: {size: 10}, marker: {size: 3, color: "#888"}, hoverinfo: "text", hovertext: vis.map(l => `${l.label} ${fix(l.E, 3)} keV, ${l.comp}`)});
  // log axis: from 6 decades below the maximum (or 0.5 count when data are shown) to just above the maximum
  const allY = traces.slice(0, -1).flatMap(t => t.y).filter(v => v > 0), ymaxP = allY.length ? Math.max(...allY) : 1;
  const ylo = data?.length ? Math.log10(0.5) : Math.log10(ymaxP) - 6;
  plot(el.querySelector("#sPlot"), traces, {xaxis: {title: {text: "energy (keV)"}, range: [lo, hi]},
    yaxis: {title: {text: "counts per bin"}, type: sp.log ? "log" : "linear", ...(sp.log ? {range: [ylo, Math.log10(ymaxP) + 0.4]} : {})}});
  if (res) plot(el.querySelector("#sRes"), res, {xaxis: {title: {text: "energy (keV)"}, range: [lo, hi]}, yaxis: {title: {text: "(data − model)/σ"}}, margin: {l: 60, r: 16, t: 6, b: 40}, showlegend: false});
  else el.querySelector("#sRes").innerHTML = "";
  el.querySelector("#sInfo").innerHTML = info.join("<br>") || `Absolute normalization: ${fmt(DET.stopRate * DET.hours * 3600, 3)} stops × Ω/4π ${DET.omega} × efficiency.`;
  el.querySelector("#sDl").onclick = () => download(`spectrum_model_${SYM[state.Z]}${state.A}.csv`, toCSV(x.map((e, i) => ({e, c: y[i]})), [{h: "E_keV(bin centre)", v: r => r.e.toFixed(5)}, {h: "counts", v: r => r.c.toPrecision(6)}]));
}
