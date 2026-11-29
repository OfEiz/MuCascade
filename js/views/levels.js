// Level energies: inspect the table in use, generate MuDirac input (local build or STFC Galaxy), load MuDirac output or a manual table.
import {SYM, jList, levelKey, diracEnergy} from "../physics.js";
import {mudiracInput, parseLevelText, mergeLevels, GALAXY_URL} from "../mudirac-io.js";
import {stateLabel} from "../cascade.js";
import {fix, fmt, plot, readFile, download, esc} from "../util.js";

let helpers, lv = {nmaxShow: 8, gen: {nmax: 7, electrons: "1s2", damped: false}, pasted: "", lastParse: null};
export function init(state, h) { helpers = h; }

export function render(state, el) {
  const m = state.model, L = m.lev.levels, Z = m.Z, A = m.A, ext = m.lev.extrapolated || new Set();
  const inp = mudiracInput({element: SYM[Z], isotope: A, ...lv.gen});
  el.innerHTML = `<h2>Level energies</h2>
  <p class="sub">The cascade needs E(n, l, j) for every level up to n = 20. Three sources: precomputed MuDirac tables (shipped with this site, n ≤ 7, hybrid above),
  your own MuDirac run (local build or the STFC Galaxy service), or a manual table. In use now: <b>${esc(m.lev.note)}</b>.</p>
  <div class="grid2">
  <div class="panel"><h4 style="margin-top:0">1 · Run MuDirac for ${SYM[Z]}-${A}</h4>
    <div class="row"><label>n<sub>max</sub> <input id="gN" type="number" min="3" max="10" value="${lv.gen.nmax}" style="width:60px"></label>
      <label>electrons <select id="gE"><option value="1s2">1s² (filled K; default here)</option><option value="">bare</option><option value="${SYM[Z]}">neutral ${SYM[Z]}</option></select></label>
      <label><input type="checkbox" id="gD" ${lv.gen.damped ? "checked" : ""}> damped settings (slow states)</label></div>
    <pre class="code" id="gIn">${esc(inp)}</pre>
    <div class="row"><button class="btn" id="gCopy">Copy input</button><button class="btn" id="gSave">Save ${SYM[Z]}${A}.in</button>
      <a class="btn" style="text-decoration:none" href="${GALAXY_URL}" target="_blank" rel="noopener">Open MuDirac on STFC Galaxy ↗</a></div>
    <p class="note"><b>Galaxy:</b> upload or paste this input as the tool's input file, run, download the <code>.xr.out</code> (and, with <code>output: 2</code>, the per-state <code>*.K1.out … </code> files), then load them in box 2.<br>
    <b>Local build:</b> <code>mudirac ${SYM[Z]}${A}.in</code>, or for complete tables with automatic retries:<br>
    <code>MUDIRAC=/path/to/mudirac python tools/run_mudirac_all.py ${SYM[Z]}-${A} --nmax ${lv.gen.nmax}</code> and load <code>data/levels/${SYM[Z]}${A}_1s2.json</code> (or commit it to the repository so it becomes a built-in table).<br>
    Each state is connected to 1s through the requested lines, so the <code>.xr.out</code> alone fixes all relative energies.
    Macs with a recent macOS need the one-line patch in <code>tools/mudirac_patch.md</code> (heap overflow for an empty electron background).</p></div>
  <div class="panel"><h4 style="margin-top:0">2 · Load MuDirac output or a manual table</h4>
    <div class="dropzone" id="lDrop">Drop files here (several at once: <code>.xr.out</code>, state <code>.out</code> files, level JSON) or <input type="file" id="lFile" multiple style="width:auto"></div>
    <p class="note" style="margin:8px 0 4px">…or paste rows <code>n l j E_keV</code> (binding energies, negative), or any of the file contents:</p>
    <textarea id="lPaste" placeholder="1 0 1/2 -2106.87\n2 0 1/2 -560.304\n2 1 1/2 -598.917\n2 1 3/2 -592.597">${esc(lv.pasted)}</textarea>
    <div class="row" style="margin-top:6px"><button class="btn primary" id="lUse">Use as level table</button><span class="note" id="lMsg"></span></div>
    <p class="note">Missing levels up to n = 20 are completed with the same hybrid rule as the built-in tables (point Dirac + first-order screening + residual ∝ n⁻³).
    The loaded table is kept until you reload the page; select “User table” in the sidebar to switch back to it.</p></div>
  </div>
  <div class="grid2">
    <div class="panel"><h4 style="margin-top:0">Table in use: MuDirac − point Dirac (eV)</h4><div class="plot" id="lPlot"></div>
      <p class="note">Finite size and vacuum polarization dominate for low n and low l; screening by the 1s² electrons (positive, less bound) for high n. Open markers: extrapolated levels.</p></div>
    <div class="panel"><div class="row"><h4 style="margin:0">Levels (keV)</h4><span class="spacer"></span>
      <label>show n ≤ <input id="lN" type="number" min="1" max="20" value="${lv.nmaxShow}" style="width:60px"></label><button class="btn" id="lDl">download all (n ≤ 20)</button></div>
      <div class="tablewrap" id="lTab" style="margin-top:6px"></div></div>
  </div>`;
  // generator
  el.querySelector("#gE").value = lv.gen.electrons;
  const regen = () => { lv.gen = {nmax: +el.querySelector("#gN").value || 7, electrons: el.querySelector("#gE").value, damped: el.querySelector("#gD").checked}; el.querySelector("#gIn").textContent = mudiracInput({element: SYM[Z], isotope: A, ...lv.gen}); };
  el.querySelectorAll("#gN, #gE, #gD").forEach(x => x.addEventListener("change", regen));
  el.querySelector("#gCopy").onclick = () => navigator.clipboard.writeText(el.querySelector("#gIn").textContent);
  el.querySelector("#gSave").onclick = () => download(`${SYM[Z]}${A}.in`, el.querySelector("#gIn").textContent, "text/plain");
  // loading
  const msg = el.querySelector("#lMsg");
  const useParts = (parts) => {
    const lev = mergeLevels(parts), warn = parts.flatMap(p => p.warnings);
    const n = Object.keys(lev).length; if (!n) { msg.innerHTML = '<span class="pull-bad">no levels recognised</span>'; return; }
    state.userLevels = lev; state.levelSource = "user"; document.querySelector("#inLev").value = "user";
    msg.innerHTML = `${n} levels loaded (${[...new Set(parts.map(p => p.kind))].join(", ")}).` + (warn.length ? `<br><span class="pull-mid">${warn.map(esc).join("<br>")}</span>` : "");
    helpers.refresh();
  };
  el.querySelector("#lUse").onclick = () => { lv.pasted = el.querySelector("#lPaste").value; try { useParts([parseLevelText(lv.pasted, {Z, A})]); } catch (e) { msg.innerHTML = `<span class="pull-bad">${esc(e.message)}</span>`; } };
  const loadFiles = async files => { try { const parts = []; for (const f of files) parts.push(parseLevelText(await readFile(f), {Z, A})); useParts(parts); } catch (e) { msg.innerHTML = `<span class="pull-bad">${esc(e.message)}</span>`; } };
  el.querySelector("#lFile").addEventListener("change", e => loadFiles([...e.target.files]));
  const dz = el.querySelector("#lDrop");
  dz.addEventListener("dragover", e => { e.preventDefault(); dz.classList.add("drag"); });
  dz.addEventListener("dragleave", () => dz.classList.remove("drag"));
  dz.addEventListener("drop", e => { e.preventDefault(); dz.classList.remove("drag"); loadFiles([...e.dataTransfer.files]); });
  // residual plot by l
  const LET = "spdfghiklmnoqrtuvwxyz", byL = new Map();
  for (const [k, E] of Object.entries(L)) { const [n, l, j] = k.split(",").map(Number); if (!byL.has(l)) byL.set(l, []); byL.get(l).push({n, j, d: (E - diracEnergy(Z, A, n, l, j)) * 1e3, ext: ext.has(k)}); }
  const tr = [...byL].filter(([l]) => l <= 6).map(([l, pts]) => { pts.sort((a, b) => a.n - b.n || a.j - b.j); return {name: `l = ${l} (${LET[l]})`, type: "scatter", mode: "markers",
    x: pts.map(p => p.n + (p.j > l ? 0.12 : -0.12)), y: pts.map(p => p.d), marker: {size: 6, symbol: pts.map(p => p.ext ? "circle-open" : "circle")},
    text: pts.map(p => `${stateLabel(p.n, l, p.j)}: ${fix(p.d, 1)} eV${p.ext ? " (extrapolated)" : ""}`), hovertemplate: "%{text}<extra></extra>"}; });
  plot(el.querySelector("#lPlot"), tr, {xaxis: {title: {text: "n"}}, yaxis: {title: {text: "E − E(point Dirac) (eV)"}, type: "linear"}, margin: {l: 64, r: 10, t: 30, b: 44}});
  // table
  const tab = () => {
    const nmax = +el.querySelector("#lN").value || 8; lv.nmaxShow = nmax;
    let t = `<table class="t"><tr><th class="l">state</th><th>E (keV)</th><th>point Dirac</th><th>Δ (eV)</th><th class="l">source</th></tr>`;
    for (let n = 1; n <= nmax; n++) for (let l = 0; l < n; l++) for (const j of jList(l).slice().reverse()) {
      const k = levelKey(n, l, j), E = L[k], D = diracEnergy(Z, A, n, l, j);
      t += `<tr><td class="l">${stateLabel(n, l, j)}</td><td>${fix(E, 4)}</td><td>${fix(D, 4)}</td><td>${fix((E - D) * 1e3, 1)}</td><td class="l">${ext.has(k) ? "extrapolated" : "table"}</td></tr>`;
    }
    el.querySelector("#lTab").innerHTML = t + "</table>";
  };
  el.querySelector("#lN").addEventListener("input", tab); tab();
  el.querySelector("#lDl").onclick = () => download(`levels_${SYM[Z]}${A}.txt`, `# ${SYM[Z]}-${A}: ${m.lev.note}\n# n l j E_keV source\n` +
    Object.entries(L).map(([k, E]) => { const [n, l, j] = k.split(",").map(Number); return [n, l, j, E, ext.has(k) ? "extrapolated" : "table"]; })
      .sort((a, b) => a[0] - b[0] || a[1] - b[1] || a[2] - b[2]).map(r => `${r[0]} ${r[1]} ${r[2] * 2}/2 ${r[3].toFixed(5)} ${r[4]}`).join("\n"), "text/plain");
}
