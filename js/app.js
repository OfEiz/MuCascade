// Application controller: sidebar state, URL hash, recomputation, tab switching.
import {SYM, ZMIN, ZMAX} from "./physics.js";
import {PRESETS} from "./presets.js";
import {MAIN_A, levelIndex} from "./data.js";
import {computeTarget} from "./model.js";
import {$, $$, debounce, fmt} from "./util.js";
import * as vCascade from "./views/cascade.js";
import * as vDesign from "./views/design.js";
import * as vSpectrum from "./views/spectrum.js";
import * as vCompare from "./views/compare.js";
import * as vLevels from "./views/levels.js";
import * as vBench from "./views/bench.js";
import * as vDocs from "./views/docs.js";

const VIEWS = {cascade: vCascade, design: vDesign, spectrum: vSpectrum, compare: vCompare, levels: vLevels, bench: vBench, docs: vDocs};
export const state = {Z: 29, A: 63, levelSource: "mudirac", userLevels: null, preset: "metal", params: {...PRESETS.metal}, view: "cascade", model: null, levelFiles: []};
const listeners = new Set();
export const onModel = fn => listeners.add(fn);

function readParams() {
  const p = {...state.params};
  if (p.model === "iso") { p.n0 = +$("#inN0i").value; p.ne0 = +$("#inNe").value; p.statAlpha = +$("#inAli").value; }
  else {
    p.n0 = +$("#inN0").value; p.fK = +$("#inFK").value; p.fO = +$("#inFO").value;
    if ($("#inForm").value === "stat") { p.statAlpha = +$("#inAl").value; } else { p.statAlpha = null; p.a = +$("#inAa").value; p.b = +$("#inBb").value; }
  }
  return p;
}
function writeParams() {
  const p = state.params, iso = p.model === "iso";
  $("#v2params").hidden = iso; $("#isoparams").hidden = !iso;
  if (iso) { $("#inN0i").value = p.n0; $("#inNe").value = p.ne0; $("#inAli").value = p.statAlpha ?? 0; }
  else {
    $("#inN0").value = p.n0; $("#inFK").value = p.fK; $("#inFO").value = p.fO;
    const stat = p.statAlpha !== null && p.statAlpha !== undefined;
    $("#inForm").value = stat ? "stat" : "poly"; $("#inAa").value = p.a ?? 0; $("#inBb").value = p.b ?? 0; $("#inAl").value = p.statAlpha ?? 0;
  }
  syncForm();
}
function syncForm() { const stat = $("#inForm").value === "stat"; $("#rowA").hidden = stat; $("#rowB").hidden = stat; $("#rowAl").hidden = !stat; }
function presetNote() {
  const pr = PRESETS[state.preset];
  const changed = pr && JSON.stringify(Object.entries(pr).filter(([k]) => !["label", "calibration"].includes(k)).map(([k, v]) => [k, v])) !==
    JSON.stringify(Object.entries(pr).filter(([k]) => !["label", "calibration"].includes(k)).map(([k]) => [k, state.params[k]]));
  $("#presetNote").textContent = pr ? pr.calibration : "";
  $("#paramNote").innerHTML = changed ? "<b>Edited</b>: parameters differ from the preset." : "";
}

// ---- URL hash <-> state
function toHash() {
  const p = state.params, q = new URLSearchParams({Z: state.Z, A: state.A, lev: state.levelSource, preset: state.preset, view: state.view});
  for (const k of ["model", "a", "b", "fK", "fO", "n0", "statAlpha", "ne0"]) if (p[k] !== undefined && p[k] !== null) q.set(k, p[k]);
  return "#" + q.toString();
}
function fromHash() {
  const q = new URLSearchParams(location.hash.slice(1)); if (!q.has("Z")) return;
  state.Z = +q.get("Z"); state.A = +q.get("A"); state.levelSource = q.get("lev") || "mudirac"; state.preset = q.get("preset") || "metal"; state.view = q.get("view") || "cascade";
  const p = {...(PRESETS[state.preset] || PRESETS.metal)};
  for (const k of ["a", "b", "fK", "fO", "n0", "statAlpha", "ne0"]) if (q.has(k)) p[k] = q.get(k) === "null" ? null : +q.get(k);
  if (q.has("model")) p.model = q.get("model");
  if (!q.has("statAlpha") && p.model !== "iso") p.statAlpha = null;
  state.params = p;
}

async function recompute() {
  state.params = readParams(); presetNote();
  history.replaceState(null, "", toHash());
  const st = $("#status"); st.className = "status"; st.textContent = "computing…";
  try {
    state.model = await computeTarget({Z: state.Z, A: state.A, params: state.params, levelSource: state.levelSource, userLevels: state.userLevels});
    const m = state.model, r = m.res;
    $("#levNote").textContent = m.lev.note;
    const y = (n, l, n2, l2) => r.X.get(`${n},${l},${n2},${l2}`) || 0;
    $("#quick").innerHTML = `P(2s) = <b>${(100 * r.P2s).toFixed(2)} %</b><br>2p→1s = ${(100 * y(2, 1, 1, 0)).toFixed(1)} %; 3d→2p = ${(100 * y(3, 2, 2, 1)).toFixed(1)} %<br>
      (3p→2s)/(3d→2p) = <b>${fmt(y(3, 1, 2, 0) / y(3, 2, 2, 1), 3)}</b><br>2s→2p₁/₂ = ${fmt(1e3 * r.P2s * m.twoS.comp[0].brX, 3)}×10⁻³, 2s→2p₃/₂ = ${fmt(1e3 * r.P2s * m.twoS.comp[1].brX, 3)}×10⁻³ per μ`;
    st.textContent = `${SYM[state.Z]}-${state.A}: cascade ${m.ms.toFixed(0)} ms`;
    listeners.forEach(fn => fn(m)); render();
  } catch (e) { console.error(e); st.className = "status err"; st.textContent = e.message; }
}
const recomputeSoon = debounce(recompute, 150);
export const refresh = () => recompute();

function render() { const v = VIEWS[state.view]; if (v && state.model) v.render(state, $(`#view-${state.view}`)); }
function setView(name) {
  state.view = name; $$("#tabs button").forEach(b => b.classList.toggle("on", b.dataset.view === name));
  $$("section.view").forEach(s => s.classList.toggle("on", s.id === `view-${name}`));
  history.replaceState(null, "", toHash()); render();
}

async function init() {
  const zs = $("#inZ");
  for (let Z = ZMIN; Z <= ZMAX; Z++) zs.append(new Option(`${Z} ${SYM[Z]}`, Z));
  const ps = $("#inPreset"); for (const [k, v] of Object.entries(PRESETS)) ps.append(new Option(v.label, k)); ps.append(new Option("Custom", "custom"));
  fromHash();
  zs.value = state.Z; $("#inA").value = state.A; $("#inLev").value = state.levelSource; ps.value = state.preset; writeParams();
  const idx = await levelIndex(); state.levelFiles = idx;
  zs.addEventListener("change", () => { state.Z = +zs.value; state.A = MAIN_A[state.Z]; $("#inA").value = state.A; recompute(); });
  $("#inA").addEventListener("change", () => { state.A = +$("#inA").value; recompute(); });
  $("#inLev").addEventListener("change", () => { state.levelSource = $("#inLev").value; recompute(); });
  ps.addEventListener("change", () => { state.preset = ps.value; if (PRESETS[ps.value]) state.params = {...PRESETS[ps.value]}; writeParams(); recompute(); });
  $("#inForm").addEventListener("change", () => { syncForm(); recomputeSoon(); });
  for (const id of ["inN0", "inAa", "inBb", "inAl", "inFK", "inFO", "inN0i", "inNe", "inAli"]) $("#" + id).addEventListener("input", recomputeSoon);
  $$("#tabs button").forEach(b => b.addEventListener("click", () => setView(b.dataset.view)));
  $("#btnShare").addEventListener("click", async () => { try { await navigator.clipboard.writeText(location.href); $("#btnShare").textContent = "Link copied"; } catch { prompt("Copy this link:", location.href); } setTimeout(() => $("#btnShare").textContent = "Copy link to these settings", 1500); });
  for (const v of Object.values(VIEWS)) v.init?.(state, {refresh, setView, onModel});
  setView(state.view);
  await recompute();
}
init();
