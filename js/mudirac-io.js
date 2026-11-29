// MuDirac input generation and output parsing (works for the local build, the Galaxy tool, or hand-made tables).
import {jList, levelKey, diracEnergy, kScreen, SYM} from "./physics.js";

const SHELLS = "KLMNOPQRSTUVWXYZ";
export function iupac(n, l, j) { return n === 1 ? "K1" : `${SHELLS[n - 1]}${l === 0 ? 1 : (j < l ? 2 * l : 2 * l + 1)}`; }
export function fromIupac(s) {             // "M4" -> [3, 2, 1.5]
  const m = /^([K-Z])(\d+)$/.exec(s.trim()); if (!m) return null;
  const n = SHELLS.indexOf(m[1]) + 1, k = +m[2];
  if (k === 1) return [n, 0, 0.5];
  const l = Math.floor(k / 2), j = k % 2 === 0 ? l - 0.5 : l + 0.5;
  return l < n ? [n, l, j] : null;
}
// an E1 partner for each state such that every state is connected to K1 (1s) through the requested lines
function partner(n, l, j) {
  if (n === 1) return [2, 1, 0.5];
  if (l === 0) return n === 2 ? [3, 1, 0.5] : [n - 1, 1, 0.5];   // stays inside n <= nmax (nmax >= 3)
  if (l === 1) return [1, 0, 0.5];
  return [l, l - 1, l - 0.5];
}
/** MuDirac input file covering every (n, l, j) with n <= nmax (one line per state). */
export function mudiracInput({element, isotope, nmax = 7, electrons = "1s2", uehling = true, nuclear = "FERMI2", damped = false}) {
  nmax = Math.max(3, nmax); const pairs = new Set();
  for (let n = 1; n <= nmax; n++) for (let l = 0; l < n; l++) for (const j of jList(l)) {
    const p = partner(n, l, j), [lo, up] = p[0] < n ? [p, [n, l, j]] : [[n, l, j], p];
    pairs.add(`${iupac(...lo)}-${iupac(...up)}`);
  }
  const lines = [`element: ${element}`, `isotope: ${isotope}`, `nuclear_model: ${nuclear}`, `uehling_correction: ${uehling ? "T" : "F"}`];
  if (electrons) lines.push(`electronic_config: ${electrons}`);
  lines.push(`xr_lines: ${[...pairs].sort().join(",")}`, "output: 2", "xr_print_precision: 6");
  if (damped) lines.push("max_E_iter: 1000", "max_state_iter: 1000", "energy_damp: 0.5");
  return lines.join("\n") + "\n";
}

/** Parse any supported text into {levels: {key: E_keV}, kind, warnings}.
 *  Supported: MuDirac .xr.out (transition energies; absolute offset fixed by anchoring 1s to point Dirac + screening),
 *  MuDirac state files (*.K1.out ... with "DiracState with n = .., l = .., s = .." and "E = ... + mc^2"),
 *  JSON from tools/run_mudirac_all.py ({levels_keV:{...}}) or a plain {"n,l,j": E_keV} object,
 *  and plain text rows "n l j E_keV" (j as 1/2, 3/2 or 0.5 ...; '#' comments). */
export function parseLevelText(text, {Z, A} = {}) {
  const t = text.trim(), warnings = [];
  if (t.startsWith("{")) {
    const d = JSON.parse(t), src = d.levels_keV || d;
    const out = {}; let nmax = d.nmax_computed ?? Infinity;
    for (const [k, v] of Object.entries(src)) { const [n] = k.split(",").map(Number); if (n <= nmax) out[normKey(k)] = +v; }
    return {levels: out, kind: "json", warnings, meta: d.levels_keV ? {element: d.element, A: d.A, electrons: d.electrons} : null};
  }
  const st = /DiracState with n = (\d+), l = (\d+), s = (\d+)/.exec(t), se = /E = ([-0-9.eE+]+) \+ mc\^2/.exec(t);
  if (st && se) {
    const n = +st[1], l = +st[2], s = +st[3], j = l === 0 ? 0.5 : (s === 1 ? l + 0.5 : l - 0.5);
    return {levels: {[levelKey(n, l, j)]: +se[1] / 1e3}, kind: "state", warnings};
  }
  if (/^Line\s+DeltaE/m.test(t) || /^[K-Z]\d+-[K-Z]\d+\s/m.test(t)) return parseXr(t, {Z, A, warnings});
  const out = {};
  for (const raw of t.split(/\r?\n/)) {
    const line = raw.replace(/#.*/, "").trim(); if (!line) continue;
    const f = line.split(/[\s,;]+/); if (f.length < 4) { warnings.push(`skipped: "${raw}"`); continue; }
    const n = +f[0], l = +f[1], j = f[2].includes("/") ? eval_frac(f[2]) : +f[2], E = +f[3];
    if (![n, l, j, E].every(Number.isFinite) || l >= n || Math.abs(Math.abs(j - l) - 0.5) > 1e-9) { warnings.push(`skipped: "${raw}"`); continue; }
    out[levelKey(n, l, j)] = E;
  }
  return {levels: out, kind: "table", warnings};
}
const eval_frac = s => { const [a, b] = s.split("/").map(Number); return a / b; };
const normKey = k => { const [n, l, j] = k.split(",").map(Number); return levelKey(n, l, j); };

function parseXr(t, {Z, A, warnings}) {
  const edges = [];
  for (const raw of t.split(/\r?\n/)) {
    const m = /^([K-Z]\d+)-([K-Z]\d+)\s+([-0-9.eE+]+)/.exec(raw.trim()); if (!m) continue;
    const a = fromIupac(m[1]), b = fromIupac(m[2]); if (!a || !b) { warnings.push(`unknown state in "${raw}"`); continue; }
    edges.push([levelKey(...a), levelKey(...b), +m[3] / 1e3]);   // E(b) - E(a) = DeltaE (b is the upper state)
  }
  const adj = new Map(), add = (x, y, d) => { if (!adj.has(x)) adj.set(x, []); adj.get(x).push([y, d]); };
  for (const [a, b, d] of edges) { add(a, b, d); add(b, a, -d); }
  const anchorE = key => { const [n, l, j] = key.split(",").map(Number); return Z ? diracEnergy(Z, A, n, l, j) + kScreen(n, l, Z, A, Z - 1.3125, 2) : 0; };
  const out = {}; let comps = 0;
  // anchor each connected group at its most circular, highest-n state, where point Dirac + screening is accurate to ~1 eV
  const circ = k => { const [n, l, j] = k.split(",").map(Number); return [l === n - 1 ? 1 : 0, n, l, j]; };
  const nodes = [...adj.keys()].sort((p, q) => { const a = circ(p), b = circ(q); for (let i = 0; i < 4; i++) if (a[i] !== b[i]) return b[i] - a[i]; return 0; });
  for (const root of nodes) {
    if (root in out) continue;
    comps++; out[root] = anchorE(root); const queue = [root];
    while (queue.length) { const x = queue.shift(); for (const [y, d] of adj.get(x)) if (!(y in out)) { out[y] = out[x] + d; queue.push(y); } }
  }
  if (comps > 1) warnings.push(`${comps} disconnected groups of states: each anchored to point Dirac + screening at its most circular level, so transition energies between groups are approximate. Use the generated input (every state linked to 1s) to avoid this.`);
  warnings.push(".xr.out gives only energy differences: absolute energies are anchored to point Dirac + screening at the most circular high-n state (offset cancels in all transition energies).");
  return {levels: out, kind: "xr", warnings};
}
/** Merge parsed pieces (several files) into one table; later pieces override earlier ones. */
export function mergeLevels(parts) { return Object.assign({}, ...parts.map(p => p.levels)); }
export const GALAXY_URL = "https://materialsgalaxy.stfc.ac.uk/?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fmuon-spectroscopy-computational-project%2Fmudirac%2Fmudirac%2F1.0.1%2Bgalaxy0&version=latest";
export const elementSymbol = Z => SYM[Z];
