// Muonic cascade engine: port of cascade_v2() and cascade_iso() from tools/python, plus a 2s-decay module
// and the j-resolved line list. Inputs are plain objects so the same code runs in the browser and in Node.
import {redMass, bohr1, alphaInterp, transitionEnergy, fsWeights, levelKey, diracEnergy, HA, C_AU, AU_TIME} from "./physics.js";

export const NMAX = 20;
export const tkey = (n, l, n2, l2) => `${n},${l},${n2},${l2}`;

// arad: [[n,l,n2,l2,rate], ...] from data/arad.json. Returns {rate: Map, out: Map("n,l" -> [[n,l,n2,l2,rate], ...])}
export function prepareArad(list) {
  const rate = new Map(), out = new Map();
  for (const t of list) { rate.set(tkey(t[0], t[1], t[2], t[3]), t[4]); const k = `${t[0]},${t[1]}`; if (!out.has(k)) out.set(k, []); out.get(k).push(t); }
  return {list, rate, out};
}
function initialL(n0, {a = 0.10, b = 0, statAlpha = null, flat = false} = {}) {
  const w = [];
  for (let l = 0; l < n0; l++) w.push(flat ? 1 : statAlpha !== null && statAlpha !== undefined ? (2 * l + 1) * Math.exp(statAlpha * l) : Math.max(1 + a * l + b * l * l, 0));
  const s = w.reduce((x, y) => x + y, 0); return w.map(x => x / s);
}
// transition energies for every E1 transition with n <= n0
export function transitionEnergies(Z, A, levels, arad, n0 = 20) {
  const Et = new Map();
  for (const [n, l, n2, l2] of arad.list) if (n <= n0) Et.set(tkey(n, l, n2, l2), transitionEnergy(Z, A, n, l, n2, l2, levels));
  return Et;
}

// Electron holes made by Auger emission during the cascade (2s decay not included: add P2s x twoSDecay().brAugerK).
// kHoles: K-shell Auger emissions per muon; outerHoles: L, M, ... emissions per muon; kHolesByN: K holes from each upper shell n.
function holeTotals(AU, AK) {
  let k = 0, all = 0; const byN = {};
  for (const [key, v] of AK) { k += v; const n = +key.split(",")[0]; byN[n] = (byN[n] || 0) + v; }
  for (const v of AU.values()) all += v;
  return {kHoles: k, outerHoles: all - k, kHolesByN: byN};
}

/** cascade_v2: constant electron availability fK (K shell) and fO (outer shells).
 *  Radiative rates: hydrogenic radial integrals scaled by (E/E_Bohr)^3; Auger: tabulated alpha at the real energy.
 *  Returns {X: Map(tkey -> radiative yield per muon), auger: Map, P2s, pop: Map("n,l" -> population), Et} */
export function cascadeV2({Z, A, levels, arad, tables, a = 0.10, b = 0, fK = 0.82, fO = 1.19, n0 = 20, statAlpha = null, Et = null}) {
  const B1 = bohr1(Z, A); Et = Et || transitionEnergies(Z, A, levels, arad, n0);
  const pop = new Map(); for (let n = 1; n <= NMAX; n++) for (let l = 0; l < n; l++) pop.set(`${n},${l}`, 0);
  initialL(n0, {a, b, statAlpha}).forEach((w, l) => pop.set(`${n0},${l}`, w));
  const X = new Map(), AU = new Map(), AK = new Map();
  for (let n = n0; n > 1; n--) for (let l = 0; l < n; l++) {
    const p = pop.get(`${n},${l}`); if (p === 0 || (n === 2 && l === 0)) continue;
    const tr = arad.out.get(`${n},${l}`), Wt = [], R = [], K = []; let S = 0;
    for (const t of tr) {
      const k = tkey(t[0], t[1], t[2], t[3]), E = Et.get(k), EB = B1 * (1 / t[2] ** 2 - 1 / t[0] ** 2);
      const [aK, aO] = alphaInterp(tables, E), rad = t[4] * (E / EB) ** 3;
      R.push(rad); K.push(rad * fK * aK); Wt.push(rad * (1 + fK * aK + fO * aO)); S += Wt[Wt.length - 1];
    }
    tr.forEach((t, i) => { const d = `${t[2]},${t[3]}`; pop.set(d, pop.get(d) + p * Wt[i] / S); X.set(tkey(t[0], t[1], t[2], t[3]), p * R[i] / S); AU.set(tkey(t[0], t[1], t[2], t[3]), p * (Wt[i] - R[i]) / S); AK.set(tkey(t[0], t[1], t[2], t[3]), p * K[i] / S); });
  }
  return {X, auger: AU, augerK: AK, ...holeTotals(AU, AK), P2s: pop.get("2,0"), pop, Et};
}

/** cascade_iso: isolated atom or molecule with a finite electron reservoir ne0 at n0 (non-integer = mixture), no refilling.
 *  K-shell Auger available with weight min(N,2)/2, outer-shell Auger with (N-2)/(Z-2) (capped at 1). Each Auger step removes one electron.
 *  useBohr = true reproduces the original cascade_iso (Bohr energies, unscaled radiative rates). */
export function cascadeIso({Z, A, levels, arad, tables, ne0, alpha = 0, n0 = 16, flat = false, useBohr = false}) {
  const B1 = bohr1(Z, A), Nout = Math.max(Z - 2, 1), Nmax = Math.ceil(ne0) + 1;
  const Et = useBohr ? null : transitionEnergies(Z, A, levels, arad, n0);
  const wLo = Math.ceil(ne0) - ne0, frac = ne0 % 1 !== 0;
  const Ns = [[Math.floor(ne0), frac ? wLo : 1], [Math.ceil(ne0), frac ? 1 - wLo : 0]];
  const pop = new Map(), add = (k, v) => pop.set(k, (pop.get(k) || 0) + v);
  const wl = initialL(n0, {statAlpha: alpha, flat});
  for (const [N, wN] of Ns) { if (wN <= 0) continue; wl.forEach((w, l) => add(`${n0},${l},${N}`, wN * w)); }
  const X = new Map(), AU = new Map(), AK = new Map();
  for (let n = n0; n > 1; n--) for (let l = 0; l < n; l++) for (let N = Nmax; N >= 0; N--) {
    const p = pop.get(`${n},${l},${N}`) || 0; if (p === 0 || (n === 2 && l === 0)) continue;
    const ch = []; let S = 0;
    for (const t of arad.out.get(`${n},${l}`)) {
      const EB = B1 * (1 / t[2] ** 2 - 1 / t[0] ** 2), E = useBohr ? EB : Et.get(tkey(t[0], t[1], t[2], t[3]));
      const [aK, aO] = alphaInterp(tables, E), rad = t[4] * (useBohr ? 1 : (E / EB) ** 3);
      const aKe = N >= 1 ? aK * Math.min(N, 2) / 2 : 0, aeff = aKe + aO * Math.min(Math.max(N - 2, 0), Nout) / Nout;
      ch.push([t, rad, rad * aeff, rad * aKe]); S += rad * (1 + aeff);
    }
    for (const [t, r, au, auK] of ch) {
      add(`${t[2]},${t[3]},${N}`, p * r / S); if (au > 0) add(`${t[2]},${t[3]},${N - 1}`, p * au / S);
      const k = tkey(t[0], t[1], t[2], t[3]); X.set(k, (X.get(k) || 0) + p * r / S);
      AU.set(k, (AU.get(k) || 0) + p * au / S); AK.set(k, (AK.get(k) || 0) + p * auK / S);
    }
  }
  let P2s = 0; for (const [k, v] of pop) if (k.startsWith("2,0,")) P2s += v;
  return {X, auger: AU, augerK: AK, ...holeTotals(AU, AK), P2s, pop, Et};
}

/** Decay of the 2s level (not part of the validated v2 code; see docs): E1 to 2p1/2 and 2p3/2 (radiative, hydrogenic
 *  matrix element R = 3*sqrt(3) a_mu / Z, statistical 1/3 : 2/3 split times omega^3) and E1 conversion on K and outer electrons
 *  with the same availability factors; 2s -> 1s by two-photon E1 (8.2283 s^-1 Z^6 m_r/m_e) and M1 (2.496e-6 s^-1 Z^10 m_r/m_e),
 *  both point-nucleus hydrogenic scalings. Returns rates (s^-1) and branching ratios. */
export function twoSDecay({Z, A, levels, tables, fK = 0.82, fO = 1.19}) {
  const mrRatio = redMass(A) * 1e3 / 510.99895;            // m_r / m_e
  const R2 = 27 / (Z * Z) / (mrRatio * mrRatio);            // (3 sqrt3 a_mu/Z)^2 in bohr^2
  const out = {comp: []}; let tot = 0;
  for (const [j2, frac] of [[0.5, 1 / 3], [1.5, 2 / 3]]) {
    const E = (levels?.[levelKey(2, 0, 0.5)] ?? diracEnergy(Z, A, 2, 0, 0.5)) - (levels?.[levelKey(2, 1, j2)] ?? diracEnergy(Z, A, 2, 1, j2));
    if (!(E > 0)) { out.comp.push({j2, E, rad: 0, aK: 0, aO: 0, auger: 0}); continue; }
    const w = E / HA, rad = (4 / 3) * w ** 3 / C_AU ** 3 * frac * R2 / AU_TIME;
    const [aK, aO] = alphaInterp(tables, E), auger = rad * (fK * aK + fO * aO);
    out.comp.push({j2, E, rad, aK, aO, auger, augerK: rad * fK * aK}); tot += rad + auger;
  }
  out.twoE1 = 8.2283 * Z ** 6 * mrRatio; out.M1 = 2.496e-6 * Z ** 10 * mrRatio; tot += out.twoE1 + out.M1;
  out.total = tot;
  for (const c of out.comp) { c.brX = c.rad / tot; c.brAuger = c.auger / tot; }
  out.brAugerK = out.comp.reduce((s, c) => s + (c.augerK || 0), 0) / tot;   // K holes per muon in 2s = brAugerK (multiply by P2s)
  out.brTo1s = (out.twoE1 + out.M1) / tot;
  const rad = out.comp.reduce((s, c) => s + c.rad, 0), au = out.comp.reduce((s, c) => s + c.auger, 0);
  out.convOverRad = rad ? au / rad : NaN;
  return out;
}

// j-resolved line list: [{E, y, up:[n,l,j], lo:[n2,l2,j2], label}], energies from `levels` (point Dirac fallback)
const LL = "spdfghiklmnoqrtuvwxyz";
export const stateLabel = (n, l, j) => `${n}${LL[l]}${j === undefined ? "" : (2 * j) + "/2"}`;
export function lineList({Z, A, X, levels, twoS = null, P2s = 0, ymin = 0}) {
  const lev = (n, l, j) => levels?.[levelKey(n, l, j)] ?? diracEnergy(Z, A, n, l, j), out = [];
  for (const [k, y] of X) {
    const [n, l, n2, l2] = k.split(",").map(Number);
    for (const [j, j2, w] of fsWeights(l, l2)) if (y * w > ymin)
      out.push({E: lev(n, l, j) - lev(n2, l2, j2), y: y * w, up: [n, l, j], lo: [n2, l2, j2], group: `${n}→${n2}`, label: `${stateLabel(n, l, j)}→${stateLabel(n2, l2, j2)}`});
  }
  if (twoS) for (const c of twoS.comp) if (c.rad > 0 && P2s * c.brX > ymin)
    out.push({E: c.E, y: P2s * c.brX, up: [2, 0, 0.5], lo: [2, 1, c.j2], group: "2→2", label: `2s1/2→2p${2 * c.j2}/2`});
  return out.sort((p, q) => p.E - q.E);
}

// ---------------------------------------------------------------- observables used by the benchmark tables
export const yld = (X, n, l, n2, l2) => X.get(tkey(n, l, n2, l2)) || 0;
export function seriesSum(X, n, n2) { let s = 0; for (const [k, v] of X) { const p = k.split(",").map(Number); if (p[0] === n && p[2] === n2) s += v; } return s; }
// observable spec: {type: "K"|"series", n, n2} or {type:"trans", n,l,n2,l2} or sums
export function observable(X, spec) {
  switch (spec.type) {
    case "trans": return yld(X, spec.n, spec.l, spec.n2, spec.l2);
    case "series": return seriesSum(X, spec.n, spec.n2);
    case "sum": return spec.terms.reduce((s, t) => s + observable(X, t), 0);
    default: throw new Error("unknown observable " + spec.type);
  }
}
