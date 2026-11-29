// Atomic physics primitives for the muonic cascade: a line-by-line port of tools/python/muon_cascade.py
// (conversion coefficients, electron structure, fine-structure weights, point Dirac energies) and of
// tools/python/screening_pert.py + mudirac_levels.hybrid_levels (level energies).
// Pure functions, no DOM: used by the browser app and by the Node test/benchmark scripts.

export const C_AU = 137.035999;        // speed of light, atomic units
export const HA = 0.0272113862;        // Hartree in keV
export const AU_TIME = 2.418884326e-17; // atomic unit of time, s
export const SYM = "n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb".split(" ");
export const ZMIN = 6, ZMAX = 41;

// reduced muon mass (MeV) and Bohr 1s energy (keV), same constants as the Python reference
export const redMass = A => 105.658 / (1 + 105.658 / (A * 931.494));
export const bohr1 = (Z, A) => (Z / 137.036) ** 2 * redMass(A) / 2 * 1e3;

// ---------------------------------------------------------------- special functions
const LF = [0]; for (let i = 1; i < 400; i++) LF[i] = LF[i - 1] + Math.log(i);
const lnGammaInt = n => LF[n - 1];                    // ln Γ(n) for integer n >= 1
const fact = n => Math.exp(LF[n]);
function laguerre(k, a, x) {                          // generalized Laguerre L_k^a(x)
  if (k === 0) return 1;
  let L0 = 1, L1 = 1 + a - x;
  for (let m = 1; m < k; m++) { const L2 = ((2 * m + 1 + a - x) * L1 - (m + a) * L0) / (m + 1); L0 = L1; L1 = L2; }
  return L1;
}
function linspace(a, b, n) { const r = new Float64Array(n), h = (b - a) / (n - 1); for (let i = 0; i < n; i++) r[i] = a + i * h; return r; }
function trapz(y, h) { let s = 0; for (let i = 1; i < y.length; i++) s += y[i] + y[i - 1]; return 0.5 * h * s; }
function median(arr) { const a = Float64Array.from(arr).sort(); const m = a.length >> 1; return a.length % 2 ? a[m] : 0.5 * (a[m - 1] + a[m]); }

// hydrogenic radial function u = r R(r); Bohr radius `a` (1 in atomic units)
export function uBound(n, l, Z, r, a = 1) {
  const lnN = 0.5 * (3 * Math.log(2 * Z / (n * a)) + lnGammaInt(n - l) - Math.log(2 * n) - lnGammaInt(n + l + 1));
  const u = new Float64Array(r.length);
  for (let i = 0; i < r.length; i++) {
    const rho = 2 * Z * r[i] / (n * a);
    u[i] = r[i] * Math.exp(lnN - rho / 2 + l * Math.log(Math.max(rho, 1e-300))) * laguerre(n - l - 1, 2 * l + 1, rho);
  }
  return u;
}
// energy-normalized Coulomb continuum (Numerov), as u_cont() in the Python reference
function uCont(l, Z, eps, r) {
  const N = r.length, h = r[1] - r[0], f = new Float64Array(N), k2 = new Float64Array(N), u = new Float64Array(N);
  for (let i = 0; i < N; i++) { const rr = Math.max(r[i], 1e-12); k2[i] = 2 * eps + 2 * Z / rr - l * (l + 1) / (rr * rr); f[i] = 1 + h * h * k2[i] / 12; }
  u[1] = r[1] ** (l + 1);
  for (let i = 1; i < N - 1; i++) {
    u[i + 1] = ((12 - 10 * f[i]) * u[i] - f[i - 1] * u[i - 1]) / f[i + 1];
    if (Math.abs(u[i + 1]) > 1e200) for (let j = 0; j <= i + 1; j++) u[j] *= 1e-200;
  }
  const m0 = Math.floor(0.8 * N), vals = [];
  for (let i = m0; i < N - 1; i++) {
    const kl = Math.sqrt(Math.max(k2[i], 1e-12)), up = (u[i + 1] - u[i - 1]) / (2 * h);
    vals.push(u[i] * u[i] * kl + up * up / kl);
  }
  const norm = Math.sqrt(2 / Math.PI / median(vals));
  for (let i = 0; i < N; i++) u[i] *= norm;
  return u;
}
// E1 internal-conversion (dipole Auger) coefficient of one electron subshell
export function alphaShell(n, l, N, Zb, Zc, EkeV, BkeV = null) {
  const w = EkeV / HA, B = BkeV === null ? Zb * Zb / (2 * n * n) : BkeV / HA, eps = w - B;
  if (eps <= 0) return 0;
  const k = Math.sqrt(2 * eps), rmax = Math.max(40 * n * n / Zb, 60 / k);
  const npts = Math.trunc(Math.min(4e5, Math.max(2e4, 40 * rmax * k)));
  const r = linspace(0, rmax, npts), h = r[1] - r[0], ub = uBound(n, l, Zb, r);
  let tot = 0;
  for (const lf of [l - 1, l + 1]) {
    if (lf < 0) continue;
    const uc = uCont(lf, Zc, eps, r), y = new Float64Array(npts);
    for (let i = 1; i < npts; i++) y[i] = uc[i] * ub[i] / (r[i] * r[i]);
    const I = trapz(y, h);
    tot += Math.max(l, lf) / (2 * l + 1) * I * I;
  }
  return (N / 2) * Math.PI * C_AU ** 3 / w ** 3 * tot;
}

// ---------------------------------------------------------------- electron structure (element Z-1 around the muonic atom)
// approximate binding energies (keV) of element Z: K, L1, L23, M1, M23, M45, N1, N23, N45, O1
const BIND = {5:[0.188,.0129,.0083], 6:[0.284,.0164,.0113], 7:[0.410,.0204,.0145], 8:[0.543,.0286,.0136], 9:[0.697,.0340,.0174],
 10:[0.870,.0485,.0216], 11:[1.071,.0636,.0306,.0051], 12:[1.303,.0887,.0496,.0076], 13:[1.560,.1177,.0728,.0060,.0060],
 14:[1.839,.1495,.0995,.0080,.0080], 15:[2.146,.189,.136,.0100,.0100], 16:[2.472,.2292,.1647,.0120,.0100], 17:[2.822,.2702,.2000,.0130,.0130],
 18:[3.206,.3263,.2484,.0293,.0159], 19:[3.608,.377,.294,.034,.018,0,.004],
 20:[4.038,.438,.347,.044,.025,.005,.006],21:[4.492,.498,.401,.051,.028,.007,.006],22:[4.966,.561,.457,.059,.033,.004,.007],
 23:[5.465,.627,.516,.066,.037,.002,.007],24:[5.989,.696,.579,.074,.042,.002,.007],25:[6.539,.769,.644,.084,.048,.004,.007],
 26:[7.112,.845,.713,.093,.053,.004,.007],27:[7.709,.926,.786,.101,.060,.003,.008],28:[8.333,1.008,.861,.112,.068,.004,.008],
 29:[8.979,1.096,.943,.120,.074,.002,.008],30:[9.659,1.194,1.032,.137,.087,.010,.009],31:[10.367,1.298,1.130,.158,.106,.018,.010,.006],
 32:[11.103,1.415,1.232,.181,.126,.029,.012,.006],33:[11.867,1.527,1.341,.204,.145,.042,.015,.006],34:[12.658,1.654,1.454,.232,.164,.055,.020,.006],
 35:[13.474,1.782,1.570,.257,.186,.070,.027,.006],36:[14.326,1.921,1.700,.289,.217,.089,.024,.011],37:[15.200,2.065,1.834,.322,.243,.111,.030,.015,0,.004],
 38:[16.105,2.216,1.966,.358,.274,.134,.038,.020,0,.005],39:[17.038,2.373,2.111,.395,.305,.157,.046,.026,.003,.006],40:[17.998,2.532,2.263,.431,.338,.180,.052,.029,.003,.006],
 41:[18.986,2.698,2.413,.469,.370,.205,.058,.034,.003,.006]};
const SHELL_IDX = {"1,0":0, "2,0":1, "2,1":2, "3,0":3, "3,1":4, "3,2":5, "4,0":6, "4,1":7, "4,2":8, "5,0":9};
export function bShell(Zel, n, l) { const i = SHELL_IDX[`${n},${l}`]; const b = BIND[Zel]; return (b && i !== undefined && i < b.length) ? b[i] : 0; }

export function config(Z) {        // ground-state occupations of neutral element Z: [n, l, N]
  if (Z <= 20) {
    const occ = []; let left = Z;
    for (const [n, l, cap] of [[1,0,2],[2,0,2],[2,1,6],[3,0,2],[3,1,6],[4,0,2]]) { const k = Math.min(cap, left); left -= k; if (k) occ.push([n, l, k]); }
    return occ;
  }
  const occ = [[1,0,2],[2,0,2],[2,1,6],[3,0,2],[3,1,6]];
  const d3 = ({21:1,22:2,23:3,24:5,25:5,26:6,27:7,28:8,29:10})[Z] ?? (Z >= 30 ? 10 : 0), s4 = ({24:1,29:1})[Z] ?? 2;
  occ.push([3,2,d3], [4,0,s4]);
  if (Z >= 31) occ.push([4,1,Math.min(Z - 30, 6)]);
  if (Z >= 39) occ.push([4,2,({39:1,40:2,41:4})[Z]]);
  if (Z >= 37) occ.push([5,0,({37:1,38:2,39:2,40:2,41:1})[Z]]);
  return occ.filter(o => o[2] > 0);
}
export function slater(occ, Ze) {   // Slater effective charges: [n, l, N, Zeff]
  const grp = (n, l) => `${n},${l < 2 ? 0 : 1}`;
  return occ.map(([n, l, N]) => {
    let S = 0;
    for (const [n2, l2, N2] of occ) {
      const cnt = N2 - (n2 === n && l2 === l ? 1 : 0);
      if (grp(n, l) === grp(n2, l2)) S += (n === 1 ? 0.30 : 0.35) * cnt;
      else if (l < 2) S += (n2 === n - 1 ? 0.85 : n2 < n - 1 ? 1.0 : 0.0) * N2;
      else S += (n2 < n || (n2 === n && l2 < 2)) ? 1.0 * N2 : 0.0;
    }
    return [n, l, N, Math.max(Ze - S, 1.0)];
  });
}
const INNER = {1:0, 2:2, 3:10, 4:28, 5:36};
// conversion coefficient per occupied subshell on a log energy grid (A-independent); Emax in keV
export function alphaTables(Z, Emax, npts = 48) {
  const Ze = Z - 1, occ = slater(config(Z), Ze), out = [];
  for (const [ne, le, N, Zb] of occ) {
    const B = bShell(Ze, ne, le);
    if (B <= 0 || B >= Emax) continue;
    const lE = [], la = [];
    for (let i = 0; i < npts; i++) {
      const x = Math.log(B * 1.002) + (Math.log(Emax * 1.05) - Math.log(B * 1.002)) * i / (npts - 1);
      const a = alphaShell(ne, le, N, Zb, Math.max(Ze - INNER[ne], 1.0), Math.exp(x), B);
      lE.push(x); la.push(Math.log(Math.max(a, 1e-300)));
    }
    out.push({ne, le, N, Zb, B, lE, la});
  }
  return out;
}
function interp(x, xs, ys) {        // numpy.interp (clamped)
  if (x <= xs[0]) return ys[0];
  const n = xs.length; if (x >= xs[n - 1]) return ys[n - 1];
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (xs[m] <= x) lo = m; else hi = m; }
  return ys[lo] + (ys[hi] - ys[lo]) * (x - xs[lo]) / (xs[hi] - xs[lo]);
}
// (alpha_K, alpha_outer) at transition energy E (keV)
export function alphaInterp(tables, E) {
  let aK = 0, aO = 0; const lx = Math.log(E);
  for (const t of tables) {
    if (E <= t.B) continue;
    const a = Math.exp(interp(lx, t.lE, t.la));
    if (t.ne === 1) aK += a; else aO += a;
  }
  return [aK, aO];
}

// ---------------------------------------------------------------- fine structure and point Dirac energies
function tri(a, b, c) { return fact(Math.round(a + b - c)) * fact(Math.round(a - b + c)) * fact(Math.round(-a + b + c)) / fact(Math.round(a + b + c) + 1); }
export function sixj(a, b, c, d, e, f) {
  for (const t of [[a, b, c], [a, e, f], [d, b, f], [d, e, c]]) {
    const s = t[0] + t[1] + t[2];
    if (t[2] > t[0] + t[1] + 1e-9 || t[2] < Math.abs(t[0] - t[1]) - 1e-9 || Math.abs(s - Math.round(s)) > 1e-9) return 0;
  }
  const pre = Math.sqrt(tri(a, b, c) * tri(a, e, f) * tri(d, b, f) * tri(d, e, c));
  const lo = Math.round(Math.max(a + b + c, a + e + f, d + b + f, d + e + c)), hi = Math.round(Math.min(a + b + d + e, b + c + e + f, a + c + d + f));
  let s = 0;
  for (let k = lo; k <= hi; k++)
    s += (-1) ** k * fact(k + 1) / (fact(Math.round(k - a - b - c)) * fact(Math.round(k - a - e - f)) * fact(Math.round(k - d - b - f)) * fact(Math.round(k - d - e - c))
      * fact(Math.round(a + b + d + e - k)) * fact(Math.round(b + c + e + f - k)) * fact(Math.round(a + c + d + f - k)));
  return pre * s;
}
export const jList = l => l ? [l + 0.5, l - 0.5] : [0.5];
const FSW = new Map();
// fractions of an E1 (l -> l2) line in each (j -> j2) component for statistically populated upper j: [[j, j2, w], ...]
export function fsWeights(l, l2) {
  const key = `${l},${l2}`; if (FSW.has(key)) return FSW.get(key);
  const w = [];
  for (const j of jList(l)) for (const j2 of jList(l2)) if (Math.abs(j - j2) <= 1) w.push([j, j2, (2 * j + 1) * (2 * j2 + 1) * sixj(l, j, 0.5, j2, l2, 1) ** 2]);
  const tot = w.reduce((s, x) => s + x[2], 0); w.forEach(x => x[2] /= tot);
  FSW.set(key, w); return w;
}
// binding energy (keV, negative) of a point-nucleus Dirac level with reduced mass
export function diracEnergy(Z, A, n, l, j) {
  const mr = redMass(A), za = Z / 137.035999, k = j + 0.5;
  return (mr / Math.sqrt(1 + (za / (n - k + Math.sqrt(k * k - za * za))) ** 2) - mr) * 1e3;
}

// ---------------------------------------------------------------- electron screening and the hybrid level table
const A0_FM = 52917.72109, AMU_KEV = 931494.10242, MMU_KEV = 105658.3755, ME_KEV = 510.99895, E2_KEVFM = 1439.96448;
// first-order shift (keV, positive = less bound) of muonic (n, l) from Nel 1s electrons of effective charge Zeff
export function kScreen(n, l, Z, A, Zeff, Nel = 2) {
  const mr = MMU_KEV / (1 + MMU_KEV / (A * AMU_KEV)), aMu = A0_FM * ME_KEV / mr, beta = Zeff / A0_FM;
  const r = linspace(1e-3, 6 * n * n * aMu / Z + 50, 40000), h = r[1] - r[0], u = uBound(n, l, Z, r, aMu), y = new Float64Array(r.length);
  for (let i = 0; i < r.length; i++) y[i] = u[i] * u[i] * E2_KEVFM * (1 / r[i] - Math.exp(-2 * beta * r[i]) * (1 / r[i] + beta));
  return Nel * trapz(y, h);
}
export const levelKey = (n, l, j) => `${n},${l},${j}`;
// point Dirac (+ first-order 1s^2 screening when Nel = 2) for all levels up to nmax
export function pointLevels(Z, A, nmax = 20, Nel = 2) {
  const out = {}, Zeff = Z - 1 - 0.3125;
  for (let n = 1; n <= nmax; n++) for (let l = 0; l < n; l++) {
    const S = Nel ? kScreen(n, l, Z, A, Zeff, Nel) : 0;
    for (const j of jList(l)) out[levelKey(n, l, j)] = diracEnergy(Z, A, n, l, j) + S;
  }
  return out;
}
// complete a partial (e.g. MuDirac) table up to nmax: E = point Dirac + screening + residual, the residual's
// l-dependent part scaled as (n_ref/n)^3 from the highest computed level with the same (l, j), its constant
// part from the highest circular level (j = l + 1/2 taken). Returns {levels, extrapolated:Set}.
export function hybridLevels(md, Z, A, nmax = 20, Nel = 2) {
  const Zeff = Z - 1 - 0.3125, Scache = {};
  const S = (n, l) => Nel ? (Scache[`${n},${l}`] ??= kScreen(n, l, Z, A, Zeff, Nel)) : 0;
  const R = {}; let ntop = 0;
  for (const [k, v] of Object.entries(md)) { const [n, l, j] = k.split(",").map(Number); R[k] = v - diracEnergy(Z, A, n, l, j) - S(n, l); ntop = Math.max(ntop, n); }
  let c0 = null, lbest = -1;
  for (const k of Object.keys(R)) { const [n, l, j] = k.split(",").map(Number); if (n === ntop && (l > lbest || (l === lbest && j > lbest + 0.25))) { lbest = l; c0 = R[k]; } }
  const out = {...md}, extrap = new Set();
  for (let n = 1; n <= nmax; n++) for (let l = 0; l < n; l++) for (const j of jList(l)) {
    const key = levelKey(n, l, j); if (key in out) continue;
    let nr = 0; for (const k of Object.keys(R)) { const [n2, l2, j2] = k.split(",").map(Number); if (l2 === l && j2 === j && n2 > nr) nr = n2; }
    const res = nr ? c0 + (R[levelKey(nr, l, j)] - c0) * (nr / n) ** 3 : c0;
    out[key] = diracEnergy(Z, A, n, l, j) + S(n, l) + res; extrap.add(key);
  }
  return {levels: out, extrapolated: extrap};
}
// (n,l)->(n2,l2) energy (keV): statistically weighted mean over j components
export function transitionEnergy(Z, A, n, l, n2, l2, levels) {
  let E = 0;
  for (const [j, j2, w] of fsWeights(l, l2)) {
    const e1 = levels?.[levelKey(n, l, j)] ?? diracEnergy(Z, A, n, l, j), e2 = levels?.[levelKey(n2, l2, j2)] ?? diracEnergy(Z, A, n2, l2, j2);
    E += w * (e1 - e2);
  }
  return E;
}
