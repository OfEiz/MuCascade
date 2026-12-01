// Benchmark data sets and their evaluation with the cascade model. Shared by the web page and tests/run_benchmarks.mjs.
// status: "calibration" = the data were used to set the parameters; "prediction" = no parameter was adjusted to them;
//         "consistency" = the parameters come from the same authors' fit to these data with their own code.
import {cascadeV2, cascadeIso, twoSDecay, tkey, seriesSum} from "./cascade.js";
import {PRESETS, KIRCH_RESERVOIR} from "./presets.js";
import {arad, tables, levelsFor} from "./data.js";

// ---- observable helpers
export const T = (n, l, n2, l2) => ({t: "T", n, l, n2, l2});          // one (n,l)->(n2,l2) transition
export const S = (n, n2) => ({t: "S", n, n2});                       // all n -> n2
export const SUM = (...terms) => ({t: "sum", terms});
export const TWOS = j2 => ({t: "2s", j2});                           // 2s1/2 -> 2p_j2 x-ray yield
export function evalObs(o, ctx) {
  switch (o.t) {
    case "T": return ctx.X.get(tkey(o.n, o.l, o.n2, o.l2)) || 0;
    case "S": return seriesSum(ctx.X, o.n, o.n2);
    case "sum": return o.terms.reduce((s, x) => s + evalObs(x, ctx), 0);
    case "2s": return ctx.P2s * ctx.twoS.comp.find(c => c.j2 === o.j2).brX;
  }
}
export function obsLabel(o) {
  const L = "spdfghiklmnoq";
  switch (o.t) {
    case "T": return `${o.n}${L[o.l]}→${o.n2}${L[o.l2]}`;
    case "S": return `${o.n}→${o.n2}`;
    case "sum": return o.terms.map(obsLabel).join(" + ");
    case "2s": return `2s→2p${o.j2 === 0.5 ? "1/2" : "3/2"}`;
  }
}

// ---- data
const KS = (o, scale = 1) => Object.entries(o).map(([n, [m, e]]) => ({n: +n, m: m * scale, e: e * scale}));
const FE = {
  K: {2:[71.61,1.65],3:[8.17,.25],4:[2.82,.12],5:[1.75,.12],6:[2.24,.11],7:[2.10,.08],8:[1.54,.07],9:[2.03,.09],10:[1.44,.07],11:[1.37,.07],12:[1.38,.07],13:[.58,.06],14:[.64,.06],15:[.40,.06],16:[.21,.06],17:[.21,.06],18:[.26,.06],19:[.27,.06],20:[.27,.06]},
  NS2P: {3:[1.22,.30],4:[.62,.12],5:[.34,.08]},
  NP2S: {3:[1.21,.10],4:[.46,.06],5:[.36,.04],6:[.43,.04],7:[.34,.04],8:[.29,.04],9:[.42,.03],10:[.17,.03],11:[.33,.03],13:[.18,.03],14:[.16,.03],15:[.08,.03],16:[.07,.03],17:[.05,.03],18:[.09,.03]},
  ND2P: {3:[44.05,1.28],4:[6.79,.26],5:[3.03,.14]},
  NDS2P: {6:[2.99,.12],7:[2.65,.09],8:[1.30,.05],12:[.47,.05],15:[.33,.05],16:[.26,.05],18:[.21,.05]},
  M: {4:[33.21,1.17],5:[7.80,.46],6:[4.57,.37],7:[2.55,.20],8:[1.19,.10],9:[1.93,.19],10:[1.07,.17],11:[.68,.13],12:[.34,.06],13:[.23,.15]},
  N: {5:[25.66,1.75],6:[5.63,.85],7:[2.63,.14],8:[1.54,.43],9:[.90,.22],10:[.82,.13],11:[.24,.10],12:[.26,.10],13:[.15,.03]},
  O: {6:[9.9,5.0],7:[2.62,.28],8:[.73,.06],9:[1.14,.16],10:[.48,.06],11:[.45,.09],12:[.41,.06],13:[.24,.08]},
};
function feItems() {
  const it = [];
  for (const {n, m, e} of KS(FE.K)) it.push({obs: T(n, 1, 1, 0), m, e, grp: "Lyman np→1s"});
  for (const {n, m, e} of KS(FE.NS2P)) it.push({obs: T(n, 0, 2, 1), m, e, grp: "ns→2p"});
  for (const {n, m, e} of KS(FE.NP2S)) it.push({obs: T(n, 1, 2, 0), m, e, grp: "np→2s"});
  for (const {n, m, e} of KS(FE.ND2P)) it.push({obs: T(n, 2, 2, 1), m, e, grp: "nd→2p"});
  for (const {n, m, e} of KS(FE.NDS2P)) it.push({obs: SUM(T(n, 2, 2, 1), T(n, 0, 2, 1)), m, e, grp: "nd+ns→2p"});
  for (const [g, n2] of [["M", 3], ["N", 4], ["O", 5]]) for (const {n, m, e} of KS(FE[g])) it.push({obs: S(n, n2), m, e, grp: `${g} series n→${n2}`});
  return it;
}
// Hartmann et al., Z. Phys. A 305, 189 (1982), Tables 3 and 4 (per 100 stopped muons)
const MG = {K: {2:[79.58,.65],3:[7.79,.27],4:[5.30,.25],5:[3.73,.19],6:[2.12,.14],7:[.86,.05],8:[.29,.03],9:[.09,.03],10:[.09,.03],11:[.055,.016],12:[.038,.013],13:[.021,.012]},
  L: {3:[62.50,1.87],4:[10.42,1.30],5:[4.26,.36],6:[1.16,.30],7:[.30,.07],8:[.17,.06]}, M: {4:[36.03,5.62],5:[4.90,.40],6:[1.81,.30],7:[.47,.12],8:[.10,.06]}};
const AL = {K: {2:[79.65,.60],3:[7.43,.29],4:[4.72,.20],5:[3.89,.17],6:[2.35,.11],7:[1.13,.08],8:[.37,.08],9:[.18,.08],10:[.12,.08],11:[.08,.08]},
  L: {3:[62.50,1.80],4:[9.70,1.90],5:[4.23,.32],6:[1.44,.19],7:[.65,.07],8:[.21,.06],9:[.21,.15]}, M: {4:[33.50,5.30],5:[6.07,.70],6:[1.98,.51],7:[.55,.03],8:[.12,.04]}};
function klmItems(D) {
  const it = [];
  for (const {n, m, e} of KS(D.K)) it.push({obs: T(n, 1, 1, 0), m, e, grp: "Lyman np→1s"});
  for (const {n, m, e} of KS(D.L)) it.push({obs: S(n, 2), m, e, grp: "Balmer n→2"});
  for (const {n, m, e} of KS(D.M)) it.push({obs: S(n, 3), m, e, grp: "M series n→3"});
  return it;
}
// Vogel, PRA 22, 1600 (1980), Tables I, IV, V, VI: experimental columns only (Mg and Al there come from an unpublished
// conference contribution and duplicate Hartmann 1982, so they are not repeated). Na, S and Cl were normalised by the
// experimenters to 100 % of the measured Lyman lines; P is absolute per 100 stopped muons.
const VOGEL = {
  Na: {K: {2:[79.2,1.0],3:[8.52,.17],4:[5.74,.14],5:[3.74,.11],6:[1.61,.08],7:[.66,.06],8:[.17,.06]}},
  P:  {K: {2:[75.2,1.9],3:[7.25,.19],4:[4.04,.11],5:[3.85,.11],6:[2.74,.08],7:[1.49,.05],8:[.44,.05]},
       L: {3:[54.5,3.3],4:[10.81,.31],5:[4.67,.23],6:[2.62,.10],7:[1.20,.06],8:[.30,.05]}},
  S:  {K: {2:[80.7,1.0],3:[6.86,.20],4:[3.31,.16],5:[3.31,.16],6:[2.58,.16],7:[1.45,.12],8:[.62,.06],9:[.33,.06],10:[.30,.07]}, Khi: [11, .50, .07]},
  Cl: {K: {2:[85.8,1.0],3:[6.27,.26],4:[2.66,.17],5:[2.40,.17],6:[1.97,.17],7:[.86,.17]},
       L: {3:[67.6,1.7],4:[10.1,1.5],5:[5.13,.74],6:[1.76,.27],7:[.61,.14]}},
};
const lymanSum = (ns, nhi) => SUM(...ns.map(n => T(n, 1, 1, 0)), ...(nhi ? Array.from({length: 21 - nhi}, (_, i) => T(nhi + i, 1, 1, 0)) : []));
function vogelItems(D, norm) {
  const ns = Object.keys(D.K).map(Number), den = norm ? lymanSum(ns, D.Khi?.[0]) : null, it = [];
  const add = (obs, m, e, grp, label) => it.push(norm ? {obs, den, m, e, grp, label: `${label} (per 100 measured Lyman)`} : {obs, m, e, grp});
  for (const {n, m, e} of KS(D.K)) add(T(n, 1, 1, 0), m, e, "Lyman np→1s", `${n}p→1s`);
  if (D.Khi) add(lymanSum([], D.Khi[0]), D.Khi[1], D.Khi[2], "Lyman np→1s", `Σ n≥${D.Khi[0]} p→1s`);
  for (const {n, m, e} of KS(D.L || {})) add(S(n, 2), m, e, "Balmer n→2", `${n}→2`);
  return it;
}
const vogelRef = (src, tab) => `Data: ${src}; tabulated in Vogel, PRA 22, 1600 (1980), Table ${tab}`;
// Knight et al., PRA 27, 2936 (1983): ratios to Kα, x 10^3
const KA = T(2, 1, 1, 0);
const kn = (n, m, e) => ({obs: T(n, 1, 1, 0), den: KA, m, e, grp: "Lyman / Kα"});
const ln = (n, m, e) => ({obs: S(n, 2), den: KA, m, e, grp: "Balmer / Kα"});
// Kirch et al., PRA 59, 3375 (1999): absolute yields per muon (rows unambiguous in all columns)
const KIRCH = {
  N2: {"6,5":[.621,.056],"7,5":[.090,.012],"5,4":[.708,.035],"6,4":[.069,.010],"7,4":[.038,.007],"4,3":[.766,.025],"5,3":[.044,.008],"6,3":[.019,.006],"7,3":[.020,.006],"8,3":[.009,.004],
       "3,2":[.834,.009],"4,2":[.037,.001],"5,2":[.012,.001],"6,2":[.003,.002],"2,1":[.927,.008],"3,1":[.027,.007],"4,1":[.012,.001],"5,1":[.006,.001]},
  O2: {"6,5":[.654,.050],"7,5":[.080,.011],"5,4":[.661,.033],"6,4":[.079,.009],"7,4":[.050,.007],"4,3":[.740,.025],"5,3":[.044,.007],"6,3":[.024,.007],"7,3":[.024,.007],"8,3":[.008,.005],
       "3,2":[.801,.024],"4,2":[.029,.021],"5,2":[.017,.002],"6,2":[.012,.003],"2,1":[.888,.010],"3,1":[.040,.007],"4,1":[.022,.003],"5,1":[.011,.002]},
  Ne: {"6,5":[.689,.044],"7,5":[.044,.008],"5,4":[.775,.030],"6,4":[.042,.004],"7,4":[.022,.006],"4,3":[.820,.030],"5,3":[.031,.007],"6,3":[.019,.005],"7,3":[.011,.003],"8,3":[.003,.002],
       "3,2":[.872,.013],"4,2":[.028,.005],"5,2":[.010,.004],"6,2":[.011,.004],"2,1":[.938,.004],"3,1":[.024,.003],"4,1":[.007,.002],"5,1":[.008,.001]},
  CH4: {"5,4":[.501,.011],"6,4":[.070,.005],"4,3":[.571,.007],"5,3":[.066,.003],"6,3":[.042,.002],"7,3":[.033,.002],"3,2":[.665,.008],"4,2":[.065,.002],"5,2":[.029,.002],
        "6,2":[.026,.002],"2,1":[.842,.003],"3,1":[.061,.002],"4,1":[.020,.002],"5,1":[.012,.001]},
};
const kirchItems = D => Object.entries(D).map(([k, [m, e]]) => { const [n, n2] = k.split(",").map(Number); return {obs: n2 === 1 ? T(n, 1, 1, 0) : S(n, n2), m, e, grp: `n→${n2}`}; });

export const BENCHMARKS = [
  {id: "fe76", title: "Muonic Fe, metal — 72 absolute intensities", ref: "Hartmann et al., PRL 37, 331 (1976)", Z: 26, A: 56, preset: "metal", status: "calibration",
   unit: "per 100 μ", scale: 100, items: feItems(), note: "The metal parameters were fitted to exactly these data (χ²/ndf = 134/70 with a 10 % model-error floor)."},
  {id: "mg82", title: "Muonic Mg, metal — Lyman, Balmer, M series", ref: "Hartmann et al., Z. Phys. A 305, 189 (1982), Table 3", Z: 12, A: 24, preset: "metal", status: "prediction",
   unit: "per 100 μ", scale: 100, items: klmItems(MG), note: "Contaminant lines (C, N, O, Al) were subtracted by the authors. Balmer n = 9 (0.43 ± 0.16) omitted: flagged by the authors."},
  {id: "al82", title: "Muonic Al, metal — Lyman, Balmer, M series", ref: "Hartmann et al., Z. Phys. A 305, 189 (1982), Table 4", Z: 13, A: 27, preset: "metal", status: "prediction",
   unit: "per 100 μ", scale: 100, items: klmItems(AL), note: "Al M-series 4→3 carries a 15 % target-absorption uncertainty."},
  {id: "na79", title: "Muonic Na, metal — Lyman series (normalised)", ref: vogelRef("Kaeser et al., Helv. Phys. Acta 52, 304 (1979)", "I"), Z: 11, A: 23, preset: "metal", status: "prediction",
   unit: "per 100 Lyman", scale: 100, items: vogelItems(VOGEL.Na, true), note: "Normalised by the experimenters to 100 % of the measured Lyman lines; the model is normalised the same way."},
  {id: "p79", title: "Muonic P, red phosphorus — Lyman and Balmer", ref: vogelRef("Kaeser, Dubler et al., Helv. Phys. Acta 52, 238 (1979)", "IV"), Z: 15, A: 31, preset: "insulator", status: "prediction",
   unit: "per 100 μ", scale: 100, items: vogelItems(VOGEL.P, false), note: "Absolute. Vogel enlarged the errors of the n = 7 and 8 lines; those enlarged values are shown."},
  {id: "s80", title: "Muonic S in Na₂S — Lyman series (normalised)", ref: vogelRef("L. Schellenberg, private communication (unpublished measurement)", "V"), Z: 16, A: 32, preset: "insulator", status: "prediction",
   unit: "per 100 Lyman", scale: 100, items: vogelItems(VOGEL.S, true), note: "Only published through Vogel's table. Normalised to 100 % of the measured Lyman lines, n ≥ 11 lumped."},
  {id: "cl77", title: "Muonic Cl in CaCl₂ — Lyman and Balmer (normalised)", ref: vogelRef("Mausner et al., PRA 15, 479 (1977)", "VI"), Z: 17, A: 35, preset: "insulator", status: "prediction",
   unit: "per 100 Lyman", scale: 100, items: vogelItems(VOGEL.Cl, true), note: "Normalised to 100 % of the measured Lyman lines; Balmer derived by Vogel with Lα = Kα / Σ(1 + L_i/Lα)."},
  {id: "ka_solid", title: "2p→1s yield per muon — solids and gases", ref: "Measday, Phys. Rep. 354, 243 (2001), Table 3.6; solids: Giffon et al., PRC 24, 241 (1981); gases: Hauser et al., NIM A 411, 389 (1998)",
   status: "prediction", unit: "per 100 μ", scale: 100, perItem: true,
   note: "B (Z = 5) is outside the site's range. N solid is melamine C₃H₆N₆; the O solid compound is not given in the review. Gas rows use Kirch's reservoir parameters, which were fitted to data from the same PSI group (Kirch's own Kα values coincide).",
   items: [
     ...[[6, 12, 68.4, .7, "C"], [7, 14, 57.8, 1.0, "N (melamine)"], [8, 16, 57.3, .5, "O (solid compound)"]].map(([Z, A, m, e, lab]) => ({Z, A, preset: "insulator", obs: T(2, 1, 1, 0), m, e, grp: "solid, insulator preset", label: `${lab} 2p→1s`})),
     ...[[22, 48, 75.0, 1.0, "Ti"], [26, 56, 71.6, .7, "Fe"], [29, 63, 78.0, 1.0, "Cu"], [41, 93, 84.7, .9, "Nb"]].map(([Z, A, m, e, lab]) => ({Z, A, preset: "metal", obs: T(2, 1, 1, 0), m, e, grp: "solid, metal preset", label: `${lab} 2p→1s`, status: Z === 26 ? "calibration" : "prediction"})),
     ...[[7, 14, 92.7, .8, "N₂", "N2"], [8, 16, 88.8, 1.0, "O₂", "O2"], [10, 20, 93.8, 1.0, "Ne", "Ne"]].map(([Z, A, m, e, lab, k]) => ({Z, A, params: {model: "iso", ne0: KIRCH_RESERVOIR[k][0], statAlpha: KIRCH_RESERVOIR[k][1], n0: 16}, obs: T(2, 1, 1, 0), m, e, grp: "gas, isolated reservoir", label: `${lab} gas 2p→1s`, status: "consistency"})),
   ]},
  {id: "ratios", title: "(3p→2s) / (3d→2p) and related low-l ratios", ref: "Hartmann et al. 1976 (Fe), 1982 (Mg)", status: "mixed", unit: "ratio", scale: 1, perItem: true,
   items: [
     {Z: 26, A: 56, preset: "metal", status: "calibration", obs: T(3, 1, 2, 0), den: T(3, 2, 2, 1), m: 0.0275, e: 0.0026, grp: "Fe metal (Hartmann 1976)", label: "Fe 3p→2s / 3d→2p"},
     {Z: 12, A: 24, preset: "metal", status: "prediction", obs: T(3, 1, 2, 0), den: SUM(T(3, 2, 2, 1), T(3, 0, 2, 1)), m: 1.74 / 60.76, e: 0.60 / 60.76, grp: "Mg metal (Hartmann 1982, Table 3 note a)", label: "Mg 3p→2s / 3→2p"},
   ]},
  {id: "ar83", title: "Liquid Ar (1.40 g/cm³) — Lyman and Balmer ratios to Kα", ref: "Knight et al., PRA 27, 2936 (1983), Table I", Z: 18, A: 40, preset: "insulator", status: "prediction",
   unit: "× 10⁻³ of Kα", scale: 1000, items: [kn(3, 73.7, 1.5), kn(4, 26.4, 1.1), kn(5, 22.6, 1.0), kn(6, 15.0, 1.0), kn(7, 11.1, 1.0), kn(8, 4.6, 1.0),
     ln(3, 722, 30), ln(4, 101, 5), ln(5, 32.7, 2.0), ln(6, 19.6, 2.0), ln(7, 7.0, 0.7)], note: "Kε/Kα and Kζ/Kα may carry unaccounted background (authors)."},
  {id: "n283", title: "Liquid N₂ (0.81 g/cm³) — Lyman ratios to Kα", ref: "Knight et al., PRA 27, 2936 (1983), Table III", Z: 7, A: 14, preset: "insulator", status: "prediction",
   unit: "× 10⁻³ of Kα", scale: 1000, items: [kn(3, 202, 5), kn(4, 109, 5), kn(5, 38, 3)], note: "Molecular liquid; the authors needed a lower initial α than for the gas."},
  ...Object.entries(KIRCH).map(([mol, D]) => ({id: `kirch_${mol}`, title: `Isolated ${mol} gas — absolute yields`, ref: "Kirch et al., PRA 59, 3375 (1999), Tables I–II",
    Z: {N2: 7, O2: 8, Ne: 10, CH4: 6}[mol], A: {N2: 14, O2: 16, Ne: 20, CH4: 12}[mol], status: "consistency", unit: "per μ", scale: 1, items: kirchItems(D),
    params: {model: "iso", ne0: KIRCH_RESERVOIR[mol][0], statAlpha: KIRCH_RESERVOIR[mol][1], n0: 16},
    note: `Reservoir model with Kirch's own (n_e, α) = (${KIRCH_RESERVOIR[mol].join(", ")}) at n₀ = 16; tests our re-implementation, not a prediction.`})),
  {id: "kn_gas", title: "Gaseous N₂, O₂ (Knight 1983) — Lyman ratios vs pressure", ref: "Knight et al., PRA 27, 2936 (1983), Tables III–IV", status: "prediction", unit: "× 10⁻³ of Kα", scale: 1000, perItem: true,
   note: "Model: Kirch's isolated-molecule reservoir (no refilling) = the zero-density limit. The measured pressure dependence is outside the model.",
   items: [
     ...[[3, 47.9, 1.3], [4, 27.1, 6.0], [5, 19.1, 6.0]].map(([n, m, e]) => ({Z: 7, A: 14, params: {model: "iso", ne0: 4.7, statAlpha: 0.040, n0: 16}, status: "prediction", obs: T(n, 1, 1, 0), den: KA, m, e, grp: "N₂ 0.77 atm"})),
     ...[[3, 64.2, 3.6], [4, 33.2, 5.4], [5, 19.3, 5.8], [6, 16.2, 6.4]].map(([n, m, e]) => ({Z: 7, A: 14, params: {model: "iso", ne0: 4.7, statAlpha: 0.040, n0: 16}, status: "prediction", obs: T(n, 1, 1, 0), den: KA, m, e, grp: "N₂ 5 atm"})),
     ...[[3, 101.7, 3.0], [4, 51.8, 3.1], [5, 27.2, 2.8], [6, 16.5, 5.0]].map(([n, m, e]) => ({Z: 7, A: 14, params: {model: "iso", ne0: 4.7, statAlpha: 0.040, n0: 16}, status: "prediction", obs: T(n, 1, 1, 0), den: KA, m, e, grp: "N₂ 20 atm"})),
     ...[[3, 83.2, 10.2], [4, 40.7, 2.2], [5, 26.8, 2.0], [6, 26.1, 2.7]].map(([n, m, e]) => ({Z: 8, A: 16, params: {model: "iso", ne0: 6.2, statAlpha: 0.065, n0: 16}, status: "prediction", obs: T(n, 1, 1, 0), den: KA, m, e, grp: "O₂ 20 atm"})),
   ]},
  {id: "nb73", title: "Muonic Nb — high-n lines relative to 2s→2p₁/₂", ref: "Povel et al., Nucl. Phys. A217, 573 (1973)", Z: 41, A: 93, preset: "metal", status: "prediction",
   unit: "ratio", scale: 1, twoS: true,
   items: [[5, 4, 31.57], [6, 4, 5.02], [8, 5, 1.45], [9, 5, 1.48], [10, 5, 0.79], [11, 5, 0.51], [12, 5, 0.14], [13, 5, 0.22]].map(([n, n2, m]) =>
     ({obs: S(n, n2), den: TWOS(0.5), m, e: 0.15 * m, grp: "n→n′ / 2s→2p1/2"})),
   note: "Uncertainties not transcribed; ±15 % assumed. The denominator uses this site's 2s-decay module."},
  {id: "zn80", title: "Muonic Zn and As — lines near 2s→2p", ref: "Abela et al., PLB 94, 331 (1980); Effenberger et al., Z. Phys. A 309, 77 (1982)", status: "prediction", unit: "ratio", scale: 1, perItem: true, twoS: true,
   note: "Approximate values read from the published spectra; ±15 % assumed.",
   items: [
     {Z: 30, A: 64, preset: "metal", obs: TWOS(1.5), den: S(6, 5), m: 0.094, e: 0.014, grp: "Zn / 6→5", label: "2s→2p3/2 / 6→5"},
     {Z: 30, A: 64, preset: "metal", obs: S(9, 6), den: S(6, 5), m: 0.12, e: 0.018, grp: "Zn / 6→5", label: "9→6 / 6→5"},
     {Z: 30, A: 64, preset: "metal", obs: S(7, 5), den: S(6, 5), m: 0.43, e: 0.065, grp: "Zn / 6→5", label: "7→5 / 6→5"},
     {Z: 30, A: 64, preset: "metal", obs: SUM(TWOS(0.5), S(10, 6)), den: S(6, 5), m: 0.13, e: 0.020, grp: "Zn / 6→5", label: "(2s→2p1/2 + 10→6) / 6→5"},
     {Z: 33, A: 75, preset: "metal", obs: S(10, 6), den: TWOS(1.5), m: 0.64, e: 0.10, grp: "As", label: "10→6 / 2s→2p3/2"},
   ]},
];

// ---- evaluation
const runCache = new Map();
export async function runModel({Z, A, params, levelSource = "mudirac"}) {
  const key = JSON.stringify({Z, A, params, levelSource});
  if (runCache.has(key)) return runCache.get(key);
  const [ar, tab, lev] = await Promise.all([arad(), tables(Z), levelsFor({Z, A, source: levelSource})]);
  const p = params;
  const r = p.model === "iso"
    ? cascadeIso({Z, A, levels: lev.levels, arad: ar, tables: tab, ne0: p.ne0, alpha: p.statAlpha ?? 0, n0: p.n0 ?? 16, flat: !!p.flat})
    : cascadeV2({Z, A, levels: lev.levels, arad: ar, tables: tab, a: p.a, b: p.b, fK: p.fK, fO: p.fO, n0: p.n0, statAlpha: p.statAlpha});
  const twoS = twoSDecay({Z, A, levels: lev.levels, tables: tab, fK: p.model === "iso" ? 1 : p.fK, fO: p.model === "iso" ? 0 : p.fO});
  const ctx = {X: r.X, P2s: r.P2s, twoS, levels: lev, result: r};
  runCache.set(key, ctx); return ctx;
}
export const paramsOf = (b, it = {}) => it.params || b.params || PRESETS[it.preset || b.preset];
/** Evaluate one benchmark: returns rows {label, grp, meas, err, model, modelHO?, ratio, pull, status} and chi2 summary */
export async function evaluate(b, {levelSource = "mudirac", floor = 0, override = null} = {}) {
  const rows = [];
  for (const it of b.items) {
    const Z = it.Z ?? b.Z, A = it.A ?? b.A, base = paramsOf(b, it);
    const params = override && base.model !== "iso" && override.model !== "iso" ? override : base;
    const ctx = await runModel({Z, A, params, levelSource});
    const num = evalObs(it.obs, ctx), den = it.den ? evalObs(it.den, ctx) : 1;
    const model = (it.den ? num / den : num) * b.scale;
    const modelHO = null;
    const sig = Math.hypot(it.e, floor * it.m);
    rows.push({label: it.label || (it.den ? `${obsLabel(it.obs)} / ${obsLabel(it.den)}` : obsLabel(it.obs)), grp: it.grp, meas: it.m, err: it.e, model, modelHO,
      ratio: it.m / model, pull: (it.m - model) / sig, status: it.status || b.status, Z, A, P2s: ctx.P2s, twoS: ctx.twoS, params});
  }
  const chi2 = rows.reduce((s, r) => s + r.pull ** 2, 0);
  return {rows, chi2, n: rows.length};
}
