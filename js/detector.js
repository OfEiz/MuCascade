// Detector / experiment description shared by the design and spectrum views. Nothing here feeds back into the cascade.
import {computeTarget} from "./model.js";
import {PRESETS} from "./presets.js";
import {SYM} from "./physics.js";

export const DET = {
  stopRate: 1000,            // stopped muons per second in the whole target
  hours: 24,                 // live time
  omega: 0.01,               // solid-angle fraction Ω/4π
  effMode: "const", effConst: 1.0, effTable: null,   // intrinsic efficiency: constant or [[E_keV, eff], ...] (log-log interpolation)
  fwhm0: 0.060, fwhm1: 0.0,  // FWHM(E) = fwhm0 + fwhm1 * E   (keV; fwhm1 dimensionless)
  bkg: 0,                    // flat background, counts per keV over the live time
  escOn: false, escFrac: 0.05,
  // Au K x-ray escape lines: energy (keV), relative intensity (fixed ratios inside one parent), K edge
  escLines: [{name: "Au Kα1", E: 68.804, rel: 1.0}, {name: "Au Kα2", E: 66.990, rel: 0.59}, {name: "Au Kβ1", E: 77.984, rel: 0.22}, {name: "Au Kβ2", E: 80.150, rel: 0.08}],
  escEdge: 80.725,
  mainFrac: 1.0,             // fraction of stops in the main target
  components: [],            // extra target components [{Z, A, preset, frac}]
};
export function eff(E, d = DET) {
  if (d.effMode !== "table" || !d.effTable?.length) return d.effConst;
  const t = d.effTable; if (E <= t[0][0]) return t[0][1]; if (E >= t[t.length - 1][0]) return t[t.length - 1][1];
  let i = 1; while (t[i][0] < E) i++;
  const [x0, y0] = t[i - 1], [x1, y1] = t[i];
  if (y0 > 0 && y1 > 0) return Math.exp(Math.log(y0) + (Math.log(y1) - Math.log(y0)) * (Math.log(E) - Math.log(x0)) / (Math.log(x1) - Math.log(x0)));
  return y0 + (y1 - y0) * (E - x0) / (x1 - x0);
}
export const fwhm = (E, d = DET) => Math.max(d.fwhm0 + d.fwhm1 * E, 1e-4);
export const totalStops = (d = DET) => d.stopRate * d.hours * 3600;

/** All lines of all components with expected counts. Returns [{E, y, counts, label, comp, kind: "line"|"escape", parent?}] */
export async function allLines(state, d = DET) {
  const comps = [{label: `${SYM[state.Z]}-${state.A}`, model: state.model, frac: d.mainFrac}];
  for (const c of d.components) {
    const params = PRESETS[c.preset] || PRESETS.metal;
    comps.push({label: `${SYM[c.Z]}-${c.A}`, model: await computeTarget({Z: c.Z, A: c.A, params}), frac: c.frac});
  }
  const N = totalStops(d), out = [];
  for (const c of comps) for (const ln of c.model.lines) {
    const y = ln.y * c.frac, counts = y * N * d.omega * eff(ln.E, d);
    out.push({...ln, y, counts, comp: c.label, kind: "line"});
    if (d.escOn && ln.E > d.escEdge) {
      const relSum = d.escLines.reduce((s, x) => s + x.rel, 0);
      for (const e of d.escLines) out.push({E: ln.E - e.E, y: y * d.escFrac * e.rel / relSum, counts: counts * d.escFrac * e.rel / relSum,
        label: `${ln.label} − ${e.name} esc.`, group: ln.group, comp: c.label, kind: "escape", parent: ln});
    }
  }
  return out.sort((a, b) => a.E - b.E);
}
// fraction of a Gaussian line (centre E0, FWHM w) inside [a, b]
export function gaussFrac(E0, w, a, b) { const s = w / 2.354820045; return 0.5 * (erf((b - E0) / (Math.SQRT2 * s)) - erf((a - E0) / (Math.SQRT2 * s))); }
export function erf(x) {      // Abramowitz-Stegun 7.1.26 refined with one Newton-free correction; |err| < 1.5e-7
  const t = 1 / (1 + 0.3275911 * Math.abs(x)), y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return x >= 0 ? y : -y;
}
