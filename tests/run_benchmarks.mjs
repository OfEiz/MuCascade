// Print every benchmark (model vs measured) and the 2s-decay check; writes data/benchmark_results.json for the docs.
import fs from "fs";
import {BENCHMARKS, evaluate, runModel} from "../js/benchmarks.js";
import {PRESETS} from "../js/presets.js";
const out = {};
for (const b of BENCHMARKS) {
  const {rows, chi2, n} = await evaluate(b);
  out[b.id] = {title: b.title, status: b.status, chi2, n, rows: rows.map(({twoS, ...r}) => r)};
  console.log(`\n=== ${b.title}  [${b.status}]  χ²/N (exp. errors only) = ${chi2.toFixed(1)}/${n}`);
  for (const r of rows) console.log(`  ${(r.grp || "").padEnd(22).slice(0, 22)} ${r.label.padEnd(26)} meas ${r.meas.toPrecision(3).padStart(7)} ± ${r.err.toPrecision(2).padEnd(6)} model ${r.model.toPrecision(3).padStart(7)}${r.modelHO !== null ? ` (HO-BR ${r.modelHO.toPrecision(3)})` : ""}  m/M ${r.ratio.toFixed(2)}  pull ${r.pull.toFixed(1)}`);
}
console.log("\n=== 2s decay module");
const HO = {Sc: [21, 45], V: [23, 51], Mn: [25, 55], Co: [27, 59], Cu: [29, 63], Ga: [31, 69], As: [33, 75], Br: [35, 79], Rb: [37, 87], Nb: [41, 93]};
out.twoS = {};
for (const [el, [Z, A]] of Object.entries(HO)) {
  const c = await runModel({Z, A, params: PRESETS.metal});
  const t = c.twoS, b12 = t.comp[0].brX * 100, b32 = t.comp[1].brX * 100;
  out.twoS[el] = {Z, A, P2s: c.P2s, E12: t.comp[0].E, convOverRad: t.convOverRad, br12: b12, br32: b32, brTo1s: t.brTo1s, y12: c.P2s * t.comp[0].brX, y32: c.P2s * t.comp[1].brX};
  console.log(`  ${el}${A}: E(2s→2p1/2) ${t.comp[0].E.toFixed(2)} keV  conv/rad ${t.convOverRad.toFixed(3)}  BR→2p1/2 ${b12.toFixed(1)}%  →2p3/2 ${b32.toFixed(1)}%  →1s ${(100*t.brTo1s).toFixed(2)}%  P(2s) ${(100*c.P2s).toFixed(2)}%  Y(2s→2p1/2) ${(1e3*c.P2s*t.comp[0].brX).toFixed(2)}e-3`);
}
fs.writeFileSync(new URL("../data/benchmark_results.json", import.meta.url), JSON.stringify(out, null, 1));
