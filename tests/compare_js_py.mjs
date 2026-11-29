// JS engine against the Python reference (same levels, same alpha grid) -> should agree to rounding.
import fs from "fs";
import {alphaTables, hybridLevels} from "../js/physics.js";
import {prepareArad, cascadeV2} from "../js/cascade.js";
const ref = JSON.parse(fs.readFileSync(new URL("./py_reference.json", import.meta.url)));
const P = JSON.parse(fs.readFileSync(new URL("../tools/python/fit_fe_v2.json", import.meta.url)))["mudirac + hybrid"];
const arad = prepareArad(JSON.parse(fs.readFileSync(new URL("../data/arad.json", import.meta.url))).rates);
let worst = 0;
for (const [el, Z, A] of [["Fe", 26, 56], ["Cu", 29, 63], ["O", 8, 16]]) {
  const r = ref[el];
  const raw = JSON.parse(fs.readFileSync(new URL(`../tools/python/levels_${el}${A}_1s2.json`, import.meta.url)));
  const md = Object.fromEntries(Object.entries(raw).filter(([k]) => +k.split(",")[0] <= 7));
  const {levels} = hybridLevels(md, Z, A, 20, 2);
  let dl = 0; for (const k in r.levels) dl = Math.max(dl, Math.abs(levels[k] - r.levels[k]));
  const t0 = Date.now(), tables = alphaTables(Z, r.Emax), t1 = Date.now();
  const res = cascadeV2({Z, A, levels, arad, tables, a: P.a, b: P.b, fK: P.fK, fO: P.fO}), t2 = Date.now();
  let dx = 0; for (const k in r.X) if (r.X[k] > 1e-5) dx = Math.max(dx, Math.abs(res.X.get(k) / r.X[k] - 1));
  worst = Math.max(worst, dx);
  console.log(`${el}: max |level diff| ${(dl*1e3).toFixed(3)} eV; P2s JS ${(100*res.P2s).toFixed(4)}% vs Py ${(100*r.P2s).toFixed(4)}%; max rel. yield diff (y>1e-5) ${dx.toExponential(2)}; tables ${t1-t0} ms, cascade ${t2-t1} ms`);
}
process.exit(worst < 1e-4 ? 0 : 1);
