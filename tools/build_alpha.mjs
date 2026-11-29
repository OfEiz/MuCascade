// Precompute E1 conversion-coefficient tables (per electron subshell, log energy grid) for Z = 6..41 -> data/alpha/Z<Z>.json
// Emax = 1.05 x |E(1s)| of the main isotope's MuDirac table (the reference cascade_v2 uses 1.05 x max transition energy), 48 points.
import fs from "fs";
import {alphaTables, SYM, ZMIN, ZMAX, diracEnergy} from "../js/physics.js";
const MAIN = {6:12,7:14,8:16,9:19,10:20,11:23,12:24,13:27,14:28,15:31,16:32,17:35,18:40,19:39,20:40,21:45,22:48,23:51,24:52,25:55,26:56,27:59,28:58,29:63,30:64,31:69,32:74,33:75,34:80,35:79,36:84,37:85,38:88,39:89,40:90,41:93};
const dir = new URL("../data/", import.meta.url);
const index = [];
for (let Z = ZMIN; Z <= ZMAX; Z++) {
  const A = MAIN[Z], f = new URL(`levels/${SYM[Z]}${A}_1s2.json`, dir);
  const E1s = fs.existsSync(f) ? -JSON.parse(fs.readFileSync(f)).levels_keV["1,0,0.5"] : -diracEnergy(Z, A, 1, 0, 0.5);
  const Emax = 1.05 * E1s, t = Date.now(), tabs = alphaTables(Z, Emax, 48);
  const round = x => +x.toPrecision(9);
  fs.writeFileSync(new URL(`alpha/Z${Z}.json`, dir), JSON.stringify({Z, Emax, npts: 48, electrons_of: `${SYM[Z - 1]} (Z-1)`,
    shells: tabs.map(s => ({ne: s.ne, le: s.le, N: s.N, Zb: round(s.Zb), B: s.B, lE: s.lE.map(round), la: s.la.map(round)}))}));
  index.push({Z, A, Emax: +Emax.toFixed(2)});
  console.log(`Z=${Z} ${SYM[Z]}: ${tabs.length} subshells, Emax ${Emax.toFixed(1)} keV, ${Date.now() - t} ms`);
}
fs.writeFileSync(new URL("alpha/index.json", dir), JSON.stringify(index));
