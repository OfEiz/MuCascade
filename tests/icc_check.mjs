import {alphaShell, fsWeights, kScreen} from "../js/physics.js";
let t = Date.now();
const aK = alphaShell(1,0,2,23.7,24.0,21.568), aL = alphaShell(2,0,2,19.85,22.0,21.568) + alphaShell(2,1,6,19.85,22.0,21.568), aV = alphaShell(1,0,2,21.7,22.0,15.311);
console.log(`Mn K ${aK.toFixed(3)} (3.306)  L ${aL.toFixed(3)} (0.316)  V K ${aV.toFixed(3)} (7.637)  ${Date.now()-t} ms`);
console.log("3d->2p fs", fsWeights(2,1).map(x=>x[2]*15));
console.log("kScreen Cu 6h", kScreen(6,5,29,63,29-1.3125,2));
