// Data access (browser: fetch relative to the site root; Node: fs) and target set-up.
import {SYM, ZMIN, ZMAX, alphaTables, hybridLevels, pointLevels, bohr1} from "./physics.js";
import {prepareArad} from "./cascade.js";

const isNode = typeof window === "undefined";
const ROOT = new URL("../", import.meta.url);
const cache = new Map();
export async function loadJSON(rel) {
  if (cache.has(rel)) return cache.get(rel);
  let p;
  if (isNode) { const fs = await import("fs"); p = Promise.resolve(JSON.parse(fs.readFileSync(new URL(rel, ROOT)))); }
  else p = fetch(new URL(rel, ROOT)).then(r => { if (!r.ok) throw new Error(`${rel}: HTTP ${r.status}`); return r.json(); });
  cache.set(rel, p); p.catch(() => cache.delete(rel)); return p;
}
export async function exists(rel) { try { await loadJSON(rel); return true; } catch { return false; } }

let ARAD = null;
export async function arad() { return ARAD ??= prepareArad((await loadJSON("data/arad.json")).rates); }
export const MAIN_A = {6:12,7:14,8:16,9:19,10:20,11:23,12:24,13:27,14:28,15:31,16:32,17:35,18:40,19:39,20:40,21:45,22:48,23:51,24:52,25:55,26:56,27:59,28:58,29:63,30:64,31:69,32:74,33:75,34:80,35:79,36:84,37:85,38:88,39:89,40:90,41:93};

// conversion tables for element Z (precomputed; computed on the fly if missing)
export async function tables(Z) {
  if (Z < ZMIN || Z > ZMAX) throw new Error(`Z = ${Z}: electron binding energies are tabulated for Z = ${ZMIN}-${ZMAX} only`);
  try { return (await loadJSON(`data/alpha/Z${Z}.json`)).shells; }
  catch { return alphaTables(Z, 1.05 * bohr1(Z, MAIN_A[Z])); }
}
export async function levelIndex() { try { return await loadJSON("data/levels/index.json"); } catch { return []; } }

// raw MuDirac table -> {md (n <= nmax_computed), meta}
export async function mudiracTable(Z, A, electrons = "1s2") {
  const d = await loadJSON(`data/levels/${SYM[Z]}${A}_${electrons || "bare"}.json`);
  const md = Object.fromEntries(Object.entries(d.levels_keV).filter(([k]) => +k.split(",")[0] <= d.nmax_computed));
  return {md, meta: d};
}

/** Level table for a target.
 *  source: "mudirac" (precomputed table + hybrid above n = 7), "point-screened" (point Dirac + 1s^2 screening),
 *          "point-bare" (point Dirac), "user" (userLevels {key: E_keV}, completed by the hybrid rule).
 *  Returns {levels, extrapolated:Set, note} */
export async function levelsFor({Z, A, source = "mudirac", userLevels = null, Nel = 2}) {
  if (source === "point-bare") return {levels: pointLevels(Z, A, 20, 0), extrapolated: new Set(), note: "point-nucleus Dirac, no screening"};
  if (source === "point-screened") return {levels: pointLevels(Z, A, 20, 2), extrapolated: new Set(), note: "point-nucleus Dirac + first-order 1s² screening"};
  if (source === "user") {
    if (!userLevels || !Object.keys(userLevels).length) throw new Error("no user level table loaded");
    const h = hybridLevels(userLevels, Z, A, 20, Nel);
    return {...h, note: `user table (${Object.keys(userLevels).length} levels), hybrid completion above`};
  }
  try {
    const {md, meta} = await mudiracTable(Z, A);
    const h = hybridLevels(md, Z, A, 20, 2);
    return {...h, note: `MuDirac ${SYM[Z]}-${A}, ${meta.electrons} electrons, n ≤ ${meta.nmax_computed} (${Object.keys(md).length} states); hybrid above`};
  } catch {
    return {levels: pointLevels(Z, A, 20, 2), extrapolated: new Set(), note: `no MuDirac table for ${SYM[Z]}-${A}: point Dirac + 1s² screening used (generate one on the Levels tab)`};
  }
}
