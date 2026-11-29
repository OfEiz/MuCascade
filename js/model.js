// One complete model evaluation for a target: levels -> cascade -> 2s decay -> j-resolved lines.
import {arad, tables, levelsFor} from "./data.js";
import {cascadeV2, cascadeIso, twoSDecay, lineList} from "./cascade.js";

const memo = new Map();
export async function computeTarget({Z, A, params, levelSource = "mudirac", userLevels = null}) {
  const key = JSON.stringify({Z, A, params, levelSource, u: levelSource === "user" ? userLevels : null});
  if (memo.has(key)) return memo.get(key);
  const [ar, tab, lev] = await Promise.all([arad(), tables(Z), levelsFor({Z, A, source: levelSource, userLevels})]);
  const p = params, t0 = performance.now();
  const res = p.model === "iso"
    ? cascadeIso({Z, A, levels: lev.levels, arad: ar, tables: tab, ne0: p.ne0, alpha: p.statAlpha ?? 0, n0: p.n0})
    : cascadeV2({Z, A, levels: lev.levels, arad: ar, tables: tab, a: p.a, b: p.b, fK: p.fK, fO: p.fO, n0: p.n0, statAlpha: p.statAlpha});
  // 2s decay: in the reservoir model the K shell is taken as filled and outer shells as empty (isolated, ionized atom)
  const twoS = twoSDecay({Z, A, levels: lev.levels, tables: tab, fK: p.model === "iso" ? 1 : p.fK, fO: p.model === "iso" ? 0 : p.fO});
  const lines = lineList({Z, A, X: res.X, levels: lev.levels, twoS, P2s: res.P2s, ymin: 1e-7});
  // K-shell holes per muon from Auger emission: cascade + conversion of the 2s level
  const holes = {kCascade: res.kHoles, k2s: res.P2s * twoS.brAugerK, outer: res.outerHoles, kByN: res.kHolesByN};
  holes.kTotal = holes.kCascade + holes.k2s;
  const out = {Z, A, params, lev, tables: tab, res, twoS, lines, holes, ms: performance.now() - t0};
  if (memo.size > 60) memo.clear();
  memo.set(key, out); return out;
}
