// Runs the Python cascade (avcascade/) in the browser with Pyodide, for the static site (GitHub Pages).
// Messages in:  {id, cmd: "defaults" | "cascade", args}
// Loaded as a module worker (new Worker(url, {type: "module"})).
// Messages out: {progress: "text"} while loading, {id, result} or {id, error}.
const PYODIDE = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/";
import { loadPyodide } from "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/pyodide.mjs";

const BASE = self.location.href.replace(/js\/pyworker\.js.*$/, "");
const HOME = "/home/pyodide/mc";
const MODULES = ["__init__", "api", "atomdata", "benchmark_data", "benchmarks", "cascade", "mudirac", "penetration_av",
                 "rates", "recommend", "wavefunctions"];
const DATA = ["data/binding_xdb.csv", "data/k_width_xraylib.csv", "data/elements.json"];
let py = null, api = null, ELS = null, persist = false;

// Numerov integration of the Coulomb continuum functions: the inner loop of the rate calculation, called from
// avcascade/wavefunctions.py (u_coulomb). Same recursion and operation order as _numerov_coulomb there.
self.mc_numerov = (l, Z, ks, h, nr, start, amp) => {
  const nk = ks.length, u = new Float64Array(nk * nr), h2 = h * h / 12.0, ll = l * (l + 1.0);
  for (let j = 0; j < nk; j++) {
    const k2 = ks[j] * ks[j], C = amp[j], o = j * nr;
    u[o + 1] = start[j];
    const q0u0 = l === 0 ? -2.0 * Z * C : l === 1 ? 2.0 * C : 0.0;
    let prev = -h2 * q0u0, r = h, Q1 = ll / (r * r) - 2.0 * Z / r - k2, cur = u[o + 1];
    for (let i = 1; i < nr - 1; i++) {
      const r1 = (i + 1) * h, Q2 = ll / (r1 * r1) - 2.0 * Z / r1 - k2;
      const nxt = (2.0 * cur * (1.0 + 5.0 * h2 * Q1) - prev) / (1.0 - h2 * Q2);
      prev = cur * (1.0 - h2 * Q1); u[o + i + 1] = nxt; cur = nxt; Q1 = Q2;
    }
  }
  return u;
};

async function fetchText(path) {
  const r = await fetch(BASE + path, {cache: "no-cache"});
  if (!r.ok) throw new Error(`${path}: HTTP ${r.status}`);
  return r.text();
}

async function syncCache(populate) {
  if (!persist) return;
  await new Promise(res => py.FS.syncfs(populate, () => res()));
}

async function boot() {
  postMessage({progress: "Loading Python in the browser (Pyodide; the first visit downloads about 30 MB, later visits use the browser cache)…"});
  py = await loadPyodide({indexURL: PYODIDE});
  postMessage({progress: "Loading numpy, scipy and sympy…"});
  await py.loadPackage(["numpy", "scipy", "sympy"]);
  postMessage({progress: "Loading the cascade code…"});
  for (const d of [HOME, HOME + "/avcascade", HOME + "/data", HOME + "/data/levels", HOME + "/data/cache"]) py.FS.mkdirTree(d);
  // rate tables persist between visits in IndexedDB (they take seconds to a minute to compute here)
  try { py.FS.mount(py.FS.filesystems.IDBFS, {}, HOME + "/data/cache"); persist = true; await syncCache(true); } catch (e) { persist = false; }
  await Promise.all(MODULES.map(async m => {
    const src = m === "__init__" ? "" : await fetchText(`avcascade/${m}.py`);
    py.FS.writeFile(`${HOME}/avcascade/${m}.py`, src);
  }));
  await Promise.all(DATA.map(async p => py.FS.writeFile(`${HOME}/${p}`, await fetchText(p))));
  ELS = JSON.parse(py.FS.readFile(`${HOME}/data/elements.json`, {encoding: "utf8"}));
  py.runPython(`import sys; sys.path.insert(0, "${HOME}")`);
  api = py.pyimport("avcascade.api");
  postMessage({progress: ""});
}
const ready = boot();

async function ensureLevels(Z, A) {
  const e = ELS.find(x => x.Z === +Z && x.A === +A);
  if (!e) throw new Error(`No stored MuDirac level table for Z = ${Z}, A = ${A}: new isotopes need the local version (MuDirac).`);
  const f = `data/levels/${e.sym}${e.A}_neutral.json`;
  if (!py.FS.analyzePath(`${HOME}/${f}`).exists) py.FS.writeFile(`${HOME}/${f}`, await fetchText(f));
}

onmessage = async ev => {
  const {id, cmd, args} = ev.data;
  try {
    await ready;
    if (cmd === "cascade") {
      await ensureLevels(args.Z, args.A);
      postMessage({progress: "Computing (rate tables not yet in this browser's cache take from a few seconds to about a minute)…"});
    }
    const out = api.call(cmd, JSON.stringify(args ?? {}));
    if (cmd === "cascade") await syncCache(false);
    postMessage({id, result: JSON.parse(out)});
  } catch (e) {
    const msg = String(e && e.message || e), lines = msg.trim().split("\n");
    postMessage({id, error: lines[lines.length - 1] || msg});
  }
};
