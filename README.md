# Muonic Cascade Workbench

Interactive muonic-atom cascade intensities for experiment design and spectrum analysis, as a static
web page (GitHub Pages). Levels are labelled by n, l and j; there is no hyperfine structure. Electron data cover Z = 6–41.

**What it does**

- **Cascade**: radiative E1 + dipole-Auger cascade from n₀ ≤ 20. Yields of every (n,l)→(n′,l′) transition, (n,l) populations,
  Auger fractions, P(2s), and the decay of the 2s level (2s→2p₁/₂, 2p₃/₂ yields).
- **Lines & design**: j-resolved lines with expected counts for a given stop rate, live time, solid angle, efficiency
  (constant or table) and resolution. Pick a line of interest to see every line, contaminant material and Au escape peak in its window,
  with purity and counting precision. CSV export.
- **Spectrum**: synthetic spectrum; overlay of a measured spectrum (drag and drop), with absolute normalization or
  one fitted overall scale, and pulls.
- **Measured intensities**: paste measured intensities (`3p-2s 1.21 0.10`, `4-3 33.2 1.2`, `2s-2p1/2 …`) and compare them line by line with the model.
  Nothing is fitted.
- **Levels / MuDirac**: level energies from (1) MuDirac tables shipped in `data/levels` (n ≤ 7, hybrid extrapolation above),
  (2) your own MuDirac run: the page writes the input file, which runs on the local build or on the
  [STFC Galaxy MuDirac tool](https://materialsgalaxy.stfc.ac.uk/?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fmuon-spectroscopy-computational-project%2Fmudirac%2Fmudirac%2F1.0.1%2Bgalaxy0&version=latest),
  and then reads `.xr.out`, state files or JSON back in, or (3) a table you type in (`n l j E_keV`).
- **Benchmarks**: Fe (Hartmann 1976, the calibration set), Mg and Al (Hartmann 1982), liquid Ar and N₂ (Knight 1983), isolated N₂/O₂/Ne/CH₄
  (Kirch 1999), gaseous N₂/O₂ (Knight 1983), Nb (Povel 1973), Zn and As, and (3p→2s)/(3d→2p) ratios. Each benchmark is labelled as calibration, prediction or consistency check.

Settings live in the URL hash, so a link reproduces a calculation.

## Run locally

```bash
python3 -m http.server 8000
```

Then open http://localhost:8000. Any static server works; there is no build step. Plotly is loaded from jsDelivr.

## Publish on GitHub Pages

Push this folder as a repository and set *Settings → Pages → Deploy from branch → main / (root)*. `.nojekyll` is included.

## Repository layout

| Path | Content |
|---|---|
| `index.html`, `css/`, `js/app.js`, `js/views/` | the page |
| `js/physics.js` | conversion coefficients, electron structure, 6j / fine-structure weights, point Dirac, screening, hybrid levels |
| `js/cascade.js` | `cascadeV2` (constant availability), `cascadeIso` (finite reservoir), `twoSDecay`, `lineList` |
| `js/benchmarks.js`, `js/presets.js` | benchmark data with references, parameter presets with their origin |
| `js/mudirac-io.js` | MuDirac input generator and parsers |
| `data/arad.json` | hydrogenic E1 rates (from the Python model) |
| `data/alpha/Z*.json` | E1 conversion coefficients per subshell on a log energy grid, Z = 6–41 |
| `data/levels/*.json` | MuDirac level tables (FERMI2, Uehling, 1s² electrons), n ≤ 7 |
| `tools/python/` | the reference Python model |
| `tools/run_mudirac_all.py` | regenerate or add MuDirac tables: `MUDIRAC=/path/to/mudirac python tools/run_mudirac_all.py Mn-55 --nmax 7` |
| `tools/build_arad.py`, `tools/build_alpha.mjs` | regenerate the rate and conversion tables |
| `tools/mudirac_patch.md` | one-line fix for a MuDirac crash on recent macOS |
| `tests/` | `compare_js_py.mjs` (JS against Python, ≤ 1e-5), `icc_check.mjs`, `run_benchmarks.mjs` (prints every benchmark) |

## Tests

```bash
node tests/icc_check.mjs
```

```bash
node tests/compare_js_py.mjs
```

```bash
node tests/run_benchmarks.mjs
```

`compare_js_py.mjs` needs `tests/py_reference.json`, which `python tests/py_reference.py` writes (numpy and scipy required).

## Using the engine from other code

The physics modules are plain ES modules without DOM access:

```js
import {computeTarget} from "./js/model.js";
import {PRESETS} from "./js/presets.js";
const m = await computeTarget({Z: 25, A: 55, params: PRESETS.metal});   // m.res.X: Map("n,l,n2,l2" -> yield per muon), m.lines: j-resolved
```

`m.holes` gives electron holes per muon made by Auger emission: `kTotal` (K shell, cascade + 2s conversion), `kCascade`, `k2s`,
`outer` (L, M, …) and `kByN` (K holes from each upper shell n). Per transition: `m.res.augerK` and `m.res.auger` (Maps, same keys as `X`).
In the constant-availability model the K count scales directly with f_K; in the reservoir model K Auger stays open while any electron
remains (K refilled from L inside the atom). Fluorescence yields and refilling times are not modelled.

In Node, `js/data.js` reads the JSON files from disk; in a browser it fetches them relative to the site root.

## Status and limits

These are preliminary results. The model uses constant electron availability, so there is no shell-by-shell depletion or refilling.
The Fe-calibrated parameters work for metals near Fe–Nb. They fail as predictions for light metals and light condensed targets
(see the Benchmarks tab). The *Model* tab lists all assumptions.
