# Akylas–Vogel muonic cascade (Python)

A Python reimplementation of the Akylas–Vogel (AV) muonic-atom cascade program
(V. R. Akylas, thesis, Caltech 1978; P. Vogel, Phys. Rev. A 22, 1600 (1980)), with a small local server and a benchmark
report against the published AV calculations and the experimental intensities they were compared with.

## Physics (as in AV)

- Hydrogenic muon (reduced mass) and hydrogenic electrons with an effective charge Z\* per subshell; electrons of the Z−1 atom,
  K, L and M shells; binding energies from the X-ray Data Booklet (`data/binding_xdb.csv`).
- Radiative rates E1–E3 (Vogel Eq. 6). Auger rates E0–E3 per electron (Vogel Eq. 9) with an energy-normalized Coulomb continuum,
  including penetration of the electron through the muon orbit (Eq. 12). The penetration integral uses either the AV threshold
  expansion (Eqs. 13–17, exponential parameters refitted on 0 ≤ r ≤ a₀/Z) or exact quadrature.
- K shell: holes tracked explicitly (0, 1, 2), refilling width Γ_K. L/M shells: constant population factor (Vogel's pop(L)),
  depletion without refilling, or full.
- Initial l distributions: Vogel's a + b l + c l², Akylas' 1 + a l + b l², modified statistical (2l+1)e^(a l), statistical.
- Muon level energies: MuDirac only (Dirac equation, Fermi-2 nucleus, Uehling, reduced mass, static screening by the full
  neutral Z−1 electron configuration), every level n ≤ 20 a converged eigenvalue validated by its node count. Tables are
  stored in `data/levels/<El><A>_neutral.json` and computed once for a new isotope (needs a MuDirac build patched with
  `tools/mudirac_integrate.patch` and `tools/mudirac_highn.patch`, see `tools/mudirac_patch.md`).

## Recommended settings

`avcascade/recommend.py` gives the default settings for each Z, with the reason for each (shown on the run page):
n₀ = 18 with P(l) ∝ (2l+1)e^(0.04 l) (median of the published AV fits); K and L electrons for Z ≤ 18, K, L, M above,
Vogel's Z* rules; L/M constant population factor 0.3 (tested against the Na–Cl data it fits better than depletion);
Γ_K = natural K width of the Z−1 atom (`data/k_width_xraylib.csv`, from xraylib); E1+E2 radiative, E0–E2 Auger
with exact penetration.

## Run

**Online (GitHub Pages):** both pages run without any server. `index.html` runs the same Python package in the
browser with [Pyodide](https://pyodide.org) (in a Web Worker, `js/pyworker.js`): the first visit downloads Python,
numpy, scipy and sympy (about 30 MB, cached afterwards); a rate table takes a few seconds (Al) to about 10 s (Fe)
and is kept in the browser (IndexedDB), so repeated runs only redo the cascade. Only isotopes with a stored MuDirac
table (`data/elements.json`) are offered there.

**Locally:**

```bash
pip install numpy scipy numba sympy
python3 server.py            # http://127.0.0.1:8765
```

The page uses the local server when it finds one and otherwise runs in the browser (force that with `?mode=browser`).
The local version can also compute MuDirac tables for new isotopes; after adding one, update the list for the online
version with `python3 -m avcascade.api`.

- `/`: run a cascade: recommended settings preselected (each section collapsible, marked recommended or modified), the
  published AV setups as presets, and a level diagram of the cascade (populations, radiative and Auger flows).
- `/benchmarks.html`: benchmark report. It is static and reads `data/benchmarks.json`, as on GitHub Pages.
- Rebuild the report: `python3 -m avcascade.benchmarks`. Rate tables are cached in `data/cache/`, which is not committed.

## Layout

| path | content |
|---|---|
| `avcascade/wavefunctions.py` | hydrogenic and Coulomb-continuum radial functions |
| `avcascade/rates.py` | radiative and Auger rates (with penetration) |
| `avcascade/penetration_av.py` | AV approximation of the penetration integral |
| `avcascade/cascade.py` | rate tables (cached), cascade with K-hole bookkeeping, fine-structure split |
| `avcascade/atomdata.py` | constants, binding energies, Z\*, level energies |
| `avcascade/benchmark_data.py` | Vogel Tables I–VI, Figs. 2 and 4; Akylas Tables 2.1, 4.2, 4.3 |
| `avcascade/benchmarks.py` | benchmark runs and report |
| `server.py`, `index.html`, `benchmarks.html` | local server and pages |
| `avcascade/api.py`, `js/pyworker.js` | API shared by the server and the in-browser (Pyodide) version |
| `avcascade/mudirac.py`, `avcascade/recommend.py` | MuDirac level tables; recommended settings |
| `data/levels/*_neutral.json` | stored MuDirac level tables (`*_1s2.json`: older n ≤ 7 tables with two K electrons) |
| `tools/` | MuDirac patches and batch table generation |
| `archive/` | patch of the previous (JS) workbench's last uncommitted state |
