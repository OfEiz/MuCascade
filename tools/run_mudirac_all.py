"""Run a local MuDirac build for a list of isotopes and write level tables the web app can load.

Usage:
    MUDIRAC=/path/to/mudirac python tools/run_mudirac_all.py [--nmax 7] [--electrons 1s2] [--jobs 6] [El-A ...]

Without isotope arguments it runs the default list (most abundant isotope of every Z = 6..41 plus the
Bohr-Weisskopf candidates). Output: data/levels/<El><A>_<electrons>.json with the raw MuDirac binding
energies (keV) for n <= nmax, keyed "n,l,j". The web app completes the table above nmax with the
hybrid extrapolation (point Dirac + first-order screening + 1/n^3 residual), exactly as hybrid_levels().

Each isotope runs in its own temporary directory; states that fail with the fast settings are retried
with damped settings (see tools/python/mudirac_levels.py).
"""
import os, sys, json, time, argparse, tempfile, shutil
from concurrent.futures import ProcessPoolExecutor, as_completed
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "python"))
ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, "data", "levels")
SYM = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb".split()
MAIN = {6: 12, 7: 14, 8: 16, 9: 19, 10: 20, 11: 23, 12: 24, 13: 27, 14: 28, 15: 31, 16: 32, 17: 35, 18: 40, 19: 39, 20: 40, 21: 45,
        22: 48, 23: 51, 24: 52, 25: 55, 26: 56, 27: 59, 28: 58, 29: 63, 30: 64, 31: 69, 32: 74, 33: 75, 34: 80, 35: 79, 36: 84,
        37: 85, 38: 88, 39: 89, 40: 90, 41: 93}
EXTRA = [("O", 17), ("Ca", 43), ("Cr", 53), ("Ni", 61), ("Cu", 65), ("Zn", 67), ("Ga", 71), ("Br", 81), ("Rb", 87), ("Ti", 47)]

def run_one(el, A, nmax, electrons):
    import mudirac_levels as ml
    t = time.time(); wd = tempfile.mkdtemp(prefix=f"md_{el}{A}_")
    try:
        lev = ml.levels(el, A, nmax, electrons, wd=wd)
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    Z = SYM.index(el) + 1
    expected = sum(2*n - 1 for n in range(1, nmax + 1))
    data = {"element": el, "Z": Z, "A": A, "electrons": electrons, "source": "MuDirac (local build), FERMI2 nucleus, Uehling on",
            "nmax_computed": nmax, "n_states": len(lev), "n_expected": expected, "generated": time.strftime("%Y-%m-%d"),
            "levels_keV": {f"{n},{l},{j}": E for (n, l, j), E in sorted(lev.items())}}
    path = os.path.join(OUT, f"{el}{A}_{electrons or 'bare'}.json")
    json.dump(data, open(path, "w"), indent=0)
    return el, A, len(lev), expected, time.time() - t

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("isotopes", nargs="*"); ap.add_argument("--nmax", type=int, default=7)
    ap.add_argument("--electrons", default="1s2"); ap.add_argument("--jobs", type=int, default=6); a = ap.parse_args()
    if not os.path.exists(os.environ.get("MUDIRAC", "")): sys.exit("set MUDIRAC to the mudirac executable")
    todo = [(s.split("-")[0], int(s.split("-")[1])) for s in a.isotopes] or [(SYM[Z - 1], A) for Z, A in MAIN.items()] + EXTRA
    os.makedirs(OUT, exist_ok=True)
    with ProcessPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(run_one, el, A, a.nmax, a.electrons) for el, A in todo]
        for f in as_completed(futs):
            try: el, A, n, ne, dt = f.result(); print(f"{el}{A}: {n}/{ne} states, {dt:.0f} s", flush=True)
            except Exception as e: print("failed:", e, flush=True)
    idx = sorted(f for f in os.listdir(OUT) if f.endswith(".json") and f != "index.json")
    json.dump(idx, open(os.path.join(OUT, "index.json"), "w"), indent=0)
