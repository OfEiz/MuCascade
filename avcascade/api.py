"""API shared by the local server (server.py) and the in-browser version (Pyodide, js/pyworker.js):
available isotopes, defaults per element, and one cascade run returned as JSON-ready data."""
import json, os, time
from .cascade import compute_rates, run_cascade, initial_l, series, default_zstar, fine_lines
from .atomdata import ROOT, SYM, SUBSHELLS, binding_keV, occupancy
from .recommend import recommended
from .benchmarks import to_json

LOCK = None          # the server sets a threading.Lock; None in the browser (single-threaded)


def elements():
    """Isotopes with a stored MuDirac table (instant) plus those offered for on-demand computation (about a minute)."""
    out = {}
    for f in sorted(os.listdir(os.path.join(ROOT, "data", "levels"))):
        for suf, stored in (("_neutral.json", True), ("_1s2.json", False)):
            if f.endswith(suf):
                tag = f[:-len(suf)]; sym = tag.rstrip("0123456789"); A = int(tag[len(sym):])
                if sym in SYM:
                    e = out.setdefault((SYM.index(sym), A), {"Z": SYM.index(sym), "A": A, "sym": sym, "stored": False,
                                                             "nmax": 20})
                    if stored:
                        with open(os.path.join(ROOT, "data", "levels", f)) as fh:
                            d = json.load(fh)
                        e["stored"] = True; e["nmax"] = d.get("complete_to_n", d.get("nmax", 20))
    return [out[k] for k in sorted(out)]


def defaults(Z):
    occ = occupancy(Z - 1); sub = {}
    for name, n, l, full in SUBSHELLS:
        B, note = binding_keV(Z - 1, name)
        sub[name] = {"occupancy": occ[name], "zstar": round(default_zstar(Z, name), 3), "B_keV": B, "B_note": note}
    return {"subshells": sub, "recommended": recommended(Z)}


def run_api(p):
    """Parameters (all optional except Z, A):
    Z, A, n0 (<= 20), ldist {kind: vogel|quadratic|modstat|statistical, coef: [...]}, gammaK (eV),
    lmode (const|deplete|full), pop {subshell: factor}, shells [...], Lrad, Laug, penetration, pen_mode (av|exact),
    pen_ycut, zstar {subshell: value}, binding {subshell: keV}, energies (mudirac|dirac|bohr)."""
    Z = int(p["Z"]); A = int(p["A"]); n0 = int(p.get("n0", 17))
    if not (2 <= n0 <= 20):
        raise ValueError("n0 must be 2..20")
    shells = tuple(p.get("shells") or ("1s", "2s", "2p"))
    zstar = {k: float(v) for k, v in (p.get("zstar") or {}).items() if v not in (None, "")}
    binding = {k: float(v) for k, v in (p.get("binding") or {}).items() if v not in (None, "")}
    t0 = time.time()
    if LOCK is not None:
        LOCK.acquire()
    try:
        R = compute_rates(Z, A, n0, shells=shells, zstar=zstar, binding=binding, Lrad=int(p.get("Lrad", 2)),
                          Laug=int(p.get("Laug", 2)), penetration=bool(p.get("penetration", True)),
                          pen_mode=p.get("pen_mode", "av"), pen_ycut=float(p.get("pen_ycut", 0.0)),
                          energies=p.get("energies", "mudirac"))
    finally:
        if LOCK is not None:
            LOCK.release()
    t_rates = time.time() - t0
    ld = p.get("ldist") or {"kind": "statistical", "coef": []}
    P0 = initial_l(n0, ld["kind"], tuple(float(c) for c in ld.get("coef", [])))
    res = run_cascade(R, n0, P0, gammaK_eV=float(p.get("gammaK", 0.1)), lmode=p.get("lmode", "const"),
                      pop={k: float(v) for k, v in (p.get("pop") or {}).items()})
    ser = {n2: {n: round(100 * v, 4) for n, v in series(res["lines"], n2, n0, res["P2s"] if p.get("count_2s", True) else 0).items()}
           for n2 in range(1, min(6, n0))}
    El = R["El"]
    lines = sorted(([f"{n1},{l1},{n2},{l2}", round(El[(n1, l1)] - El[(n2, l2)], 4), round(100 * I, 4)]
                    for (n1, l1, n2, l2), I in res["lines"].items() if I > 1e-5), key=lambda x: -x[2])
    fl = fine_lines(R, res)
    fine = sorted(([f"{k[0]},{k[1]},{k[2]},{k[3]},{k[4]},{k[5]}", round(E, 4), float(f"{100 * I:.4g}")]
                   for k, (E, I) in fl.items() if I > 1e-7), key=lambda x: -x[2])
    levels = {f"{n},{l}": round(E, 6) for (n, l), E in El.items() if n <= n0}
    states = {f"{n},{l}": {"P": round(st["arrival"], 6), "NK": round(st["NK"], 4)} for (n, l), st in res["stats"].items()}
    flows = [[f"{a},{b}", f"{c},{d}", ch, round(v, 7)] for (a, b, c, d, ch), v in res["flows"].items() if v > 1e-6]
    circ = {n: {"NK": round(res["stats"][(n, n - 1)]["NK"], 3), **{s: round(v, 3) for s, v in res["stats"][(n, n - 1)]["N"].items()}}
            for n in range(n0, 0, -1) if (n, n - 1) in res["stats"]}
    return {"info": R["info"], "levels_note": R["levels_note"], "series": ser, "lines": lines[:400], "fine_lines": fine,
            "circular": circ, "nAuger": {k: round(float(v), 4) for k, v in res["nAuger"].items()},
            "nRad": round(res["nRad"], 4), "nRefill": round(res["nRefill"], 4), "P2s": round(res["P2s"], 5),
            "P_l0": [round(x, 5) for x in P0], "n0": n0, "levels_keV": levels, "states": states, "flows": flows, "seconds": {"rates": round(t_rates, 2), "total": round(time.time() - t0, 2)}}




def write_manifest():
    """data/elements.json: the isotopes with a stored MuDirac table, read by the in-browser version (no directory
    listing on GitHub Pages). Rerun after adding a table: python3 -m avcascade.api"""
    els = [e for e in elements() if e["stored"]]
    with open(os.path.join(ROOT, "data", "elements.json"), "w") as f:
        json.dump(els, f, indent=0)
    return len(els)


def call(cmd, args_json):
    """Single entry point for the browser worker: returns a JSON string."""
    args = json.loads(args_json or "{}")
    if cmd == "defaults":
        out = defaults(int(args["Z"]))
    elif cmd == "cascade":
        out = run_api(args)
    else:
        raise ValueError(cmd)
    return json.dumps(to_json(out))


if __name__ == "__main__":
    print(write_manifest(), "isotopes in data/elements.json")
