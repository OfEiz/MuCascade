"""Local server for the Python Akylas-Vogel cascade.

    python3 server.py [port]          (default 8765, binds 127.0.0.1)

Pages:  /                 run a cascade (needs this server)
        /benchmarks.html  benchmark report (static; reads data/benchmarks.json)
API:    GET  /api/elements             available (Z, A) with MuDirac level tables
        GET  /api/defaults?Z=..        default Z* and binding energies per subshell
        POST /api/cascade              JSON parameters -> intensities (see run_api)
        POST /api/benchmarks/rebuild   recompute data/benchmarks.json
"""
import json, os, sys, threading, time, traceback
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from urllib.parse import urlparse, parse_qs

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
from avcascade.cascade import compute_rates, run_cascade, initial_l, series, default_zstar, fine_lines
from avcascade.atomdata import SYM, SUBSHELLS, binding_keV, occupancy
from avcascade import benchmarks as bm
from avcascade.recommend import recommended

STATIC = {"/": ("index.html", "text/html"), "/index.html": ("index.html", "text/html"),
          "/benchmarks.html": ("benchmarks.html", "text/html"), "/data/benchmarks.json": ("data/benchmarks.json", "application/json")}
LOCK = threading.Lock()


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
                        d = json.load(open(os.path.join(ROOT, "data", "levels", f)))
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
    with LOCK:
        R = compute_rates(Z, A, n0, shells=shells, zstar=zstar, binding=binding, Lrad=int(p.get("Lrad", 2)),
                          Laug=int(p.get("Laug", 2)), penetration=bool(p.get("penetration", True)),
                          pen_mode=p.get("pen_mode", "av"), pen_ycut=float(p.get("pen_ycut", 0.0)),
                          energies=p.get("energies", "mudirac"))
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


class H(BaseHTTPRequestHandler):
    def _send(self, code, body, ctype="application/json"):
        b = body if isinstance(body, bytes) else json.dumps(bm.to_json(body)).encode()
        self.send_response(code); self.send_header("Content-Type", ctype); self.send_header("Content-Length", str(len(b)))
        self.send_header("Cache-Control", "no-store"); self.end_headers(); self.wfile.write(b)

    def do_GET(self):
        u = urlparse(self.path)
        try:
            if u.path in STATIC:
                f, ct = STATIC[u.path]
                with open(os.path.join(ROOT, f), "rb") as fh:
                    return self._send(200, fh.read(), ct)
            if u.path == "/api/elements":
                return self._send(200, elements())
            if u.path == "/api/defaults":
                return self._send(200, defaults(int(parse_qs(u.query)["Z"][0])))
            if u.path == "/api/ping":
                return self._send(200, {"ok": True})
            self._send(404, {"error": "not found"})
        except Exception as e:
            self._send(500, {"error": str(e)})

    def do_POST(self):
        u = urlparse(self.path)
        try:
            n = int(self.headers.get("Content-Length", 0))
            p = json.loads(self.rfile.read(n) or b"{}")
            if u.path == "/api/cascade":
                return self._send(200, run_api(p))
            if u.path == "/api/benchmarks/rebuild":
                with LOCK:
                    rep = bm.build_report()
                return self._send(200, {"ok": True, "seconds": rep["seconds"]})
            self._send(404, {"error": "not found"})
        except Exception as e:
            traceback.print_exc()
            self._send(400, {"error": f"{type(e).__name__}: {e}"})

    def log_message(self, fmt, *a):
        sys.stderr.write("%s %s\n" % (self.address_string(), fmt % a))


if __name__ == "__main__":
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8765
    print(f"Akylas-Vogel cascade server on http://127.0.0.1:{port}")
    ThreadingHTTPServer(("127.0.0.1", port), H).serve_forever()
