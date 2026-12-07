"""Local server for the Python Akylas-Vogel cascade.

    python3 server.py [port]          (default 8765, binds 127.0.0.1)

Pages:  /                 run a cascade (uses this server; without it the page runs the code in the browser)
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
from avcascade import benchmarks as bm
from avcascade import api
from avcascade.api import elements, defaults, run_api

STATIC = {"/": ("index.html", "text/html"), "/index.html": ("index.html", "text/html"),
          "/benchmarks.html": ("benchmarks.html", "text/html"), "/data/benchmarks.json": ("data/benchmarks.json", "application/json")}
LOCK = threading.Lock()
api.LOCK = LOCK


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
