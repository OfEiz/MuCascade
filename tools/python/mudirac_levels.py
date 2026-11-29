"""Accurate muonic level energies E(n, l, j) from mudirac (Sturniolo & Hillier), for use with muon_cascade.lines().

mudirac: Dirac equation with finite (2pF) nucleus, Uehling vacuum polarization and a static electron background
(screening). `electrons`: "" bare, "1s2" K shell filled, or an element symbol for the neutral atom.
One mudirac run per principal shell n (it recomputes states for every line, so few lines per run is fastest).
Levels are cached in levels_<element><isotope>_<electrons>.json. Unconverged levels are simply missing.
"""
import os, re, json, subprocess, tempfile, time
SHELLS = "KLMNOPQRSTUVWXYZ"
MUDIRAC = os.environ.get("MUDIRAC", "/home/claude/mudirac/build/bin/mudirac")
FAST = {"output": 2}
SLOW = {"max_E_iter": 1000, "max_state_iter": 1000, "energy_damp": 0.5, "output": 2}   # retry for states that fail (circular, n >= 6)
def iupac(n, l, j):
    return "K1" if n == 1 else f"{SHELLS[n-1]}{1 if l == 0 else (2*l if j < l else 2*l + 1)}"
def partner(n, l, j):
    """an E1-allowed partner state for (n, l, j); mudirac needs a line to compute a state"""
    if n == 1: return (2, 1, 0.5)
    if l == 0: return (n + 1, 1, 0.5)
    if n == 2 or l == n - 1 and n > 2 and False: pass
    return (1, 0, 0.5) if l == 1 else (l, l - 1, l - 0.5)          # circular-ish partner with known small n
def cache_path(element, isotope, electrons, wd="."):
    return os.path.join(wd, f"levels_{element}{isotope}_{electrons or 'bare'}.json")
def run_shell(element, isotope, n, electrons="1s2", nuclear_model="FERMI2", uehling=True, timeout=280, wd=".", states=None, settings=None):
    states = states or [(n, l, j) for l in range(n) for j in ([l + 0.5, l - 0.5] if l else [0.5])]
    settings = settings or FAST
    pairs = []
    for s in states:
        p = partner(*s)
        lo, up = (p, s) if p[0] < s[0] else (s, p)
        pairs.append(f"{iupac(*lo)}-{iupac(*up)}")
    tmp = tempfile.mkdtemp(prefix="md_", dir=wd); name = f"{element}{isotope}_n{n}"
    inp = [f"element: {element}", f"isotope: {isotope}", f"nuclear_model: {nuclear_model}", f"uehling_correction: {'T' if uehling else 'F'}",
           f"electronic_config: {electrons}", "xr_lines: " + ",".join(sorted(set(pairs)))] + [f"{k}: {v}" for k, v in settings.items()]
    open(os.path.join(tmp, name + ".in"), "w").write("\n".join(inp) + "\n")
    t = time.time()
    try: subprocess.run([MUDIRAC, name + ".in"], cwd=tmp, timeout=timeout, capture_output=True)
    except subprocess.TimeoutExpired: pass
    lev = {}
    for f in os.listdir(tmp):
        m = re.match(rf"{name}\.([A-Z])(\d+)\.out$", f)
        if not m: continue
        hdr = open(os.path.join(tmp, f)).read(400)
        mm = re.search(r"n = (\d+), l = (\d+), s = (\d+)", hdr); me = re.search(r"E = ([-0-9.e+]+) \+ mc\^2", hdr)
        if mm and me:
            nn, ll, s = map(int, mm.groups()); jj = ll + 0.5 if s == 1 else ll - 0.5
            if ll == 0: jj = 0.5
            lev[f"{nn},{ll},{jj}"] = float(me.group(1))/1e3            # binding energy, keV
    return lev, time.time() - t
def levels(element, isotope, nmax, electrons="1s2", wd=".", **kw):
    path = cache_path(element, isotope, electrons, wd); cache = json.load(open(path)) if os.path.exists(path) else {}
    for n in range(1, nmax + 1):
        if all(f"{n},{l},{j}" in cache for l in range(n) for j in ([l + 0.5, l - 0.5] if l else [0.5])): continue
        lev, dt = run_shell(element, isotope, n, electrons, wd=wd, **kw); cache.update(lev)
        miss = [(n, l, j) for l in range(n) for j in ([l + 0.5, l - 0.5] if l else [0.5]) if f"{n},{l},{j}" not in cache]
        if miss:
            lev2, dt2 = run_shell(element, isotope, n, electrons, wd=wd, states=miss, settings=SLOW, **kw); cache.update(lev2); dt += dt2
        json.dump(cache, open(path, "w"), indent=0); print(f"  n = {n}: {len(lev)} states in {dt:.0f} s", flush=True)
    return {tuple(float(x) if i == 2 else int(x) for i, x in enumerate(k.split(","))): v for k, v in cache.items()}
if __name__ == "__main__":
    import sys
    el, iso, nmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); ec = sys.argv[4] if len(sys.argv) > 4 else "1s2"
    L = levels(el, iso, nmax, ec); print(f"{el}{iso} ({ec or 'bare'}): {len(L)} levels up to n = {nmax}")

def hybrid_levels(md, Z, A, nmax, Zeff=None, Nel=2):
    """mudirac levels where available; above, point Dirac + first-order screening + residual extrapolated as 1/n^3.
    md: {(n,l,j): E_keV} from levels(); returns full table up to nmax and the set of levels that were extrapolated."""
    import muon_cascade as mc
    from screening_pert import k_screen
    Zeff = Z - 1 - 0.3125 if Zeff is None else Zeff
    S = lambda n, l: k_screen(n, l, Z, A, Zeff, Nel) if Nel else 0.0
    R = {k: v - mc.dirac_energy(Z, A, *k)/1e0 - S(k[0], k[1]) for k, v in md.items()}           # residual (keV)
    nref_top = max(k[0] for k in md); circ = [k for k in R if k[0] == nref_top]; c0 = R[max(circ, key=lambda k: k[1])]
    out, extrap = dict(md), set()
    for n in range(1, nmax + 1):
        for l in range(n):
            for j in ([l + 0.5, l - 0.5] if l else [0.5]):
                if (n, l, j) in out: continue
                refs = [k for k in R if k[1] == l and k[2] == j]
                if refs:
                    kr = max(refs); res = c0 + (R[kr] - c0)*(kr[0]/n)**3
                else: res = c0
                out[(n, l, j)] = mc.dirac_energy(Z, A, n, l, j) + S(n, l) + res; extrap.add((n, l, j))
    return out, extrap
