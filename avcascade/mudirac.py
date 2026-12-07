"""Muonic level energies E(n, l, j) from MuDirac (Sturniolo & Hillier): Dirac equation, Fermi-2 nucleus, Uehling
vacuum polarization, reduced mass, and the static charge background of the neutral electron configuration of the
Z-1 element (the electrons of a neutral muonic atom).

Every level is a converged MuDirac eigenvalue; nothing is interpolated or approximated. States that do not converge
are listed under "missing" and the table is refused by atomdata.

Needs a MuDirac build patched with tools/mudirac_integrate.patch and tools/mudirac_highn.patch. The second patch
matches the inner and outer solutions at the turning point of the effective potential V + l(l+1)/2mr^2 (MuDirac 1.0.1
matched at the bare Coulomb turning point, deep in the forbidden region for high-l states, so screened high-n, high-l
states did not converge) and bounds the energy search for screened l >= 2 states.
"""
import os, re, json, subprocess, tempfile, shutil, time, threading
import numpy as np
from concurrent.futures import ThreadPoolExecutor

MUDIRAC = os.environ.get("MUDIRAC", os.path.expanduser("~/git-ofir/mudirac/build/bin/mudirac"))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "levels")
SYM = ("n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru "
       "Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi").split()
HARTREE_EV = 27.211386245988
FAST = {}
SLOW = {"energy_damp": 0.1, "max_dE_ratio": 0.02, "max_E_iter": 3000, "max_state_iter": 300}
# Settings tried in turn for states that did not converge (or converged to the wrong eigenstate) with the defaults.
RETRY = [(SLOW, 0), ({"node_tol": 1e-4}, 0), ({"node_tol": 1e-5}, 0), (dict(SLOW, node_tol=1e-4), 0),
         ({"node_tol": 1e-3}, 0), ({"loggrid_step": 0.004}, 0), ({}, 1), ({"node_tol": 1e-4}, 1), (SLOW, 1)]


def available():
    return os.path.exists(MUDIRAC)


def iupac(n, l, j):
    """IUPAC X-ray state name. MuDirac decodes the shell letter as n = letter - 'J', so n >= 17 continues past 'Z'."""
    return "K1" if n == 1 else f"{chr(ord('J') + n)}{1 if l == 0 else (2 * l if j < l else 2 * l + 1)}"


def states_n(n):
    return [(n, l, j) for l in range(n) for j in ([l + 0.5, l - 0.5] if l else [0.5])]


def _line(s, alt=0):
    """An E1 line containing state s (MuDirac computes states through lines). alt=0: partner with smaller n if
    possible; alt=1: partner (n-1, l-1) or (n+1, l+1), used when the first partner does not converge."""
    n, l, j = s
    if alt == 1 and l >= 1 and n - 1 > l - 1:
        p = (n - 1, l - 1, l - 0.5)
    elif alt == 1:
        p = (n + 1, l + 1, l + 1.5)
    elif l >= 1:
        p = (l, l - 1, l - 0.5)                     # n' = l <= n-1 < n
    elif n >= 3:
        p = (n - 1, 1, 0.5)
    else:
        p = (n + 1, 1, 0.5)                         # 1s, 2s: partner above
    lo, up = (p, s) if p[0] < s[0] else (s, p)
    return f"{iupac(*lo)}-{iupac(*up)}"


def _read_state(path):
    with open(path) as f:
        head = [next(f) for _ in range(5)]
    txt = "".join(head)
    mm = re.search(r"n = (\d+), l = (\d+), s = (\d+)", txt); me = re.search(r"E = ([-0-9.e+]+) \+ mc\^2", txt)
    if not (mm and me):
        return None
    n, l, s = map(int, mm.groups()); j = 0.5 if l == 0 else (l + 0.5 if s == 1 else l - 0.5)
    return (n, l, j), float(me.group(1)), path


def count_nodes(path, frac=1e-3):
    """Sign changes of the large component P(r) where |P| > frac * max|P| (ignores numerical noise in the tails)."""
    P = np.loadtxt(path, comments="#")[:, 2]
    big = np.abs(P) > frac * np.abs(P).max()
    sg = np.sign(P[big])
    return int(np.sum(sg[1:] != sg[:-1]))


def run(element, isotope, states, electrons, settings=None, timeout=120, keep=False, wd=None, alt=0):
    """One MuDirac run computing `states` (via E1 lines). Returns {(n,l,j): E_eV}, plus {state: path} and the
    epot path if keep=True (files stay in the returned directory)."""
    tmp = tempfile.mkdtemp(prefix="md_", dir=wd)
    name = "run"
    inp = [f"element: {element}", f"isotope: {isotope}", "nuclear_model: FERMI2", "uehling_correction: T",
           f"electronic_config: {electrons}", "xr_lines: " + ",".join(sorted({_line(s, alt) for s in states})),
           "output: 2", "state_print_precision: 15"] + [f"{k}: {v}" for k, v in (settings or {}).items()]          # output 2: state files (energies)
    with open(os.path.join(tmp, name + ".in"), "w") as f:
        f.write("\n".join(inp) + "\n")
    try:
        subprocess.run([MUDIRAC, name + ".in"], cwd=tmp, timeout=timeout, capture_output=True)
    except subprocess.TimeoutExpired:
        pass
    E, files = {}, {}
    for fn in os.listdir(tmp):
        if fn.startswith(name + ".") and fn.endswith(".out") and fn.count(".") == 2 and "xr" not in fn:
            r = _read_state(os.path.join(tmp, fn))
            # MuDirac's own node count can skip the target and return a neighbouring eigenstate; keep a state only
            # if its wavefunction has n - l - 1 nodes
            if r and count_nodes(r[2]) == r[0][0] - r[0][1] - 1:
                E[r[0]] = r[1]; files[r[0]] = r[2]
    epot = os.path.join(tmp, name + ".epot.dat")
    if keep:
        return E, files, (epot if os.path.exists(epot) else None), tmp
    shutil.rmtree(tmp, ignore_errors=True)
    return E


def compute_table(Z, A, nmax=20, jobs=None, log=print):
    """Full MuDirac table for n <= nmax with the neutral Z-1 configuration. Returns dict for JSON."""
    el, conf = SYM[Z], SYM[Z - 1]
    jobs = jobs or max(2, (os.cpu_count() or 4) - 1)
    t0 = time.time()
    allst = [s for n in range(1, nmax + 1) for s in states_n(n)]
    # 1) screened, one run per n (fast settings)
    with ThreadPoolExecutor(jobs) as ex:
        res = list(ex.map(lambda n: run(el, A, states_n(n), conf), range(1, nmax + 1)))
    Es = {}
    for r in res:
        Es.update(r)
    miss = [s for s in allst if s not in Es]
    log(f"{el}{A}: screened fast {len(Es)}/{len(allst)} in {time.time() - t0:.0f} s")
    # 2) retries, one state per run, short timeout, alternative settings
    for k, (settings, alt) in enumerate(RETRY):
        miss = [s for s in allst if s not in Es]
        if not miss:
            break
        with ThreadPoolExecutor(jobs) as ex:
            res = list(ex.map(lambda s: run(el, A, [s], conf, settings, timeout=25, alt=alt), miss))
        for s, r in zip(miss, res):
            if s in r:
                Es[s] = r[s]
        log(f"{el}{A}: after retry {k + 1} ({settings}, partner {alt}) {len(Es)}/{len(allst)} at {time.time() - t0:.0f} s")
    # 3) doublets failing the consistency check: recompute both j states together until they pass
    for (n, l) in check_table(Es):
        pair = [(n, l, l + 0.5), (n, l, l - 0.5)] if l else [(n, l, 0.5)]
        for s_ in pair:
            Es.pop(s_, None)
        for settings, alt in [({}, 0)] + RETRY:
            r = run(el, A, pair, conf, settings, timeout=40, alt=alt)
            if all(s_ in r for s_ in pair) and not check_table({**Es, **r}, only=(n, l)):
                Es.update(r); break
        log(f"{el}{A}: doublet ({n},{l}) {'repaired' if all(s_ in Es for s_ in pair) else 'removed'}")
    missing = [s for s in allst if s not in Es]
    prec = precision_eV(Z, A, Es)
    log(f"{el}{A}: fine-structure consistency vs point Dirac: max deviation {prec['max']:.3f} eV "
        f"(n <= 15: {prec['n<=15']:.4f} eV)")
    if missing:
        log(f"{el}{A}: MuDirac did not converge for {len(missing)} states: {missing[:10]}")
    return {"element": el, "Z": Z, "A": A, "electrons": f"neutral {conf} configuration (Z-1 electrons)",
            "source": "MuDirac 1.0.1 (local build, patched: tools/mudirac_*.patch), FERMI2 nucleus, Uehling, "
                      "reduced mass", "nmax": nmax, "generated": time.strftime("%Y-%m-%d"),
            "seconds": round(time.time() - t0),
            "levels_keV": {f"{n},{l},{j}": E / 1e3 for (n, l, j), E in sorted(Es.items())},
            "missing": [f"{n},{l},{j}" for n, l, j in missing],
            "complete_to_n": min([s[0] for s in missing], default=nmax + 1) - 1,
            "precision_note": "max |(E_j=l+1/2 - E_j=l-1/2) - point-nucleus Dirac value| over l >= 3. The levels "
                              "themselves are MuDirac FERMI2 + Uehling; for light atoms this estimates the numerical "
                              "precision, for heavy atoms it is dominated by the real Uehling/finite-size effect", "precision_eV": prec}


def check_table(E, only=None):
    """(n, l) doublets that fail the consistency checks: E increases with n for each (l, j); the fine-structure
    splitting E(l+1/2) - E(l-1/2) is >= 0 and below 10 % of the spacing to the neighbouring n."""
    bad = set()
    for (n, l, j), e in E.items():
        if only and (n, l) != only:
            continue
        up = E.get((n + 1, l, j))
        if up is not None and not up > e:
            bad.add((n, l))
        if j == l - 0.5 and (n, l, l + 0.5) in E:
            fs = E[(n, l, l + 0.5)] - e
            nb = E.get((n + 1, l, l + 0.5), E.get((n - 1, l, l + 0.5)))
            if nb is not None and not (-1e-3 <= fs < 0.1 * abs(nb - E[(n, l, l + 0.5)])):
                bad.add((n, l))
    return sorted(bad)


def precision_eV(Z, A, E):
    from .atomdata import dirac_energy
    dev = {}
    for (n, l, j), e in E.items():             # l >= 3: finite nuclear size does not affect the splitting
        if l >= 3 and j == l - 0.5 and (n, l, l + 0.5) in E:
            fd = (dirac_energy(Z, A, n, l, l + 0.5) - dirac_energy(Z, A, n, l, l - 0.5)) * 1e3
            dev[(n, l)] = abs(E[(n, l, l + 0.5)] - e - fd)
    return {"max": max(dev.values(), default=0.0), "n<=15": max([v for k, v in dev.items() if k[0] <= 15], default=0.0)}


def table_path(Z, A):
    return os.path.join(OUT, f"{SYM[Z]}{A}_neutral.json")


_locks = {}
_locks_guard = threading.Lock()


def load_or_compute(Z, A, nmax, log=print):
    """Stored table if present (data/levels/<El><A>_neutral.json, kept in the repository so nobody recomputes it),
    else compute it once with MuDirac and store it. Concurrent requests for the same isotope wait for one computation."""
    p = table_path(Z, A)
    with _locks_guard:
        lock = _locks.setdefault((Z, A), threading.Lock())
    with lock:
        if os.path.exists(p):
            d = json.load(open(p))
            if d.get("nmax", 0) >= nmax:
                return d
        if not available():
            raise RuntimeError(f"No stored MuDirac table for {SYM[Z]}{A} and no MuDirac executable at {MUDIRAC} "
                               f"(set MUDIRAC)")
        d = compute_table(Z, A, max(nmax, 20), log=log)
        os.makedirs(OUT, exist_ok=True)
        tmp = p + ".tmp"
        with open(tmp, "w") as f:
            json.dump(d, f, indent=0)
        os.replace(tmp, p)                      # atomic: readers never see a partial file
        return d


if __name__ == "__main__":
    import sys
    for tag in sys.argv[1:]:
        sym, A = re.match(r"([A-Za-z]+)-?(\d+)", tag).groups()
        load_or_compute(SYM.index(sym), int(A), 20)
