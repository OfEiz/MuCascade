"""One cascade model for every benchmark target, with two parameters fitted per target.

Model (the same for all targets; nothing target-specific except Z, A and the fitted pair):
  start at n0 = 18 with P(l) ~ (2l+1) exp(a l)                      (modified statistical distribution)
  Auger on the K shell with refilling at the natural K width of the Z-1 atom (xraylib),
  Auger on the L (and, above Z = 18, M) shell scaled by a constant population factor p      (Vogel's pop(L))
  E1/E2 radiative, E0-E2 Auger with penetration (exact quadrature); MuDirac level energies.
Fitted per target: a (shape of the initial l distribution) and p (effective L/M population during the cascade, 0..1).
A target is one element in one environment (solid / liquid / gas, compound, pressure); its points may come from
several data sets, which are fitted jointly.  Targets with a single data point get a only, with p fixed at the
p interpolated in ln Z between the fitted condensed targets (flagged 'a_only').
"""
import json, os, time
import numpy as np
from .atomdata import ROOT, SYM
from .cascade import compute_rates, run_cascade, initial_l
from .recommend import recommended

N0 = 18
A_BOUNDS = (-0.6, 0.6)
P_BOUNDS = (0.0, 1.0)

# (data set id, item selector) -> target key; targets: key -> (label, Z, A, phase, environment)
TARGETS = {
    "C":          ("C", 6, 12, "solid", "graphite"),
    "N_mel":      ("N", 7, 14, "solid", "melamine"),
    "O_cmp":      ("O", 8, 16, "solid", "solid compound"),
    "Na":         ("Na", 11, 23, "solid", "Na target (Kaeser)"),
    "Mg":         ("Mg", 12, 24, "solid", "metal"),
    "Al":         ("Al", 13, 27, "solid", "metal"),
    "P":          ("P", 15, 31, "solid", "red phosphorus"),
    "S_Na2S":     ("S", 16, 32, "solid", "Na₂S"),
    "Cl_CaCl2":   ("Cl", 17, 35, "solid", "CaCl₂"),
    "Ti":         ("Ti", 22, 48, "solid", "metal"),
    "Fe":         ("Fe", 26, 56, "solid", "metal"),
    "Cu":         ("Cu", 29, 63, "solid", "metal"),
    "Nb":         ("Nb", 41, 93, "solid", "metal"),
    "Tl":         ("Tl", 81, 205, "solid", "metal"),
    "N2_liq":     ("N", 7, 14, "liquid", "liquid N₂"),
    "Ar_liq":     ("Ar", 18, 40, "liquid", "liquid Ar"),
    "CH4_gas":    ("C", 6, 12, "gas", "CH₄ (Kirch)"),
    "N2_gas":     ("N", 7, 14, "gas", "N₂ (Kirch)"),
    "N2_077":     ("N", 7, 14, "gas", "N₂ 0.77 atm (Knight)"),
    "N2_5":       ("N", 7, 14, "gas", "N₂ 5 atm (Knight)"),
    "N2_20":      ("N", 7, 14, "gas", "N₂ 20 atm (Knight)"),
    "O2_gas":     ("O", 8, 16, "gas", "O₂ (Kirch)"),
    "O2_20":      ("O", 8, 16, "gas", "O₂ 20 atm (Knight)"),
    "Ne_gas":     ("Ne", 10, 20, "gas", "Ne (Kirch)"),
}
_DS_TARGET = {"na": "Na", "mg": "Mg", "al": "Al", "p": "P", "s": "S_Na2S", "cl": "Cl_CaCl2", "fe": "Fe", "fe_np": "Fe",
              "tl": "Tl", "ar_liq": "Ar_liq", "n2_liq": "N2_liq", "kirch_N₂": "N2_gas", "kirch_O₂": "O2_gas",
              "kirch_Ne": "Ne_gas", "kirch_CH₄": "CH4_gas"}
_KA_SOLID = {6: "C", 7: "N_mel", 8: "O_cmp", 22: "Ti", 26: "Fe", 29: "Cu", 41: "Nb"}
_KA_GAS = {7: "N2_gas", 8: "O2_gas", 10: "Ne_gas"}
_KNIGHT = {"N₂ 0.77 atm": "N2_077", "N₂ 5 atm": "N2_5", "N₂ 20 atm": "N2_20", "O₂ 20 atm": "O2_20"}
# Hauser 1998 2p->1s yields of N2, O2, Ne are the same measurements as Kirch 1999's 2p->1s entries (identical values):
# evaluated, but not counted twice in the fit.
DUPLICATE_SETS = {"ka_gas"}


def target_of(ds, it):
    if ds["id"] in _DS_TARGET:
        return _DS_TARGET[ds["id"]]
    if ds["id"] == "ka_solid":
        return _KA_SOLID[it["Z"]]
    if ds["id"] == "ka_gas":
        return _KA_GAS[it["Z"]]
    if ds["id"] == "gas_kn":
        return _KNIGHT[it["group"]]
    raise KeyError(ds["id"])


def settings(Z, a, p):
    st = recommended(Z)
    st = {k: v for k, v in st.items() if k != "why"}
    st["n0"] = N0
    st["ldist"] = {"kind": "modstat", "coef": [float(a)]}
    st["pop"] = {s: float(p) for s in st["shells"] if s != "1s"}
    return st


_RATES = {}


def rates(Z, A):
    if (Z, A) not in _RATES:
        st = settings(Z, 0.0, 0.3)
        _RATES[(Z, A)] = compute_rates(Z, A, N0, shells=tuple(st["shells"]), zstar=st["zstar"], Lrad=st["Lrad"],
                                       Laug=st["Laug"], penetration=st["penetration"], pen_mode=st["pen_mode"],
                                       pen_ycut=st["pen_ycut"])
    return _RATES[(Z, A)]


def cascade(Z, A, a, p):
    st = settings(Z, a, p)
    return run_cascade(rates(Z, A), N0, initial_l(N0, "modstat", (a,)), gammaK_eV=st["gammaK"], lmode="const", pop=st["pop"])


def members(datasets):
    """target key -> list of (dataset, [item indices])."""
    out = {}
    for ds in datasets:
        for i, it in enumerate(ds["items"]):
            k = target_of(ds, it)
            lst = out.setdefault(k, [])
            if not lst or lst[-1][0] is not ds:
                lst.append((ds, []))
            lst[-1][1].append(i)
    return out


def dataset_values(ds, res_by_target):
    """Model values of all items of a data set, each item from its own target's cascade."""
    from .benchmarks import obs_value, normalize_values
    scale = ds.get("scale", 100.0); out = []
    for it in ds["items"]:
        res = res_by_target[target_of(ds, it)]
        num = obs_value(it["obs"], res, N0)
        out.append(scale * (num / obs_value(it["den"], res, N0) if it["den"] else num))
    return normalize_values(ds, out)


def _chi2_target(key, mem, a, p):
    lab, Z, A, phase, env = TARGETS[key]
    res = cascade(Z, A, a, p)
    c2 = 0.0; n = 0
    for ds, idx in mem:
        if ds["id"] in DUPLICATE_SETS:
            continue
        if any(target_of(ds, it) != key for it in ds["items"]):
            # mixed-target set (ka_solid): items are independent (no normalization), evaluate only ours
            from .benchmarks import obs_value
            scale = ds.get("scale", 100.0)
            for i in idx:
                it = ds["items"][i]
                v = scale * (obs_value(it["obs"], res, N0) / obs_value(it["den"], res, N0) if it["den"] else obs_value(it["obs"], res, N0))
                c2 += ((v - it["m"]) / it["e"]) ** 2; n += 1
        else:
            v = dataset_values(ds, {key: res})
            for i in idx:
                it = ds["items"][i]; c2 += ((v[i] - it["m"]) / it["e"]) ** 2; n += 1
    return c2, n


def _n_constraints(mem):
    n = 0
    for ds, idx in mem:
        if ds["id"] in DUPLICATE_SETS:
            continue
        n += len(idx) - (1 if ds.get("norm") else 0)
    return n


def fit_target(key, mem, p_fixed=None):
    from scipy.optimize import minimize
    lab, Z, A, phase, env = TARGETS[key]
    a_only = p_fixed is not None
    clipA = lambda x: float(np.clip(x, *A_BOUNDS)); clipP = lambda x: float(np.clip(x, *P_BOUNDS))
    if a_only:
        f = lambda x: _chi2_target(key, mem, clipA(x[0]), p_fixed)[0]
        grid = [(g,) for g in np.linspace(-0.4, 0.4, 9)]
    else:
        f = lambda x: _chi2_target(key, mem, clipA(x[0]), clipP(x[1]))[0]
        grid = [(ga, gp) for ga in np.linspace(-0.5, 0.5, 6) for gp in (0.0, 0.1, 0.3, 0.6, 1.0)]
    x0 = min(grid, key=lambda x: f(np.array(x)))
    r = minimize(f, np.array(x0), method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-3, "maxiter": 400})
    x = r.x.copy(); x[0] = clipA(x[0])
    if not a_only:
        x[1] = clipP(x[1])
    c2, npts = _chi2_target(key, mem, x[0], p_fixed if a_only else x[1])
    k = 1 if a_only else 2
    nu = _n_constraints(mem) - k
    # parameter errors from the chi2 curvature (Delta chi2 = 1), inflated by sqrt(chi2/nu) when chi2/nu > 1
    err = _errors(f, x, a_only)
    infl = float(np.sqrt(c2 / nu)) if nu > 0 and c2 > nu else 1.0
    a_err = err[0] * infl if err[0] is not None else None
    p_err = (err[1] * infl if err[1] is not None else None) if not a_only else None
    p_at_bound = (not a_only) and (x[1] <= P_BOUNDS[0] + 1e-3 or x[1] >= P_BOUNDS[1] - 1e-3)
    l = np.arange(N0); P = initial_l(N0, "modstat", (x[0],))
    from scipy.stats import chi2 as C
    return {"key": key, "label": lab, "Z": Z, "A": A, "phase": phase, "env": env,
            "a": round(float(x[0]), 4), "a_err": None if a_err is None else round(a_err, 4),
            "p": round(float(p_fixed if a_only else x[1]), 4), "p_err": None if p_err is None else round(p_err, 4),
            "a_only": a_only, "p_at_bound": bool(p_at_bound), "mean_l": round(float(np.dot(l, P)), 3),
            "chi2": round(c2, 2), "N": npts, "nu": nu, "chi2_nu": round(c2 / nu, 2) if nu > 0 else None,
            "pval": float(f"{C.sf(c2, nu):.3g}") if nu > 0 else None,
            "datasets": sorted({ds["id"] for ds, _ in mem}), "gammaK": settings(Z, 0, 0)["gammaK"]}


def _errors(f, x, a_only):
    """sqrt(diag(2 H^-1)) from a finite-difference Hessian of chi2; None where not positive."""
    k = 1 if a_only else 2
    h = np.array([0.01, 0.02][:k]); f0 = f(x)
    H = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            ei = np.eye(k)[i] * h[i]; ej = np.eye(k)[j] * h[j]
            if i == j:
                H[i, i] = (f(x + ei) - 2 * f0 + f(x - ei)) / h[i] ** 2
            else:
                H[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h[i] * h[j])
    try:
        cov = 2 * np.linalg.inv(H)
        return [float(np.sqrt(cov[i, i])) if cov[i, i] > 0 else None for i in range(k)] + [None] * (2 - k)
    except np.linalg.LinAlgError:
        return [None, None]


def trend(rows, phase_set=("solid", "liquid")):
    """Weighted straight-line fits a(ln Z) and p(ln Z) over the condensed targets with both parameters fitted.
    Returns {name: {c0, c1, cov, chi2, nu}} for y = c0 + c1 ln Z."""
    out = {}
    use = [r for r in rows if r["phase"] in phase_set and not r["a_only"]]
    for name, en in (("a", "a_err"), ("p", "p_err")):
        pts = [(r["Z"], r[name], r[en]) for r in use if r[en] and not (name == "p" and r["p_at_bound"])]
        if len(pts) < 3:
            continue
        Zs, y, e = map(np.array, zip(*pts))
        W = 1 / e ** 2; X = np.vstack([np.ones_like(Zs), np.log(Zs)]).T
        cov = np.linalg.inv(X.T @ (W[:, None] * X)); c = cov @ X.T @ (W * y)
        r_ = y - X @ c; c2 = float(np.sum(W * r_ ** 2)); nu = len(y) - 2
        s = max(1.0, c2 / nu) if nu > 0 else 1.0                  # scale for scatter beyond the errors
        out[name] = {"c0": float(c[0]), "c1": float(c[1]), "cov": (cov * s).tolist(), "chi2": round(c2, 2), "nu": nu,
                     "n": len(y), "targets": [r["key"] for r in use]}
    return out


def fit_all(datasets, verbose=False):
    mem = members(datasets)
    rows = {}
    multi = [k for k in mem if _n_constraints(mem[k]) >= 2]
    for k in multi:
        t = time.time(); rows[k] = fit_target(k, mem[k])
        if verbose:
            print(k, rows[k]["a"], rows[k]["p"], rows[k]["chi2"], rows[k]["nu"], f"{time.time() - t:.0f}s", flush=True)
    # single-point targets: p interpolated in ln Z between the fitted condensed targets (flat beyond the ends)
    cond = sorted((r["Z"], r["p"]) for r in rows.values() if r["phase"] in ("solid", "liquid"))
    zs = sorted({z for z, _ in cond}); ps = [float(np.mean([q for z2, q in cond if z2 == z])) for z in zs]
    for k in mem:
        if k not in rows:
            Z = TARGETS[k][1]
            pf = float(np.interp(np.log(Z), np.log(zs), ps)) if zs else 0.3
            rows[k] = fit_target(k, mem[k], p_fixed=round(pf, 4))
            if verbose:
                print(k, "a-only", rows[k]["a"], rows[k]["p"], rows[k]["chi2"], flush=True)
    order = sorted(rows.values(), key=lambda r: ({"solid": 0, "liquid": 1, "gas": 2}[r["phase"]], r["Z"], r["key"]))
    # per-dataset values with every item taken from its target's fit
    res = {k: cascade(r["Z"], r["A"], r["a"], r["p"]) for k, r in rows.items()}
    per_ds = {ds["id"]: dataset_values(ds, res) for ds in datasets}
    return {"targets": order, "trend": trend(order), "per_dataset": per_ds, "n0": N0,
            "model": "P(l) ~ (2l+1) exp(a l) at n0 = 18; K refilling at the natural K width; L/M Auger x p; exact penetration"}
