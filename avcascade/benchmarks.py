"""Benchmark runs: this Python AV implementation vs the published AV-code results and vs experiment."""
import json, math, os, sys, time
import numpy as np
from .cascade import compute_rates, run_cascade, initial_l, series, AKYLAS_FE_ZSTAR
from .benchmark_data import VOGEL, VOGEL_FIG2, VOGEL_FIG4, AKYLAS_T21, AKYLAS_FE, AKYLAS_TL
from .cascade import fs_fractions, default_zstar
from .atomdata import ROOT

VOGEL_SETTINGS = dict(shells=("1s", "2s", "2p"), Lrad=2, Laug=2, penetration=True, pen_mode="av", pen_ycut=0.0,
                      lmode="const", pop={"2s": 0.3, "2p": 0.3}, energies="mudirac")


def group_value(ser_n2, key, n0):
    if isinstance(key, tuple):
        lo, hi = key
        return sum(v for n, v in ser_n2.items() if n >= lo and n <= (hi if hi else n0))
    return ser_n2.get(key, 0.0)


def keystr(k):
    if isinstance(k, tuple):
        return f"{k[0]}+" if k[1] is None else f"{k[0]}-{k[1]}"
    return str(k)


def vogel_case(el, **over):
    d = VOGEL[el]; s = {**VOGEL_SETTINGS, **over}
    R = compute_rates(d["Z"], d["A"], d["n0"], shells=s["shells"], Lrad=s["Lrad"], Laug=s["Laug"],
                      penetration=s["penetration"], pen_mode=s["pen_mode"], pen_ycut=s["pen_ycut"], energies=s["energies"])
    ld = initial_l(d["n0"], "vogel", d["coef"])
    res = run_cascade(R, d["n0"], ld, gammaK_eV=d["gammaK"], lmode=s["lmode"], pop=s["pop"])
    ser = {n2: {n: 100 * v for n, v in series(res["lines"], n2, d["n0"], res["P2s"]).items()} for n2 in (1, 2, 3, 4)}
    rows = []
    for n2 in (1, 2, 3, 4):
        keys = set(d["calc"].get(n2, {})) | set(d["expt"].get(n2, {}))
        for k in sorted(keys, key=lambda k: k[0] if isinstance(k, tuple) else k):
            e = d["expt"].get(n2, {}).get(k)
            rows.append({"n2": n2, "n1": keystr(k), "ours": round(group_value(ser[n2], k, d["n0"]), 4),
                         "calc": d["calc"].get(n2, {}).get(k), "expt": e[0] if e else None, "err": e[1] if e else None})
    fig2 = {n: round(res["stats"][(n, n - 1)]["NK"], 3) for n in range(1, 15) if (n, n - 1) in res["stats"]}
    return {"element": el, "Z": d["Z"], "A": d["A"], "params": {"n0": d["n0"], "P(l)": "a+bl+cl^2", "coef": d["coef"],
            "gammaK_eV": d["gammaK"], "coef_note": d.get("coef_note"), **{k: v for k, v in s.items() if k != "shells"}, "shells": list(s["shells"])},
            "rows": rows, "summary": summarize(rows), "vogel_chi2": d["chi2"], "NK_circular": fig2,
            "NK_vogel_fig2": VOGEL_FIG2.get(el), "nAuger": {k: round(float(v), 3) for k, v in res["nAuger"].items()},
            "nRad": round(res["nRad"], 3), "P2s": round(res["P2s"], 4), "rates_note": R["levels_note"]}


def summarize(rows, cmin=0.5):
    c2o = c2v = 0.0; nexp = 0; dev = []
    for r in rows:
        if r["expt"] is not None and r["err"]:
            c2o += ((r["ours"] - r["expt"]) / r["err"]) ** 2; nexp += 1
            if r["calc"] is not None:
                c2v += ((r["calc"] - r["expt"]) / r["err"]) ** 2
        if r["calc"] is not None and r["calc"] >= cmin:
            dev.append(r["ours"] / r["calc"] - 1)
    dev = np.array(dev)
    return {"chi2_ours_vs_expt": round(c2o, 1), "chi2_published_vs_expt": round(c2v, 1), "n_expt": nexp,
            "n_code_compare": int(len(dev)), "rms_rel_dev_vs_published": round(float(np.sqrt(np.mean(dev ** 2))) if len(dev) else 0, 4),
            "max_rel_dev_vs_published": round(float(np.max(np.abs(dev))) if len(dev) else 0, 4),
            "median_rel_dev_vs_published": round(float(np.median(np.abs(dev))) if len(dev) else 0, 4),
            "n_within_10pct": int(np.sum(np.abs(dev) < 0.1))}


def akylas_fe_case(**over):
    d = AKYLAS_FE
    s = dict(shells=("1s", "2s", "2p", "3s", "3p", "3d"), Lrad=2, Laug=d["Laug"], penetration=True, pen_mode="av",
             pen_ycut=d["pen_ycut"], lmode=d["lmode"], zstar=dict(AKYLAS_FE_ZSTAR), gammaK=d["gammaK"])
    s.update(over)
    R = compute_rates(d["Z"], d["A"], d["n0"], shells=s["shells"], zstar=s["zstar"], Lrad=s["Lrad"], Laug=s["Laug"],
                      penetration=s["penetration"], pen_mode=s["pen_mode"], pen_ycut=s["pen_ycut"])
    ld = initial_l(d["n0"], *d["ldist"])
    res = run_cascade(R, d["n0"], ld, gammaK_eV=s["gammaK"], lmode=s["lmode"], pop=s.get("pop"))
    rows = []
    for n2, ser in d["series"].items():
        ours = series(res["lines"], n2, d["n0"], res["P2s"])
        for n1, v in ser.items():
            rows.append({"n2": n2, "n1": str(n1), "ours": round(100 * ours[n1], 4), "calc": v["calc"],
                         "expt": v["expt"][0], "err": v["expt"][1]})
    return {"element": "Fe", "Z": 26, "A": 56, "params": {"n0": d["n0"], "P(l)": "1+al+bl^2", "coef": d["ldist"][1],
            **{k: v for k, v in s.items() if k != "shells"}, "shells": list(s["shells"])}, "rows": rows,
            "summary": summarize(rows), "published_chi2": d["chi2"],
            "NK_circular": {n: round(res["stats"][(n, n - 1)]["NK"], 3) for n in range(1, 16) if (n, n - 1) in res["stats"]},
            "N_circular": {n: {k: round(v, 2) for k, v in res["stats"][(n, n - 1)]["N"].items()} for n in range(1, 19) if (n, n - 1) in res["stats"]},
            "nAuger": {k: round(float(v), 3) for k, v in res["nAuger"].items()}, "nRad": round(res["nRad"], 3)}


def line_name(comps):
    out = []
    for c in comps:
        if c[0] == "n":
            out.append(f"n={c[1]}->{c[2]}")
        elif isinstance(c[0], str):
            out.append(c[0])
        else:
            L = "spdfghik"
            j = lambda x: f"{int(2 * x)}/2"
            out.append(f"{c[0]}{L[c[1]]}{j(c[2])}->{c[3]}{L[c[4]]}{j(c[5])}" + (" (E2)" if c[6] == 2 else ""))
    return " + ".join(out)


def akylas_tl_case(**over):
    d = AKYLAS_TL
    shells = ("1s", "2s", "2p", "3s", "3p", "3d")
    s = dict(shells=shells, Lrad=2, Laug=d["Laug"], penetration=True, pen_mode="av", pen_ycut=d["pen_ycut"],
             lmode=d["lmode"], zstar={x: default_zstar(81, x, "akylas_fe") for x in shells}, gammaK=d["gammaK"])
    s.update(over)
    R = compute_rates(d["Z"], d["A"], d["n0"], shells=s["shells"], zstar=s["zstar"], Lrad=s["Lrad"], Laug=s["Laug"],
                      penetration=s["penetration"], pen_mode=s["pen_mode"], pen_ycut=s["pen_ycut"])
    ld = initial_l(d["n0"], *d["ldist"])
    res = run_cascade(R, d["n0"], ld, gammaK_eV=s["gammaK"], lmode=s["lmode"])
    # j-resolved, multipole-resolved intensities
    fl = {}
    for (n1, l1, n2, l2, L), I in res["lines_L"].items():
        for (j1, j2), fr in fs_fractions(l1, l2, L).items():
            fl[(n1, l1, j1, n2, l2, j2, L)] = fl.get((n1, l1, j1, n2, l2, j2, L), 0.0) + I * fr
    nsum = {}
    for (n1, l1, n2, l2), I in res["lines"].items():
        nsum[(n1, n2)] = nsum.get((n1, n2), 0.0) + I
    rows = []
    for comps, obs, err, fit in d["lines"]:
        v = 0.0
        for c in comps:
            if c[0] == "n":
                v += nsum.get((c[1], c[2]), 0.0)
            elif c[0] == "2s-2p1/2":
                v += res["P2s"]
            else:
                v += sum(I for k, I in fl.items() if k[:6] == c[:6] and (c[6] is None or k[6] == c[6]))
        rows.append({"line": line_name(comps), "ours": round(100 * v, 4), "calc": fit, "expt": obs, "err": err})
    return {"element": "Tl", "Z": 81, "A": 205, "params": {"n0": d["n0"], "P(l)": "(2l+1)exp(al)", "coef": d["ldist"][1],
            **{k: v for k, v in s.items() if k != "shells"}, "shells": list(shells)}, "rows": rows,
            "summary": summarize(rows), "published_chi2": d["chi2"], "P2s": round(res["P2s"], 4),
            "nAuger": {k: round(float(v), 3) for k, v in res["nAuger"].items()}, "nRad": round(res["nRad"], 3),
            "levels_note": R["levels_note"]}


# ------------------------------------------------------------------------------------------- experiment benchmarks
_RUNS = {}


def model_run(Z, A, st):
    """Cascade for one parameter set (dict as recommend.recommended / expdata *_params). Cached per process."""
    key = json.dumps([Z, A, {k: (list(v) if isinstance(v, tuple) else v) for k, v in st.items() if k != "why"}], sort_keys=True, default=str)
    if key not in _RUNS:
        n0 = st["n0"]; ld = st["ldist"]
        kind, coef = (ld["kind"], ld["coef"]) if isinstance(ld, dict) else ld
        R = compute_rates(Z, A, n0, shells=tuple(st["shells"]), zstar=st.get("zstar"), Lrad=st["Lrad"], Laug=st["Laug"],
                          penetration=st["penetration"], pen_mode=st["pen_mode"], pen_ycut=st["pen_ycut"])
        res = run_cascade(R, n0, initial_l(n0, kind, tuple(coef)), gammaK_eV=st["gammaK"], lmode=st["lmode"], pop=st.get("pop") or {})
        _RUNS[key] = (R, res, n0)
    return _RUNS[key]


def tl_value(comps, res):
    """Akylas Table 4.3 line group: n -> n' sums, j-resolved components (optionally one multipole), 2s -> 2p1/2."""
    fl = res.setdefault("_fl", {})
    if not fl:
        for (n1, l1, n2, l2, L), I in res["lines_L"].items():
            for (j1, j2), fr in fs_fractions(l1, l2, L).items():
                fl[(n1, l1, j1, n2, l2, j2, L)] = fl.get((n1, l1, j1, n2, l2, j2, L), 0.0) + I * fr
    v = 0.0
    for c in comps:
        if c[0] == "n":
            v += sum(I for (a, la, b, lb), I in res["lines"].items() if a == c[1] and b == c[2])
        elif c[0] == "2s-2p1/2":
            v += res["P2s"]
        else:
            v += sum(I for k, I in fl.items() if k[:6] == c[:6] and (c[6] is None or k[6] == c[6]))
    return v


def obs_value(o, res, n0):
    t = o[0]
    if t == "T":
        v = res["lines"].get(tuple(o[1:]), 0.0)
        return v + (res["P2s"] if tuple(o[1:]) == (2, 1, 1, 0) else 0.0)
    if t == "S":
        return series(res["lines"], o[2], n0, res["P2s"]).get(o[1], 0.0) if o[1] <= n0 else 0.0
    if t == "Sge":
        ser = series(res["lines"], o[2], n0, res["P2s"])
        return sum(v for n, v in ser.items() if n >= o[1])
    if t == "sum":
        return sum(obs_value(x, res, n0) for x in o[1])
    if t == "TL":
        return tl_value(o[1], res)
    raise ValueError(o)


def chi2_stats(m, e, model, nu):
    from scipy.stats import chi2 as C
    c2 = float(sum(((a - b) / s) ** 2 for a, b, s in zip(m, model, e)))
    return {"chi2": round(c2, 2), "N": len(m), "nu": nu, "chi2_nu": round(c2 / nu, 2) if nu > 0 else None,
            "p": float(f"{C.sf(c2, nu):.3g}") if nu > 0 else None}


def model_values(ds, res_of):
    """Model values of a data set's items; res_of(Z, A) -> (res, n0)."""
    scale = ds.get("scale", 100.0)
    out = []
    for it in ds["items"]:
        Z = it.get("Z") or ds["Z"]; A = it.get("A") or ds["A"]
        res, n0 = res_of(Z, A)
        num = obs_value(it["obs"], res, n0)
        out.append(scale * (num / obs_value(it["den"], res, n0) if it["den"] else num))
    return normalize_values(ds, out)


def normalize_values(ds, v):
    if not ds.get("norm") or any(x is None for x in v):
        return v
    lym = [x for x, it in zip(v, ds["items"]) if it["group"].startswith("Lyman")]
    return [100.0 * x / sum(lym) for x in v]


# l-distribution shape parameters refitted with this code (same functional form as the AV authors' fit)
def _shape(kind, coef):
    if kind == "vogel":                          # a + b l + c l^2, normalized: shape (b/a, c/a)
        a, b, c = coef; return [b / a, c / a]
    return list(coef)                            # quadratic (a, b) and modstat (a,) are already shape parameters


def _coef(kind, x):
    return (1.0, x[0], x[1]) if kind == "vogel" else tuple(x)


GK_LOG = (np.log(0.01), np.log(10.0))          # Gamma_K fitted within 0.01-10 eV


def refit(ds):
    """Refit the initial l distribution (shape only) with this code, all other settings as the AV authors' fit.
    Returns (settings, chi2 stats, model values). nu counts fit_k parameters, as for the AV fit."""
    from scipy.optimize import minimize
    st = ds["published"]; kind, coef0 = st["ldist"]
    m = np.array([it["m"] for it in ds["items"]]); e = np.array([it["e"] for it in ds["items"]])
    R, _, n0 = model_run(ds["Z"], ds["A"], st)
    ns = len(_shape(kind, coef0)); fitG = ds["fit_k"] > ns          # Gamma_K also adjusted (Vogel, Akylas Fe)
    def vals(x):
        P = initial_l(n0, kind, _coef(kind, x[:ns]))
        gK = float(np.exp(np.clip(x[ns], *GK_LOG))) if fitG else st["gammaK"]
        res = run_cascade(R, n0, P, gammaK_eV=gK, lmode=st["lmode"], pop=st.get("pop") or {})
        return model_values(ds, lambda Z, A: (res, n0))
    def chi2(x):
        v = np.array(vals(x)); return float(np.sum(((m - v) / e) ** 2)) if np.all(np.isfinite(v)) else 1e30
    x0 = np.array(_shape(kind, coef0) + ([np.log(st["gammaK"])] if fitG else [])); best = None
    for start in (x0, x0 * 0.5 + (np.r_[np.zeros(ns), [-0.7]] if fitG else 0), x0 * 1.5 + 1e-3 - (np.r_[np.zeros(ns), [0.5 * x0[ns]]] if fitG else 0)):
        r = minimize(chi2, start, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-4, "maxiter": 4000})
        if best is None or r.fun < best.fun:
            best = r
    coef = _coef(kind, best.x[:ns])
    if kind == "vogel":                           # back to Vogel's normalization sum_l P(l) = 1
        S = sum(coef[0] + coef[1] * l + coef[2] * l * l for l in range(n0)); coef = tuple(c / S for c in coef)
    nn = 1 if ds.get("norm") else 0
    st_r = dict(st, ldist=(kind, tuple(float(f"{c:.5g}") for c in coef)))
    if fitG:
        st_r["gammaK"] = float(f"{np.exp(np.clip(best.x[ns], *GK_LOG)):.4g}")
    return st_r, chi2_stats(m, e, vals(best.x), len(m) - nn - ds["fit_k"]), vals(best.x)


_REFITS = {}                                  # id -> refitted settings, for data sets that reuse another set's fit


def evaluate(ds):
    def values(settings_of):
        def res_of(Z, A):
            R, res, n0 = model_run(Z, A, settings_of(Z)); return res, n0
        return model_values(ds, res_of)
    normalize = lambda v: normalize_values(ds, v)
    m = [it["m"] for it in ds["items"]]; e = [it["e"] for it in ds["items"]]; N = len(m); nn = 1 if ds.get("norm") else 0
    out = {k: ds.get(k) for k in ("id", "source", "title", "Z", "A", "unit", "note", "via", "published_label", "fit_k")}
    out["norm"] = bool(ds.get("norm"))
    out["stats"] = {}
    pub = av = None
    if ds.get("published"):
        # our code is not evaluated at the AV authors' fitted parameters: those were fitted with the AV program's rates
        out["published_params"] = {k: (list(v) if isinstance(v, tuple) else v) for k, v in ds["published"].items()}
    ref = None
    if ds.get("published") and ds.get("fit_k"):
        st_r, out["stats"]["refit"], ref = refit(ds)
        out["refit_params"] = {"ldist": [st_r["ldist"][0], list(st_r["ldist"][1])], "gammaK": st_r["gammaK"]}
        _REFITS[ds["id"]] = st_r
    elif ds.get("refit_from") in _REFITS:          # same spectra as another set: its refit, nothing adjusted here
        st_r = _REFITS[ds["refit_from"]]; ref = values(lambda Z: st_r)
        out["stats"]["refit"] = chi2_stats(m, e, ref, N - nn)
        out["refit_params"] = {"ldist": [st_r["ldist"][0], list(st_r["ldist"][1])], "gammaK": st_r["gammaK"], "from": ds["refit_from"]}
    if all(it.get("av") is not None for it in ds["items"]):
        av = normalize([it["av"] for it in ds["items"]])
        out["stats"]["av_published"] = chi2_stats(m, e, av, N - nn - ds.get("fit_k", 0))
    if ds.get("published_chi2"):
        out["published_chi2_printed"] = ds["published_chi2"]
    out["rows"] = [{"label": it["label"], "group": it["group"], "Z": it.get("Z") or ds.get("Z"), "m": it["m"], "e": it["e"],
                    "ref": round(ref[i], 5) if ref else None, "av": round(av[i], 5) if av else None}
                   for i, it in enumerate(ds["items"])]
    return out


def fig4_check():
    """Vogel Fig. 4: Al (17,2) -> n', 2+dl Auger rates summed over n' (1e13 s^-1), Vogel's conventions:
    pop(L) = 0.3, E0 always with penetration, E1/E2 with or without penetration."""
    from .rates import MuonGrid, auger_rates_subshell
    from .atomdata import level_table, l_energies, binding_keV, occupancy
    Z, A = 13, 27; mg = MuonGrid(Z, A, 17); lev, _ = level_table(Z, A, 17); El = l_energies(lev, 17)
    occ = occupancy(Z - 1); pop = {"1s": 1.0, "2s": 0.3, "2p": 0.3}
    out = {}
    for mode in ("av", "exact"):
        for pen in (False, True):
            tot = {d: 0.0 for d in range(-2, 3)}; e0 = 0.0
            for sub, zs in [(("1s", 1, 0), 0.975 * Z), (("2s", 2, 0), 0.95 * Z - 2.5), (("2p", 2, 1), 0.95 * Z - 2.5)]:
                B = binding_keV(Z - 1, sub[0])[0]
                Au = auger_rates_subshell(Z, A, El, mg, sub, zs, B, Lmax=2, penetration=pen, pen_mode=mode)
                for (n1, l1, n2, l2), dd in Au.items():
                    if n1 == 17 and l1 == 2:
                        w = occ[sub[0]] * pop[sub[0]] / 1e13
                        tot[l2 - 2] += sum(dd.values()) * w; e0 += dd.get(0, 0.0) * w
            out[f"{mode}_{'pen' if pen else 'nopen'}"] = {"by_dl": {str(k): round(v, 2) for k, v in tot.items()}, "E0": round(e0, 2)}
    return {"ours": out, "vogel": {k: {str(a): b for a, b in v.items()} for k, v in VOGEL_FIG4.items()}}


def table21_check():
    """Akylas Table 2.1: subshell Auger rates at threshold relative to 1s (no penetration, full subshells)."""
    from .wavefunctions import u_hydrogenic, u_coulomb
    from .rates import threej0
    subs = {"1s": (1, 0, 2), "2s": (2, 0, 2), "2p": (2, 1, 6), "3s": (3, 0, 2), "3p": (3, 1, 6), "3d": (3, 2, 10)}
    h = 0.002; nr = int(400 / h); r = np.arange(nr) * h; rinv = np.zeros(nr); rinv[1:] = 1 / r[1:]; k = 1e-3
    def rate(L, sub, lf):
        n, l, occ = subs[sub]; ub = u_hydrogenic(n, l, 1.0, r)
        lfs = [lf] if lf is not None else [x for x in range(abs(l - L), l + L + 1) if (l + L + x) % 2 == 0]
        tot = 0.0
        for x in lfs:
            uf = u_coulomb(x, 1.0, np.array([k]), h, nr)[0]; g = uf * ub * rinv ** (L + 1); g[0] = 0
            tot += occ * (2 * x + 1) * threej0(l, L, x) ** 2 * np.trapezoid(g, dx=h) ** 2
        return tot
    rows = []
    for L, d in AKYLAS_T21.items():
        ref = rate(L, "1s", L)
        for (sub, lf), v in d.items():
            rows.append({"L": L, "subshell": sub, "l_cont": lf, "ours": float(f"{rate(L, sub, lf) / ref:.3e}"), "akylas": v})
    return rows


def to_json(o):
    if isinstance(o, dict):
        return {str(k): to_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_json(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


def add_target_fits(rep, datasets):
    """Per-target fit (avcascade.targets): parameter space, and each data set evaluated with its targets' fits.
    Degrees of freedom of a data set: N (minus 1 if normalized) minus the fitted parameters of its targets, each
    target's parameters shared among its data sets in proportion to the points it has there."""
    from . import targets as TG
    F = TG.fit_all(datasets)
    rows = {r["key"]: r for r in F["targets"]}
    mem = TG.members(datasets)
    tot = {k: sum(len(i) for d, i in v if d["id"] not in TG.DUPLICATE_SETS) for k, v in mem.items()}
    for ds, out in zip(datasets, rep["datasets"]):
        v = F["per_dataset"][ds["id"]]
        m = [it["m"] for it in ds["items"]]; e = [it["e"] for it in ds["items"]]
        nn = 1 if ds.get("norm") else 0
        k = 0.0
        if ds["id"] not in TG.DUPLICATE_SETS:
            cnt = {}
            for it in ds["items"]:
                t = TG.target_of(ds, it); cnt[t] = cnt.get(t, 0) + 1
            k = sum((1 if rows[t]["a_only"] else 2) * c / tot[t] for t, c in cnt.items())
        nu = len(m) - nn - k
        st = chi2_stats(m, e, v, nu)
        st["nu"] = round(nu, 2); st["chi2_nu"] = round(st["chi2"] / nu, 2) if nu > 0 else None
        if nu > 0:
            from scipy.stats import chi2 as C
            st["p"] = float(f"{C.sf(st['chi2'], nu):.3g}")
        out["stats"]["tfit"] = st
        out["targets"] = sorted({TG.target_of(ds, it) for it in ds["items"]})
        for r, x in zip(out["rows"], v):
            r["tf"] = round(x, 5)
    rep["param_space"] = {"targets": F["targets"], "trend": F["trend"], "n0": F["n0"], "model": F["model"],
                          "a_bounds": TG.A_BOUNDS, "p_bounds": TG.P_BOUNDS}


def build_report(path=None):
    t0 = time.time()
    from .expdata import DATASETS, SOURCES, REVIEWS
    rep = {"generated": time.strftime("%Y-%m-%d %H:%M"), "sources": SOURCES, "reviews": REVIEWS,
           "datasets": [evaluate(ds) for ds in DATASETS],
           "fig4": fig4_check(), "table21": table21_check()}
    add_target_fits(rep, DATASETS)
    rep["seconds"] = round(time.time() - t0, 1)
    rep = to_json(rep)
    path = path or os.path.join(ROOT, "data", "benchmarks.json")
    with open(path, "w") as f:
        json.dump(rep, f, indent=1)
    return rep


if __name__ == "__main__":
    rep = build_report()
    for d in rep["datasets"]:
        print(d["id"], {k: (v["chi2_nu"], v["p"]) for k, v in d["stats"].items()})
    print("written data/benchmarks.json in", rep["seconds"], "s")
