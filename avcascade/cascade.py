"""Muonic cascade in the Akylas-Vogel (AV) scheme.

Bookkeeping (Akylas 1978, Sec. 5.1; Vogel 1980, Sec. II-III):
- Muon states (n, l); fine-structure doublets populated statistically (lines split afterwards, Akylas Eq. A.6).
- Electrons of the Z-1 atom, K, L, M subshells, hydrogenic with effective charges Z*, tabulated binding energies.
- K shell treated "correctly" with an external refilling width Gamma_K (Vogel PRA 8, 2292 (1973)): the muon state is
  extended by the number of K holes h = 0, 1, 2; a K Auger transition raises h by one, refilling is a competing
  process (n, l, h) -> (n, l, h-1) with rate h Gamma_K / hbar.
- L and M shells: either a constant population factor (Vogel's pop(L) = 0.3: all L rates multiplied by 0.3), or
  "depletion" (Akylas 'Depletion of electronic shells: YES' = no refilling): the mean electron number of each subshell
  is carried along the cascade and reduced by one on each Auger emission from that subshell, or "full" (instant refill).
- Auger and radiative rates from rates.py: E1..E_Lrad radiative; E0..E_Laug Auger with or without penetration.
The cascade only goes down in n, so arrival probabilities are accumulated in one pass from n0 to 1.
"""
import hashlib, json, os, pickle, time
from math import exp
import numpy as np
from sympy.physics.wigner import wigner_6j

from .atomdata import (SUBSHELLS, HBAR_EVS, ROOT, SYM, occupancy, binding_keV, zstar_vogel, level_table, l_energies)
from .rates import MuonGrid, radiative_rates, auger_rates_subshell
from . import rates as RT

GRID_DEFAULT = {"hfac": 1.0, "rfac": 1.0, "kin": "nr", "mu": "reduced", "econt": "pair"}

CACHE = os.path.join(ROOT, "data", "cache")

# Akylas Fig. 2.11 (Fe, Z = 26): Z* of each subshell in the muon region (n1 ~ 10-14); used, scaled by Z/26, as the
# default for the M shell (Vogel gives no M-shell prescription).
AKYLAS_FE_ZSTAR = {"1s": 25.7, "2s": 22.5, "2p": 23.0, "3s": 15.0, "3p": 19.8, "3d": 16.0}


def default_zstar(Z, sub, scheme="vogel"):
    if scheme == "akylas_fe":
        return AKYLAS_FE_ZSTAR[sub] * Z / 26.0
    z = zstar_vogel(Z, sub)
    return z if z is not None else AKYLAS_FE_ZSTAR[sub] * Z / 26.0


# ------------------------------------------------------------------------------------------------ rate tables
def rate_key(d):
    return hashlib.sha1(json.dumps(d, sort_keys=True).encode()).hexdigest()[:16]


def compute_rates(Z, A, nmax, shells=("1s", "2s", "2p"), zstar=None, binding=None, Lrad=2, Laug=2,
                  penetration=True, pen_mode="av", pen_ycut=0.0, energies="mudirac", use_cache=True):
    """Radiative and per-electron Auger rates for all (n1,l1)->(n2,l2), n1 <= nmax. Cached on disk."""
    zstar = dict(zstar or {}); binding = dict(binding or {})
    info = {"Z": Z, "A": A, "nmax": nmax, "Lrad": Lrad, "Laug": Laug, "penetration": penetration,
            "pen_mode": pen_mode, "pen_ycut": pen_ycut, "energies": energies, "shells": {},
            "levels_version": "neutral-v1" if energies == "mudirac" else ""}
    grid = {k: v for k, v in RT.GRID.items() if GRID_DEFAULT.get(k) != v}
    if grid:                                  # non-default rate grid (AV-compatible switches): own cache entry
        info["grid"] = grid
    for s in shells:
        zs = zstar.get(s) or default_zstar(Z, s)
        B = binding.get(s)
        note = "input"
        if B is None:
            B, note = binding_keV(Z - 1, s)
            if B is None:                     # not tabulated (outer 3d of light atoms): nominal 5 eV
                B, note = 0.005, "nominal 5 eV (not tabulated)"
        info["shells"][s] = {"zstar": round(float(zs), 4), "B_keV": float(B), "B_note": note}
    key = rate_key(info)
    path = os.path.join(CACHE, f"{SYM[Z]}{A}_n{nmax}_{key}.pkl")
    if use_cache and os.path.exists(path):
        with open(path, "rb") as f:
            return pickle.load(f)
    t0 = time.time()
    levels, lnote = level_table(Z, A, nmax, energies)
    El = l_energies(levels, nmax)
    mg = MuonGrid(Z, A, nmax)
    rad = radiative_rates(Z, A, El, mg, Lmax=Lrad)
    aug = {}
    for s in shells:
        name, ne, le, _ = next(x for x in SUBSHELLS if x[0] == s)
        sh = info["shells"][s]
        aug[s] = auger_rates_subshell(Z, A, El, mg, (name, ne, le), sh["zstar"], sh["B_keV"], Lmax=Laug,
                                      penetration=penetration, pen_ycut=pen_ycut, pen_mode=pen_mode)
    out = {"info": info, "levels": levels, "levels_note": lnote, "El": El, "rad": rad, "aug": aug,
           "seconds": round(time.time() - t0, 1)}
    if use_cache:
        os.makedirs(CACHE, exist_ok=True)
        with open(path, "wb") as f:
            pickle.dump(out, f)
    return out


# ------------------------------------------------------------------------------------------------ initial l
def initial_l(n0, kind, coef=()):
    """Normalized initial distribution over l at n0.
    vogel:      P(l) = a + b l + c l^2                         (Vogel 1980, Tables I-VI)
    quadratic:  P(l) ~ 1 + a l + b l^2                         (Akylas 1978, Fe fit, Fig. 4.1)
    modstat:    P(l) ~ (2l+1) exp(a l)                         (modified statistical; Akylas Tl fit)
    statistical: P(l) ~ 2l+1"""
    l = np.arange(n0, dtype=float)
    if kind == "vogel":
        a, b, c = coef; P = a + b * l + c * l * l
    elif kind == "quadratic":
        a, b = coef; P = 1 + a * l + b * l * l
    elif kind == "modstat":
        (a,) = coef; P = (2 * l + 1) * np.exp(a * l)
    elif kind == "statistical":
        P = 2 * l + 1
    else:
        raise ValueError(kind)
    P = np.clip(P, 0, None)
    return P / P.sum()


# ------------------------------------------------------------------------------------------------ cascade
def run_cascade(R, n0, ldist, gammaK_eV=0.1, lmode="const", pop=None, shells=None):
    """R: output of compute_rates (nmax >= n0). ldist: array over l at n0.
    lmode: 'const' (rates x occupancy x pop factor), 'deplete' (mean numbers carried, no refill), 'full'.
    pop: {subshell: factor} for 'const' mode, e.g. Vogel {'2s': 0.3, '2p': 0.3}.
    Returns dict with line intensities per muon and diagnostics."""
    Z = R["info"]["Z"]
    shells = list(shells or R["aug"].keys())
    occ0 = occupancy(Z - 1)
    pop = pop or {}
    hasK = "1s" in shells
    others = [s for s in shells if s != "1s"]
    GK = gammaK_eV / HBAR_EVS
    # per (n1,l1): list of (n2,l2, radiative total, {L: rad}, {shell: auger per electron})
    chan = {}
    keys = set(R["rad"]) | set().union(*[set(R["aug"][s]) for s in shells])
    for (n1, l1, n2, l2) in keys:
        if n1 > n0:
            continue
        rad = R["rad"].get((n1, l1, n2, l2), {})
        au = {s: sum(R["aug"][s].get((n1, l1, n2, l2), {}).values()) for s in shells}
        if "aug_h1" in R:   # K rate for the second K electron (one K hole present)
            au["1s_h1"] = sum(R["aug_h1"].get((n1, l1, n2, l2), {}).values())
        chan.setdefault((n1, l1), []).append((n2, l2, sum(rad.values()), rad, au))
    P = {}                      # (n,l,h) -> probability of passing through (arrivals + refill from h+1)
    Pin = {}                    # (n,l,h) -> arrival probability from above (no refill), for diagnostics
    Nm = {}                     # (n,l,h) -> {shell: probability-weighted electron number} (deplete mode)
    for l, p in enumerate(ldist):
        if p > 0:
            P[(n0, l, 0)] = p; Pin[(n0, l, 0)] = p
            Nm[(n0, l, 0)] = {s: p * occ0[s] for s in others}
    lines = {}                  # (n1,l1,n2,l2) -> intensity per muon (radiative)
    lines_L = {}                # (n1,l1,n2,l2,L) -> intensity
    nAuger = {s: 0.0 for s in shells}; nRad = 0.0; nRefill = 0.0
    stats = {}                  # (n,l) -> dict of diagnostics
    flows = {}                  # (n1,l1,n2,l2,channel) -> probability per muon; channel rad | augK | augLM
    for n in range(n0, 0, -1):
        for l in range(n):
            arr_nl = 0.0; NK_nl = 0.0; Nsh = {s: 0.0 for s in others}
            for h in (2, 1, 0):
                p = P.get((n, l, h), 0.0)
                if p <= 0:
                    continue
                if lmode == "deplete":
                    Ncur = {s: Nm[(n, l, h)][s] / p for s in others}
                elif lmode == "full":
                    Ncur = {s: float(occ0[s]) for s in others}
                else:
                    Ncur = {s: occ0[s] * pop.get(s, 1.0) for s in others}
                outs = []                    # (target, rate, kind, shell, (n2,l2), radL)
                for (n2, l2, rt, radL, au) in chan.get((n, l), []):
                    if rt > 0:
                        outs.append(((n2, l2, h), rt, "rad", None, (n2, l2), radL))
                    kr = au.get("1s_h1", au.get("1s", 0)) if h == 1 else au.get("1s", 0)
                    if hasK and h < 2 and kr > 0:
                        outs.append(((n2, l2, h + 1), (2 - h) * kr * pop.get("1s", 1.0), "aug", "1s", (n2, l2), None))
                    for s in others:
                        if au.get(s, 0) > 0 and Ncur[s] > 0:
                            outs.append(((n2, l2, h), Ncur[s] * au[s], "aug", s, (n2, l2), None))
                if h > 0 and GK > 0:
                    outs.append(((n, l, h - 1), h * GK, "refill", None, None, None))
                tot = sum(o[1] for o in outs)
                pin = Pin.get((n, l, h), 0.0)
                arr_nl += pin; NK_nl += pin * (2 - h)
                for s in others:
                    Nsh[s] += pin * Ncur[s]
                if tot <= 0:
                    continue
                for (tgt, rate, kind, s, nl2, radL) in outs:
                    f = p * rate / tot
                    P[tgt] = P.get(tgt, 0.0) + f
                    if kind != "refill":
                        Pin[tgt] = Pin.get(tgt, 0.0) + f
                    if lmode == "deplete":
                        d = Nm.setdefault(tgt, {x: 0.0 for x in others})
                        for x in others:
                            d[x] += f * (Ncur[x] - (1.0 if (kind == "aug" and s == x) else 0.0))
                    if kind != "refill":
                        ch = "rad" if kind == "rad" else ("augK" if s == "1s" else "augLM")
                        kf = (n, l) + nl2 + (ch,)
                        flows[kf] = flows.get(kf, 0.0) + f
                    if kind == "rad":
                        k4 = (n, l) + nl2
                        lines[k4] = lines.get(k4, 0.0) + f
                        for L, rL in radL.items():
                            lines_L[k4 + (L,)] = lines_L.get(k4 + (L,), 0.0) + f * rL / sum(radL.values())
                        nRad += f
                    elif kind == "aug":
                        nAuger[s] += f
                    else:
                        nRefill += f
            if arr_nl > 0:
                stats[(n, l)] = {"arrival": arr_nl, "NK": NK_nl / arr_nl,
                                 "N": {s: Nsh[s] / arr_nl for s in others}}
    return {"lines": lines, "lines_L": lines_L, "stats": stats, "flows": flows, "nAuger": nAuger, "nRad": nRad,
            "nRefill": nRefill, "P1s": sum(v for k, v in P.items() if k[:2] == (1, 0)),
            "P2s": stats.get((2, 0), {}).get("arrival", 0.0)}


# ------------------------------------------------------------------------------------------------ outputs
def series(lines, n2, n1max, P2s=0.0):
    """Intensity of n -> n2 (summed over l1, l2) for n = n2+1 .. n1max.
    P2s: probability of ending in the 2s state; added to 2 -> 1 (AV convention: in the published AV tables every
    Lyman series sums to 100 %, i.e. the 2s population decays via 2s -> 2p -> 1s or 2s -> 1s and is counted as K-alpha)."""
    out = {2: P2s} if n2 == 1 else {}
    for (a, la, b, lb), v in lines.items():
        if b == n2:
            out[a] = out.get(a, 0.0) + v
    return {n: out.get(n, 0.0) for n in range(n2 + 1, n1max + 1)}


def fs_fractions(l1, l2, L):
    """Fractions of an (l1 -> l2, E_L) line going into each (j1, j2), statistical population of j1
    (Akylas Eq. A.6, energy dependence neglected). Returns {(j1, j2): fraction}."""
    from sympy import Rational
    h = Rational(1, 2)
    w = {}
    for j1 in ([l1 + h, l1 - h] if l1 else [h]):
        for j2 in ([l2 + h, l2 - h] if l2 else [h]):
            six = float(wigner_6j(j1, j2, L, l2, l1, h))
            w[(float(j1), float(j2))] = float((2 * j1 + 1) * (2 * j2 + 1)) * six * six
    s = sum(w.values())
    return {k: v / s for k, v in w.items()} if s > 0 else {}


def fine_lines(R, res):
    """j-resolved lines {(n1,l1,j1,n2,l2,j2): (E_keV, intensity)}."""
    lev = R["levels"]
    out = {}
    for (n1, l1, n2, l2, L), I in res["lines_L"].items():
        for (j1, j2), fr in fs_fractions(l1, l2, L).items():
            k = (n1, l1, j1, n2, l2, j2)
            E = lev[(n1, l1, j1)] - lev[(n2, l2, j2)]
            e0, i0 = out.get(k, (E, 0.0))
            out[k] = (E, i0 + I * fr)
    return out
