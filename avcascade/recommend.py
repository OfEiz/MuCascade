"""Recommended (default) cascade settings for a muonic atom of charge Z, with the reason for each choice.

Nothing here is fitted to the intensities being predicted; each value is either a physical input (tabulated K width,
binding energies, MuDirac levels) or the choice the published AV calculations made, stated as such.
"""
import csv, os
from .atomdata import ROOT, SUBSHELLS, occupancy, binding_keV, SYM
from .cascade import default_zstar

# Modified-statistical slope a in P(l) ~ (2l+1) exp(a l) equivalent to the published AV initial distributions (same
# mean l): Vogel 1980 Na 0.046, Mg 0.037, Al 0.020, P -0.014, S -0.005, Cl 0.058; Akylas Tl 0.044. Median 0.037.
# (Akylas' Fe fit, a = -0.16, is the outlier.)
AV_MODSTAT_A = {"Na": 0.046, "Mg": 0.037, "Al": 0.020, "P": -0.014, "S": -0.005, "Cl": 0.058, "Tl": 0.044}
REC_A = 0.04
REC_N0 = 18


def k_width_eV(Zatom):
    """Natural K-level width (eV) of the neutral atom Zatom (data/k_width_xraylib.csv), or None."""
    with open(os.path.join(ROOT, "data", "k_width_xraylib.csv")) as f:
        rows = [r for r in f if not r.startswith("#")]
    for r in csv.DictReader(rows):
        if int(r["Z"]) == Zatom:
            return float(r["width_eV"])
    return None


def recommended(Z):
    occ = occupancy(Z - 1)
    shells = [s for s, n, l, full in SUBSHELLS if occ.get(s, 0) > 0 and (n <= 2 or Z > 18)]
    gk = k_width_eV(Z - 1)
    return {
        "n0": REC_N0,
        "ldist": {"kind": "modstat", "coef": [REC_A]},
        "shells": shells,
        "zstar": {s: round(default_zstar(Z, s), 3) for s in shells},
        "lmode": "const",
        "pop": {s: 0.3 for s in shells if s != "1s"},
        "gammaK": gk if gk is not None else 0.1,
        "Lrad": 2, "Laug": 2, "penetration": True, "pen_mode": "exact", "pen_ycut": 0.0,
        "why": {
            "n0": "Akylas started at n0 = 18 (Vogel 17). Above n ~ 14 the result depends on n0 only through the initial "
                  "l distribution, which is adjusted at the same time.",
            "ldist": f"(2l+1) exp(a l) with a = {REC_A}: the median of the published AV fits expressed in this form "
                     "(Na 0.046, Mg 0.037, Al 0.020, P -0.014, S -0.005, Cl 0.058, Tl 0.044; Fe -0.16 is an outlier). "
                     "It is a starting guess: the true distribution depends on the capture and is fitted to data.",
            "shells": "K and L for Z <= 18 (as Vogel), K, L and M above (as Akylas). Occupancies of the neutral Z-1 atom.",
            "zstar": "Vogel's rules: K 0.975 Z, L 0.95 Z - 2.5; M from Akylas' Fe values scaled by Z/26.",
            "lmode": "Constant population factor 0.3 on the L (and M) Auger rates: Vogel's effective value for the "
                     "partly refilled L shell during the cascade. It is a fitted parameter, but tested against the "
                     "Na-Cl data it beats the mechanistic alternative (depletion without refilling): chi2 vs experiment "
                     "P 73 vs 137, S 16 vs 66, Cl 9 vs 28 (Al 82 vs 86, Mg 101 vs 71).",
            "gammaK": (f"Natural K width of the neutral Z-1 atom ({SYM[Z - 1]}, {gk} eV; xraylib table): the rate at which "
                       "a K hole is refilled by the atom's own electrons. AV fitted smaller values for Na-Cl (0.06-0.4 eV)."
                       if gk is not None else "No tabulated K width for this Z; 0.1 eV."),
            "rates": "E1 and E2 radiative; E0 (penetration only), E1 and E2 Auger; penetration of the electron through "
                     "the muon orbit computed by exact quadrature with no cutoff. E3 changes intensities by < 1 % "
                     "(Akylas Table 2.1).",
        },
    }
