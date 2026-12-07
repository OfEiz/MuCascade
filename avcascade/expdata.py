"""Experimental muonic X-ray intensities used as benchmarks, keyed by the original experimental paper.

Observables (evaluated in benchmarks.evaluate):
  ("T", n, l, n2, l2)   one (n,l) -> (n2,l2) radiative line (2p -> 1s includes the 2s population, AV convention:
                        the 2s level empties through 2p into 1s)
  ("S", n, n2)          all n -> n2, summed over l
  ("Sge", n, n2)        all n' -> n2 with n' >= n (up to n0)
  ("TL", comps)         Tl line groups of Akylas Table 4.3 (see benchmarks.tl_value)
Each item: dict(label, group, obs, den (or None), m, e, av (published AV-code value or None), Z/A (optional override)).
Values are per 100 stopped muons unless the data set says otherwise.

Where a data set was transcribed from a secondary table, `via` names that table; the reference shown is always the
original measurement.
"""
from .benchmark_data import VOGEL, AKYLAS_FE, AKYLAS_TL

# Original experimental papers. url: verified DOI (or the only available source); filled from the verified list.
SOURCES = {
    "kaeser79na": {"cite": "Kaeser et al., Helv. Phys. Acta 52, 304 (1979)", "url": "https://doi.org/10.5169/seals-115033", "title": "Muonic sodium X-ray intensities in different compounds", "what": "muonic Na"},
    "kaeser79p": {"cite": "Kaeser et al., Helv. Phys. Acta 52, 238 (1979)", "url": "https://doi.org/10.5169/seals-115029", "title": "Muonic X-ray intensities in phosphorus- and selenium modifications", "what": "muonic P (red phosphorus)"},
    "schellenberg": {"cite": "L. Schellenberg, unpublished (private communication to P. Vogel)", "url": None,
                     "what": "muonic S in Na₂S", "note": "Never published by the experimenters; the only source is "
                     "Vogel, PRA 22, 1600 (1980), Table V."},
    "mausner77": {"cite": "Mausner et al., Phys. Rev. A 15, 479 (1977)", "url": "https://doi.org/10.1103/PhysRevA.15.479", "title": "Negative-muon capture in ionic compounds and some related elements", "what": "muonic Cl in CaCl₂"},
    "hartmann82": {"cite": "Hartmann et al., Z. Phys. A 305, 189 (1982)", "url": "https://doi.org/10.1007/BF01417434", "title": "Measurement of the muonic x-ray cascade in Mg, Al, In, Ho, and Au", "what": "muonic Mg and Al metal"},
    "hartmann76": {"cite": "Hartmann et al., Phys. Rev. Lett. 37, 331 (1976)", "url": "https://doi.org/10.1103/PhysRevLett.37.331", "title": "Measurement of the muonic X-ray cascade in metallic iron", "what": "muonic Fe metal"},
    "backe72": {"cite": "Backe et al., Nucl. Phys. A 189, 472 (1972)", "url": "https://doi.org/10.1016/0375-9474(72)90309-0", "title": "Study of X-rays and nuclear γ-rays in muonic thallium", "what": "muonic Tl"},
    "giffon81": {"cite": "Giffon et al., Phys. Rev. C 24, 241 (1981)", "url": "https://doi.org/10.1103/PhysRevC.24.241", "title": "μ⁻ partial capture rates in ¹⁰B, ¹²C, and ¹⁴N", "what": "2p→1s yields, solids", "note": "Attribution of the solid-target yields as given in Measday 2001, Table 3.6."},
    "hauser98": {"cite": "Hauser et al., Nucl. Instrum. Methods A 411, 389 (1998)", "url": "https://doi.org/10.1016/S0168-9002(98)00355-6", "title": "Absolute X-ray yields of light muonic atoms", "what": "2p→1s yields, gases"},
    "knight83": {"cite": "Knight et al., Phys. Rev. A 27, 2936 (1983)", "url": "https://doi.org/10.1103/PhysRevA.27.2936", "title": "Target-density effects in muonic-atom cascades", "what": "liquid Ar, liquid and gaseous N₂, O₂"},
    "kirch99": {"cite": "Kirch et al., Phys. Rev. A 59, 3375 (1999)", "url": "https://doi.org/10.1103/PhysRevA.59.3375", "title": "Muonic cascades in isolated low-Z atoms and molecules", "what": "N₂, O₂, Ne, CH₄ gas"},
}
REVIEWS = {
    "vogel80": {"cite": "P. Vogel, Phys. Rev. A 22, 1600 (1980)", "url": "https://doi.org/10.1103/PhysRevA.22.1600", "title": "Muonic cascade: general discussion and application to the third-row elements"},
    "akylas78": {"cite": "V. R. Akylas, PhD thesis, California Institute of Technology (1978)", "url": "https://doi.org/10.7907/7VND-MP91", "title": "Cascade of negative muons in atoms"},
    "measday01": {"cite": "D. F. Measday, Phys. Rep. 354, 243 (2001)", "url": "https://doi.org/10.1016/S0370-1573(01)00012-6", "title": "The nuclear physics of muon capture"},
}

T = lambda n, l, n2, l2: ("T", n, l, n2, l2)
S = lambda n, n2: ("S", n, n2)
KA = T(2, 1, 1, 0)
LS = "spdfghiklm"


def _key_obs(n2, k):
    """Vogel table key -> observable: Lyman rows are np -> 1s; other series all l."""
    if isinstance(k, tuple):
        lo, hi = k
        if hi is None:
            return ("Sge", lo, n2), f"Σ n≥{lo} → {n2}"
        return ("sum", [S(n, n2) for n in range(lo, hi + 1)]), f"{lo}–{hi} → {n2}"
    return S(k, n2), f"{k} → {n2}"


GROUP = {1: "Lyman (→ 1s)", 2: "Balmer (→ n = 2)", 3: "→ n = 3", 4: "→ n = 4", 5: "→ n = 5"}


def _vogel_items(el, series=None):
    d = VOGEL[el]; out = []
    for n2, ser in d["expt"].items():
        if series and n2 not in series:
            continue
        for k, (m, e) in ser.items():
            obs, lab = _key_obs(n2, k)
            out.append(dict(label=lab, group=GROUP[n2], obs=obs, den=None, m=m, e=e, av=d["calc"].get(n2, {}).get(k)))
    return out


def _vogel_params(el):
    d = VOGEL[el]
    return dict(n0=d["n0"], ldist=("vogel", d["coef"]), shells=("1s", "2s", "2p"), zstar=None, lmode="const",
                pop={"2s": 0.3, "2p": 0.3}, gammaK=d["gammaK"], Lrad=2, Laug=2, penetration=True, pen_mode="av", pen_ycut=0.0)


# Hartmann 1982, Tables 3 (Mg) and 4 (Al), per 100 stopped muons. Mg Balmer n = 9 (0.43 +- 0.16) omitted: flagged
# by the authors. Vogel's Tables II-III used a preliminary (conference) version of these data.
H82 = {
    "Mg": {1: {2: (79.58, .65), 3: (7.79, .27), 4: (5.30, .25), 5: (3.73, .19), 6: (2.12, .14), 7: (.86, .05), 8: (.29, .03),
               9: (.09, .03), 10: (.09, .03), 11: (.055, .016), 12: (.038, .013), 13: (.021, .012)},
           2: {3: (62.50, 1.87), 4: (10.42, 1.30), 5: (4.26, .36), 6: (1.16, .30), 7: (.30, .07), 8: (.17, .06)},
           3: {4: (36.03, 5.62), 5: (4.90, .40), 6: (1.81, .30), 7: (.47, .12), 8: (.10, .06)}},
    "Al": {1: {2: (79.65, .60), 3: (7.43, .29), 4: (4.72, .20), 5: (3.89, .17), 6: (2.35, .11), 7: (1.13, .08), 8: (.37, .08),
               9: (.18, .08), 10: (.12, .08), 11: (.08, .08)},
           2: {3: (62.50, 1.80), 4: (9.70, 1.90), 5: (4.23, .32), 6: (1.44, .19), 7: (.65, .07), 8: (.21, .06), 9: (.21, .15)},
           3: {4: (33.50, 5.30), 5: (6.07, .70), 6: (1.98, .51), 7: (.55, .03), 8: (.12, .04)}},
}


def _h82_items(el):
    out = []
    for n2, ser in H82[el].items():
        for n, (m, e) in ser.items():
            obs, lab = _key_obs(n2, n)
            out.append(dict(label=lab, group=GROUP[n2], obs=obs, den=None, m=m, e=e, av=VOGEL[el]["calc"].get(n2, {}).get(n)))
    return out


def _fe_items():
    out = []
    for n2, ser in AKYLAS_FE["series"].items():
        for n, v in ser.items():
            obs, lab = _key_obs(n2, n)
            out.append(dict(label=lab, group=GROUP[n2], obs=S(n, n2), den=None, m=v["expt"][0], e=v["expt"][1], av=v["calc"]))
    return out


# Akylas Table 4.1: (np -> 1s)/(np -> 2s) from Hartmann 1976; errors as given there. n = 12 not separable.
FE_NP = [(3, 6.75, .60), (4, 6.13, .84), (5, 4.86, .63), (6, 5.21, .55), (7, 6.18, .76), (8, 5.31, .77), (9, 4.83, .41),
         (10, 8.47, 1.55), (11, 4.15, .43), (13, 3.22, .63), (14, 4.00, .84), (15, 5.00, 2.02), (16, 3.00, 1.55), (17, 4.20, 2.79),
         (18, 2.89, 1.17)]


def _tl_items():
    from .benchmarks import line_name
    return [dict(label=line_name(comps), group="Tl lines", obs=("TL", comps), den=None, m=m, e=e, av=fit)
            for comps, m, e, fit in AKYLAS_TL["lines"]]


def _fe_params():
    from .cascade import AKYLAS_FE_ZSTAR
    d = AKYLAS_FE
    return dict(n0=d["n0"], ldist=d["ldist"], shells=("1s", "2s", "2p", "3s", "3p", "3d"), zstar=dict(AKYLAS_FE_ZSTAR),
                lmode=d["lmode"], pop={}, gammaK=d["gammaK"], Lrad=2, Laug=d["Laug"], penetration=True, pen_mode="av",
                pen_ycut=d["pen_ycut"])


def _tl_params():
    from .cascade import default_zstar
    d = AKYLAS_TL; sh = ("1s", "2s", "2p", "3s", "3p", "3d")
    return dict(n0=d["n0"], ldist=d["ldist"], shells=sh, zstar={x: default_zstar(81, x, "akylas_fe") for x in sh},
                lmode=d["lmode"], pop={}, gammaK=d["gammaK"], Lrad=2, Laug=d["Laug"], penetration=True, pen_mode="av",
                pen_ycut=d["pen_ycut"])


def _kn(n, m, e, grp, Z=None, A=None):
    return dict(label=f"{n}p→1s / 2p→1s", group=grp, obs=T(n, 1, 1, 0), den=KA, m=m, e=e, av=None, Z=Z, A=A)


def _ln(n, m, e, grp):
    return dict(label=f"{n}→2 / 2p→1s", group=grp, obs=S(n, 2), den=KA, m=m, e=e, av=None)


# Kirch 1999, Tables I-II: absolute yields per muon (rows unambiguous in all columns); key "n,n2".
KIRCH = {
    "N₂": (7, 14, {"6,5": (.621, .056), "7,5": (.090, .012), "5,4": (.708, .035), "6,4": (.069, .010), "7,4": (.038, .007), "4,3": (.766, .025),
                   "5,3": (.044, .008), "6,3": (.019, .006), "7,3": (.020, .006), "8,3": (.009, .004), "3,2": (.834, .009), "4,2": (.037, .001),
                   "5,2": (.012, .001), "6,2": (.003, .002), "2,1": (.927, .008), "3,1": (.027, .007), "4,1": (.012, .001), "5,1": (.006, .001)}),
    "O₂": (8, 16, {"6,5": (.654, .050), "7,5": (.080, .011), "5,4": (.661, .033), "6,4": (.079, .009), "7,4": (.050, .007), "4,3": (.740, .025),
                   "5,3": (.044, .007), "6,3": (.024, .007), "7,3": (.024, .007), "8,3": (.008, .005), "3,2": (.801, .024), "4,2": (.029, .021),
                   "5,2": (.017, .002), "6,2": (.012, .003), "2,1": (.888, .010), "3,1": (.040, .007), "4,1": (.022, .003), "5,1": (.011, .002)}),
    "Ne": (10, 20, {"6,5": (.689, .044), "7,5": (.044, .008), "5,4": (.775, .030), "6,4": (.042, .004), "7,4": (.022, .006), "4,3": (.820, .030),
                    "5,3": (.031, .007), "6,3": (.019, .005), "7,3": (.011, .003), "8,3": (.003, .002), "3,2": (.872, .013), "4,2": (.028, .005),
                    "5,2": (.010, .004), "6,2": (.011, .004), "2,1": (.938, .004), "3,1": (.024, .003), "4,1": (.007, .002), "5,1": (.008, .001)}),
    "CH₄": (6, 12, {"5,4": (.501, .011), "6,4": (.070, .005), "4,3": (.571, .007), "5,3": (.066, .003), "6,3": (.042, .002), "7,3": (.033, .002),
                    "3,2": (.665, .008), "4,2": (.065, .002), "5,2": (.029, .002), "6,2": (.026, .002), "2,1": (.842, .003), "3,1": (.061, .002),
                    "4,1": (.020, .002), "5,1": (.012, .001)}),
}


def _kirch_items(D):
    out = []
    for k, (m, e) in D.items():
        n, n2 = map(int, k.split(","))
        out.append(dict(label=f"{n}p→1s" if n2 == 1 else f"{n}→{n2}", group=GROUP.get(n2, f"→ n = {n2}"),
                        obs=T(n, 1, 1, 0) if n2 == 1 else S(n, n2), den=None, m=m, e=e, av=None))
    return out


GAS_NOTE = ("The model is the AV cascade of one muonic atom with the electrons of the neutral Z−1 atom and the recommended "
            "(condensed-matter) electron settings; molecular structure and the absence of refilling in a dilute gas are not modelled.")

# fit_k: number of parameters the AV authors adjusted to these data (P(l) shape + Gamma_K); used for the degrees of freedom
# of the runs with their parameters.  norm: data normalized by the experimenters to 100 % of the measured Lyman lines.
DATASETS = [
    dict(id="na", source="kaeser79na", title="Muonic Na: Lyman series", Z=11, A=23, unit="% of measured Lyman lines",
         norm=True, items=_vogel_items("Na"), published=_vogel_params("Na"), fit_k=3, via="Vogel 1980, Table I",
         published_label="Vogel 1980 parameters (fitted to these data)", published_chi2=VOGEL["Na"]["chi2"]),
    dict(id="p", source="kaeser79p", title="Muonic P: Lyman and Balmer series", Z=15, A=31, unit="% per muon",
         norm=False, items=_vogel_items("P"), published=_vogel_params("P"), fit_k=3, via="Vogel 1980, Table IV",
         published_label="Vogel 1980 parameters (fitted to these data)",
         note="Absolute. Vogel enlarged the errors of the n = 7 and 8 lines; those values are used."),
    dict(id="s", source="schellenberg", title="Muonic S in Na₂S: Lyman series", Z=16, A=32, unit="% of measured Lyman lines",
         norm=True, items=_vogel_items("S"), published=_vogel_params("S"), fit_k=3, via="Vogel 1980, Table V",
         published_label="Vogel 1980 parameters (fitted to these data)"),
    dict(id="cl", source="mausner77", title="Muonic Cl in CaCl₂: Lyman and Balmer series", Z=17, A=35, unit="% of measured Lyman lines",
         norm=True, items=_vogel_items("Cl"), published=_vogel_params("Cl"), fit_k=3, via="Vogel 1980, Table VI",
         published_label="Vogel 1980 parameters (fitted to these data)",
         note="Balmer intensities as derived by Vogel from the measured ratios."),
    dict(id="mg", source="hartmann82", title="Muonic Mg metal: Lyman, Balmer and M series", Z=12, A=24, unit="% per muon",
         norm=False, items=_h82_items("Mg"), published=_vogel_params("Mg"), fit_k=3,
         published_label="Vogel 1980 parameters (fitted to a preliminary version of these data)"),
    dict(id="al", source="hartmann82", title="Muonic Al metal: Lyman, Balmer and M series", Z=13, A=27, unit="% per muon",
         norm=False, items=_h82_items("Al"), published=_vogel_params("Al"), fit_k=3,
         published_label="Vogel 1980 parameters (fitted to a preliminary version of these data)",
         note="Al 4→3 carries a 15 % target-absorption uncertainty."),
    dict(id="fe", source="hartmann76", title="Muonic Fe metal: 60 series intensities", Z=26, A=56, unit="% per muon",
         norm=False, items=_fe_items(), published=_fe_params(), fit_k=3, via="Akylas 1978, Table 4.2",
         published_label="Akylas 1978 best-fit parameters", published_chi2=AKYLAS_FE["chi2"]),
    dict(id="fe_np", source="hartmann76", title="Muonic Fe: (np→1s)/(np→2s)", Z=26, A=56, unit="ratio", scale=1.0,
         norm=False, items=[dict(label=f"{n}p→1s / {n}p→2s", group="np→1s / np→2s", obs=T(n, 1, 1, 0), den=T(n, 1, 2, 0),
                                 m=m, e=e, av=None) for n, m, e in FE_NP],
         published=_fe_params(), fit_k=0, refit_from="fe", via="Akylas 1978, Table 4.1 (ratios and errors)",
         published_label="Akylas 1978 best-fit parameters",
         note="Both lines leave the same np level, so the initial distribution and all Auger rates cancel: this tests the "
              "radiative branching only. Uses the same spectra as the Fe intensities, so it is not independent of them. "
              "Akylas: χ² = 67.7 for 15 points."),
    dict(id="tl", source="backe72", title="Muonic Tl: 40 line groups", Z=81, A=205, unit="relative intensity (Akylas' units)",
         norm=False, items=_tl_items(), published=_tl_params(), fit_k=1, via="Akylas 1978, Table 4.3",
         published_label="Akylas 1978 best-fit parameters", published_chi2=AKYLAS_TL["chi2"]),
    dict(id="ka_solid", source="giffon81", title="2p→1s yield per muon, solids", unit="% per muon", norm=False, via="Measday 2001, Table 3.6",
         items=[dict(label=f"{lab} 2p→1s", group="solids", obs=KA, den=None, m=m, e=e, av=None, Z=Z, A=A)
                for Z, A, m, e, lab in [(6, 12, 68.4, .7, "C"), (7, 14, 57.8, 1.0, "N (melamine)"), (8, 16, 57.3, .5, "O (solid compound)"),
                                        (22, 48, 75.0, 1.0, "Ti"), (26, 56, 71.6, .7, "Fe"), (29, 63, 78.0, 1.0, "Cu"), (41, 93, 84.7, .9, "Nb")]],
         note="Each point is a different element; B (Z = 5) omitted."),
    dict(id="ka_gas", source="hauser98", title="2p→1s yield per muon, gases", unit="% per muon", norm=False, via="Measday 2001, Table 3.6",
         items=[dict(label=f"{lab} 2p→1s", group="gases", obs=KA, den=None, m=m, e=e, av=None, Z=Z, A=A)
                for Z, A, m, e, lab in [(7, 14, 92.7, .8, "N₂"), (8, 16, 88.8, 1.0, "O₂"), (10, 20, 93.8, 1.0, "Ne")]],
         note=GAS_NOTE),
    dict(id="ar_liq", source="knight83", title="Liquid Ar: Lyman and Balmer relative to 2p→1s", Z=18, A=40, unit="× 10⁻³ of 2p→1s",
         scale=1000.0, norm=False, items=[_kn(3, 73.7, 1.5, "Lyman / Kα"), _kn(4, 26.4, 1.1, "Lyman / Kα"), _kn(5, 22.6, 1.0, "Lyman / Kα"),
                                          _kn(6, 15.0, 1.0, "Lyman / Kα"), _kn(7, 11.1, 1.0, "Lyman / Kα"), _kn(8, 4.6, 1.0, "Lyman / Kα"),
                                          _ln(3, 722, 30, "Balmer / Kα"), _ln(4, 101, 5, "Balmer / Kα"), _ln(5, 32.7, 2.0, "Balmer / Kα"),
                                          _ln(6, 19.6, 2.0, "Balmer / Kα"), _ln(7, 7.0, 0.7, "Balmer / Kα")],
         note="Table I. The 7p and 8p ratios may contain unaccounted background (authors)."),
    dict(id="n2_liq", source="knight83", title="Liquid N₂: Lyman relative to 2p→1s", Z=7, A=14, unit="× 10⁻³ of 2p→1s", scale=1000.0,
         norm=False, items=[_kn(3, 202, 5, "Lyman / Kα"), _kn(4, 109, 5, "Lyman / Kα"), _kn(5, 38, 3, "Lyman / Kα")], note="Table III."),
    dict(id="gas_kn", source="knight83", title="Gaseous N₂ and O₂: Lyman relative to 2p→1s", unit="× 10⁻³ of 2p→1s", scale=1000.0,
         norm=False, items=[_kn(n, m, e, g, 7, 14) for g, rows in [("N₂ 0.77 atm", [(3, 47.9, 1.3), (4, 27.1, 6.0), (5, 19.1, 6.0)]),
                                                                   ("N₂ 5 atm", [(3, 64.2, 3.6), (4, 33.2, 5.4), (5, 19.3, 5.8), (6, 16.2, 6.4)]),
                                                                   ("N₂ 20 atm", [(3, 101.7, 3.0), (4, 51.8, 3.1), (5, 27.2, 2.8), (6, 16.5, 5.0)])]
                            for n, m, e in rows] +
                           [_kn(n, m, e, "O₂ 20 atm", 8, 16) for n, m, e in [(3, 83.2, 10.2), (4, 40.7, 2.2), (5, 26.8, 2.0), (6, 26.1, 2.7)]],
         note="Tables III–IV. The model has no pressure dependence. " + GAS_NOTE),
] + [dict(id=f"kirch_{k}", source="kirch99", title=f"{k} gas: absolute yields", Z=Z, A=A, unit="per muon", scale=1.0, norm=False,
          items=_kirch_items(D), note="Tables I–II. " + GAS_NOTE) for k, (Z, A, D) in KIRCH.items()]
