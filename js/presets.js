// Parameter presets ("regimes"). Every number here has a stated origin; nothing is tuned to the benchmarks below
// except where the `calibration` field says so.
export const PRESETS = {
  metal: {
    label: "Metal (Fe-calibrated, v2)", model: "v2", a: -0.000749, b: 0.003463, fK: 0.8256, fO: 1.1202, n0: 20, statAlpha: null,
    calibration: "Fit of cascade_v2 with MuDirac energies to the 72 absolute intensities of muonic Fe (Hartmann et al. 1976); χ²/ndf = 134/70.",
  },
  metal_v1: {
    label: "Metal, original v1 parameters", model: "v2", a: 0.0987, b: 0, fK: 0.821, fO: 1.189, n0: 20, statAlpha: null,
    calibration: "Original Fe fit with point-Dirac/Bohr energies (v1 model); kept for comparison.",
  },
  insulator: {
    label: "Condensed insulator / liquid (½ Fe availability)", model: "v2", a: -0.000749, b: 0.003463, fK: 0.4128, fO: 0.5601, n0: 20, statAlpha: null,
    calibration: "Fe start with both availability factors halved; set by a single unpublished condensed-target point (oxygen in water, v1 model); not independently validated.",
  },
  light_alt: {
    label: "Light condensed, filled K / depleted L", model: "v2", a: -0.000749, b: 0.003463, fK: 0.8256, fO: 0.40, n0: 20, statAlpha: null,
    calibration: "f_K kept at Fe value (Beltrami: K occupancy ≈ 0.83); f_O = 0.4, near the effective L population 0.3 ± 30 % that Vogel (PRA 22, 1600, 1980) used for Z = 11–17. Not fitted.",
  },
  gas: {
    label: "Isolated gas (finite electron reservoir)", model: "iso", ne0: 6.2, statAlpha: 0.065, n0: 16,
    calibration: "Kirch et al. (1999) model: n₀ = 16, n_e and α per molecule from their fits (O₂ 6.2/+0.065, N₂ 4.7/+0.040, Ne 4.7/+0.090, CH₄ 5.7/−0.065).",
  },
};
export const KIRCH_RESERVOIR = {O2: [6.2, 0.065], N2: [4.7, 0.040], Ne: [4.7, 0.090], CH4: [5.7, -0.065], C2H6: [7.8, -0.080], C4H10: [13.5, 0]};
