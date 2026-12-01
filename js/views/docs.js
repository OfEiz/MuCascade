// Static description of the model, its validation and its limits.
export function render(state, el) {
  if (el.dataset.built === "1") return;
  el.dataset.built = "1";
  el.innerHTML = `<div class="doc">
  <h2>Model</h2>
  <p class="sub">A modern re-implementation of the classic radiative + Auger muonic cascade (Akylas–Vogel type) with levels labelled by n, l and j only — no hyperfine structure —
  written so that every number can be traced. The physics engine is a line-by-line port of the Python model in <code>tools/python/muon_cascade.py</code> and agrees with it to ≤ 10⁻⁵ (tests/compare_js_py.mjs).</p>
  <p class="toc"><a href="#d1">States and rates</a><a href="#d2">Electrons</a><a href="#d3">Energies</a><a href="#d4">2s decay</a><a href="#d5">Presets</a><a href="#d6">Limits</a><a href="#d7">References</a></p>

  <h4 id="d1">States and rates</h4>
  <ul>
    <li>Hydrogenic (n, l) states up to n = 20; all muons start at n₀ with P(l) ∝ 1 + a·l + b·l² or (2l+1)·e<sup>αl</sup>.</li>
    <li>E1 transitions Δl = ±1 to every lower n. Radiative rate A = (4/3) ω³/c³ · max(l,l′)/(2l+1) · R², R from hydrogenic radial integrals
    (Z-scaled), with ω³ taken at the <i>real</i> transition energy: A → A<sub>Bohr</sub>·(E/E<sub>Bohr</sub>)³.</li>
    <li>Auger (internal conversion) rate for the same transition = A·α, with α the E1 conversion coefficient per occupied electron subshell:
    α = (N/2) π c³/ω³ Σ<sub>l<sub>f</sub></sub> max(l,l<sub>f</sub>)/(2l+1) |∫u<sub>c</sub>u<sub>b</sub>/r² dr|² (atomic units); bound electron hydrogenic with a Slater charge,
    continuum electron by Numerov in the screened Coulomb field, energy-normalized; thresholds from tabulated binding energies of element Z − 1. Dipole Auger only.</li>
    <li>Total width out of a state: W = A(1 + f<sub>K</sub>α<sub>K</sub> + f<sub>O</sub>α<sub>outer</sub>). The two availability factors stand for electron depletion and refilling.</li>
    <li>X-ray or Auger: there is no separate decision. Every (n,l) state decays with all its channels at once; a channel's share is its rate over W,
    so the x-ray share of (n,l)→(n′,l′) is A/W and its Auger share A(f<sub>K</sub>α<sub>K</sub> + f<sub>O</sub>α<sub>outer</sub>)/W.
    In the literature: Vogel, PRA 22, 1600 (1980), Sec. III — radiative rate Eq. (6)–(7), Auger rate per electron Eq. (9)–(11) with the penetration term, effective charges Z*<sub>K</sub>, Z*<sub>L</sub> (p. 1606), and the branching Eq. (5) on p. 1605;
    Kirch et al., PRA 59, 3375 (1999), Appendix Eq. (A1)–(A3) — the same branching with the K and L electron counts carried along.</li>
    <li>Fine structure: each (n,l)→(n′,l′) yield is split over j components with statistical weights (2j+1)(2j′+1){l j ½; j′ l′ 1}² (d→p: 9 : 5 : 1).
    Supported to 7–13 % for 3d→2p in Mg, Si, P.</li>
  </ul>
  <h4 id="d2">Isolated-atom variant</h4>
  <p>Kirch et al. (1999) reservoir: start at n₀ = 16 with n<sub>e</sub> electrons (non-integer = mixture), no refilling; each Auger step removes one electron;
  K-shell Auger weighted min(N,2)/2, outer-shell Auger (N−2)/(Z−2). Use for low-pressure gases; it is the zero-density limit (Knight et al. 1983 show the density dependence).</p>
  <h4 id="d3">Level energies</h4>
  <p>MuDirac (Sturniolo &amp; Hillier, X-Ray Spectrom. 2020): Dirac equation with a 2-parameter Fermi nucleus, Uehling vacuum polarization and a static 1s² electron background.
  Shipped tables: n ≤ 7 for the main isotope of every Z = 6–41 plus Bohr–Weisskopf candidates (O-17, Ca-43, Cr-53, Ni-61, Cu-65, Zn-67, Ga-71, Br-81, Rb-87, Ti-47).
  Above n = 7: E = E<sub>point Dirac</sub> + ΔE<sub>screening</sub>(first order, 1s² with Z<sub>eff</sub> = Z − 1.3125) + residual, the residual's l-dependent part scaled as (7/n)³ and its constant part from the highest circular level.
  Hold-out test (Cu): predicting n = 8 from n ≤ 7 reproduces MuDirac within −0.5…+4.5 eV. Nuclear polarization is not included (eV-level for low-n s states of heavier nuclei; irrelevant for rates).
  Transition energies enter the rates only through ω³ and the Auger thresholds.</p>
  <h4 id="d4">2s decay (added in this site)</h4>
  <p>2s₁/₂ → 2p₁/₂, 2p₃/₂ by E1 radiation (⟨2p|r|2s⟩ = 3√3 a<sub>μ</sub>/Z, statistical 1/3 : 2/3 × ω³) and E1 conversion with the same tables and availability factors;
  2s → 1s by two-photon E1 (8.2283 s⁻¹·Z⁶·m<sub>r</sub>/m<sub>e</sub>) and M1 (2.496×10⁻⁶ s⁻¹·Z¹⁰·m<sub>r</sub>/m<sub>e</sub>), point-nucleus scalings.
  No finite-size correction to the 2s–2p matrix element and no E0 conversion.</p>
  <h4 id="d5">Presets</h4>
  <ul>
    <li><b>Metal</b>: refit of the 72 Hartmann (1976) muonic-Fe intensities with MuDirac energies: a = −0.0007, b = 0.00346 (nearly flat in l), f<sub>K</sub> = 0.826, f<sub>O</sub> = 1.120, n₀ = 20; χ²/ndf = 134/70 with a 10 % floor.
    f<sub>K</sub> matches the measured K occupancy in Si (0.83 ± 0.11, Beltrami 1984); f<sub>O</sub> > 1 cannot be a literal occupancy.</li>
    <li><b>Condensed insulator / liquid</b>: the same start with both availabilities halved — set by a single unpublished condensed-target point (oxygen in water).</li>
    <li><b>Light condensed alternative</b>: K at the Fe value, outer shells at 0.4. Vogel (1980) fitted Z = 11–17 with every L-shell Auger rate multiplied by an effective L population of 0.3 (±30 %); 0.4 is within that range. Not fitted here.</li>
    <li><b>Isolated gas</b>: Kirch's (n<sub>e</sub>, α) per molecule.</li>
  </ul>
  <h4 id="d6">Known limits</h4>
  <ul>
    <li>Constant electron availability: no shell-by-shell depletion or refilling rates. This is why the Fe parameters fail for Mg, Al, liquid Ar and N₂ (Benchmarks).</li>
    <li>Low-l feeding in Fe is about 10 % too weak in 3p→2s with the metal preset.</li>
    <li>Very-high-n lines overpredicted in Nb (12→5 ×3); ns→2p (n = 4, 5) underpredicted in Fe by ×2.2.</li>
    <li>Dipole Auger only, without the penetration term; Slater screening; approximate binding energies; single starting n; Z = 6–41 (electron tables). Vogel (1980) shows that adding quadrupole and monopole Auger and the penetration of the electron through the muon orbit changes individual Auger rates by up to ×2 (more for eccentric, low-l orbits and higher n) and Lyman intensities in Al by up to 30 % at fixed parameters; in the total rate the added multipoles largely compensate the penetration reduction (within ≈ 10 %).</li>
    <li>Constant K availability instead of a K refilling width: Vogel's Γ<sub>K</sub> treatment gives a dip in K occupancy at n ≈ 5–8, where K-Auger dominates.</li>
    <li>No hyperfine structure, nuclear excitation, dynamic E2 mixing or radiationless transitions (relevant for heavy nuclei only).</li>
    <li>Detector side (efficiency, resolution, escape peaks) is user-supplied; escape amplitudes are free, only ratios within one parent are fixed.</li>
  </ul>
  <h4 id="d7">References</h4>
  <ul>
    <li>F. J. Hartmann et al., PRL 37, 331 (1976) — muonic Fe cascade (calibration).</li>
    <li>F. J. Hartmann et al., Z. Phys. A 305, 189 (1982) — Mg, Al, In, Ho, Au metal cascades.</li>
    <li>J. D. Knight et al., PRA 27, 2936 (1983) — target-density effects (N₂, SF₆, Ar, O₂).</li>
    <li>K. Kirch et al., PRA 59, 3375 (1999) — isolated low-Z atoms and molecules.</li>
    <li>R. Beltrami et al., Nucl. Phys. A429, 381 (1984); A451, 679 (1986) — K occupancy, K-Auger/x-ray ratios.</li>
    <li>P. Vogel, PRA 22, 1600 (1980) — Akylas–Vogel cascade analysis of Na–Cl: K refilling width, effective L population 0.3, two-moment initial l distribution, role of quadrupole Auger and penetration.</li>
    <li>Na, P, S, Cl data: K. Kaeser et al., Helv. Phys. Acta 52, 304 and 238 (1979); L. F. Mausner et al., PRA 15, 479 (1977); S (Na₂S) unpublished, via Vogel (1980).</li>
    <li>2p→1s yields: M. Giffon et al., PRC 24, 241 (1981) (solids); P. Hauser et al., NIM A 411, 389 (1998) (gases); via Measday (2001), Table 3.6.</li>
    <li>H. P. Povel et al., Nucl. Phys. A217, 573 (1973) — Nb; R. Abela et al., PLB 94, 331 (1980) — Zn; R. Effenberger et al., Z. Phys. A 309, 77 (1982) — As.</li>
    <li>D. F. Measday, Phys. Rep. 354, 243 (2001) — review of muon capture, atomic capture and cascade.</li>
    <li>S. Sturniolo, A. Hillier, X-Ray Spectrom. 50, 180 (2021) — MuDirac.</li>
  </ul>
  <p class="note">Source, tests and data-generation scripts: see README.md in the repository.</p></div>`;
}
