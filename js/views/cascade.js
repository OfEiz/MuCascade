// Cascade overview: key numbers, series yield matrix, (n, l) populations, Auger fraction, 2s decay.
import {SYM} from "../physics.js";
import {seriesSum} from "../cascade.js";
import {fmt, fix, plot, download, toCSV, esc} from "../util.js";

const SERIES = ["K (→1)", "L (→2)", "M (→3)", "N (→4)", "O (→5)", "P (→6)", "→7", "→8"];
export function render(state, el) {
  const m = state.model, r = m.res, X = r.X, Z = m.Z, n0 = m.params.n0;
  const y = (n, l, n2, l2) => X.get(`${n},${l},${n2},${l2}`) || 0;
  const tS = m.twoS;
  el.innerHTML = `
  <h2>${SYM[Z]}-${m.A}: cascade intensities</h2>
  <p class="sub">Radiative yields per stopped muon (all muons start at n₀ = ${n0}; captures that never reach the cascade are not modelled).
  Model: ${m.params.model === "iso" ? "isolated atom with a finite electron reservoir (no refilling)" : "constant electron availability f<sub>K</sub>, f<sub>O</sub>"}; levels: ${esc(m.lev.note)}.</p>
  <div class="cards">
    ${card("P(2s)", (100 * r.P2s).toFixed(2), "% of muons reach 2s")}
    ${card("2p→1s (Kα)", (100 * y(2, 1, 1, 0)).toFixed(1), "% per muon")}
    ${card("3d→2p", (100 * y(3, 2, 2, 1)).toFixed(1), "% per muon")}
    ${card("(3p→2s)/(3d→2p)", fmt(y(3, 1, 2, 0) / y(3, 2, 2, 1), 3), "ratio")}
    ${card("2s→2p₁/₂", fmt(1e3 * r.P2s * tS.comp[0].brX, 3), "×10⁻³ per muon")}
    ${card("2s→2p₃/₂", fmt(1e3 * r.P2s * tS.comp[1].brX, 3), "×10⁻³ per muon")}
    ${card("2s conversion / radiative", fmt(tS.convOverRad, 3), `2s→1s: ${(100 * tS.brTo1s).toFixed(2)} %`)}
    ${card("K holes per muon", fmt(m.holes.kTotal, 3), `K-Auger: cascade ${fmt(m.holes.kCascade, 3)} + 2s ${fmt(m.holes.k2s, 2)}`)}
    ${card("Outer-shell holes per muon", fmt(m.holes.outer, 3), "L, M, … Auger emissions (cascade)")}
    ${card("Σ Lyman", (100 * [...X].filter(([k]) => k.endsWith(",1,0")).reduce((s, [, v]) => s + v, 0)).toFixed(1), "% per muon")}
  </div>
  <div class="grid2">
    <div class="panel"><h4 style="margin-top:0">Series yields (per 100 μ)</h4><div class="tablewrap" id="cSeries"></div>
      <div class="row" style="margin-top:6px"><button class="btn" id="cDlSeries">Download all (n,l)→(n′,l′) yields (CSV)</button></div></div>
    <div class="panel"><h4 style="margin-top:0">Population passing through each (n, l)</h4><div class="plot" id="cPop"></div></div>
  </div>
  <div class="grid2">
    <div class="panel"><h4 style="margin-top:0">Auger fraction of de-excitations from each n</h4><div class="plot" id="cAug"></div>
      <p class="note">Line: fraction of the population leaving shell n by Auger emission. Bars: K-shell Auger emissions (K holes) per muon from transitions out of shell n. Each K hole can give an electronic K x-ray of the Z−1 atom (fluorescence yield and refilling not modelled).</p></div>
    <div class="panel"><h4 style="margin-top:0">Decay of the 2s level</h4>${twoSTable(tS)}
      <p class="note">2s module (not in the original validated code): hydrogenic E1 matrix element ⟨2p|r|2s⟩ = 3√3 a<sub>μ</sub>/Z with MuDirac energies;
      E1 conversion from the same subshell tables with the same availability factors; 2s→1s two-photon E1 and M1 from point-nucleus Z⁶ and Z¹⁰ scalings.</p></div>
  </div>`;
  // series table
  const nmax = Math.min(n0, 20), cols = 8;
  let t = `<table class="t"><tr><th class="l">n</th>${SERIES.slice(0, cols).map(s => `<th>${s}</th>`).join("")}</tr>`;
  for (let n = 2; n <= nmax; n++) {
    t += `<tr><td class="l">${n}</td>`;
    for (let n2 = 1; n2 <= cols; n2++) t += `<td>${n2 < n ? fix(100 * seriesSum(X, n, n2), n2 === n - 1 ? 2 : 3) : ""}</td>`;
    t += "</tr>";
  }
  el.querySelector("#cSeries").innerHTML = t + "</table>";
  el.querySelector("#cDlSeries").onclick = () => {
    const rows = [...X].map(([k, v]) => { const [n, l, n2, l2] = k.split(",").map(Number); return {n, l, n2, l2, v, E: r.Et?.get(k), au: r.auger?.get(k)}; });
    download(`cascade_${SYM[Z]}${m.A}.csv`, toCSV(rows, [{h: "n", v: x => x.n}, {h: "l", v: x => x.l}, {h: "n2", v: x => x.n2}, {h: "l2", v: x => x.l2},
      {h: "E_keV(j-weighted)", v: x => x.E?.toFixed(4) ?? ""}, {h: "radiative_yield_per_mu", v: x => x.v.toExponential(5)}, {h: "auger_per_mu", v: x => x.au?.toExponential(5) ?? ""}]));
  };
  // population heatmap: what passes through (n,l) = arrivals
  const zz = [], ns = [];
  for (let n = 1; n <= nmax; n++) { ns.push(n); const row = []; for (let l = 0; l < nmax; l++) { const v = l < n ? popOf(r, n, l) : null; row.push(v > 0 ? Math.log10(v) : null); } zz.push(row); }
  plot(el.querySelector("#cPop"), [{type: "heatmap", z: zz, x: [...Array(nmax).keys()], y: ns, colorscale: "Viridis", zmin: -5, zmax: 0,
    colorbar: {title: {text: "log₁₀ P", side: "right"}, thickness: 12}, hovertemplate: "n=%{y}, l=%{x}<br>log₁₀P=%{z:.2f}<extra></extra>"}],
    {xaxis: {title: {text: "l"}}, yaxis: {title: {text: "n"}}, margin: {l: 50, r: 10, t: 10, b: 44}});
  // Auger fraction per n
  if (r.auger) {
    const fr = [], nn = [];
    for (let n = 2; n <= nmax; n++) { let a = 0, rad = 0; for (const [k, v] of X) if (+k.split(",")[0] === n) { rad += v; a += r.auger.get(k) || 0; } if (a + rad > 0) { nn.push(n); fr.push(a / (a + rad)); } }
    const kb = m.holes.kByN, kn = Object.keys(kb).map(Number).sort((a, b) => a - b);
    plot(el.querySelector("#cAug"), [{name: "Auger fraction", x: nn, y: fr, type: "scatter", mode: "lines+markers", hovertemplate: "n=%{x}: %{y:.3f}<extra></extra>"},
      {name: "K holes per muon from shell n", x: kn, y: kn.map(n => kb[n]), yaxis: "y2", type: "bar", opacity: 0.45, hovertemplate: "n=%{x}: %{y:.4f} K holes/μ<extra></extra>"}],
      {xaxis: {title: {text: "n (upper shell)"}}, yaxis: {title: {text: "Auger / (Auger + radiative)"}, range: [0, 1]},
       yaxis2: {title: {text: "K holes per μ"}, overlaying: "y", side: "right", rangemode: "tozero"}, margin: {l: 56, r: 56, t: 30, b: 44}});
  } else el.querySelector("#cAug").innerHTML = '<p class="note">Not available for the reservoir model.</p>';
}
function popOf(r, n, l) {
  if (r.pop.has(`${n},${l}`)) return r.pop.get(`${n},${l}`);
  let s = 0; for (const [k, v] of r.pop) { const p = k.split(","); if (+p[0] === n && +p[1] === l) s += v; } return s;
}
const card = (k, v, u) => `<div class="card"><div class="k">${k}</div><div class="v">${v}</div><div class="u">${u}</div></div>`;
function twoSTable(t) {
  const row = c => `<tr><td class="l">2s₁/₂ → 2p${c.j2 === 0.5 ? "₁/₂" : "₃/₂"}</td><td>${fix(c.E, 3)}</td><td>${fmt(c.rad, 3)}</td><td>${fmt(c.aK, 3)}</td><td>${fmt(c.aO, 3)}</td><td>${fmt(c.auger, 3)}</td><td>${(100 * c.brX).toFixed(2)}</td></tr>`;
  return `<div class="tablewrap"><table class="t"><tr><th class="l">channel</th><th>E (keV)</th><th>Γ<sub>rad</sub> (s⁻¹)</th><th>α<sub>K</sub></th><th>α<sub>outer</sub></th><th>Γ<sub>Auger</sub> (s⁻¹)</th><th>x-ray BR (%)</th></tr>
  ${t.comp.map(row).join("")}<tr><td class="l">2s → 1s (2E1 + M1)</td><td></td><td>${fmt(t.twoE1 + t.M1, 3)}</td><td></td><td></td><td></td><td>${(100 * t.brTo1s).toFixed(2)}</td></tr></table></div>`;
}
