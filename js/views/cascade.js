// Cascade page: an interactive level (Grotrian) diagram as the main picture, a few plain-language readings of the result,
// and the full numbers folded away under "Numbers and tables".
import {SYM, bohr1} from "../physics.js";
import {seriesSum} from "../cascade.js";
import {fmt, fix, plot, download, toCSV, esc} from "../util.js";

const LET = "spdfghiklmnoqrtuvwxyz";
const lname = (n, l) => `${n}${LET[l] ?? `(l=${l})`}`;
const SERIES = ["K (→1)", "L (→2)", "M (→3)", "N (→4)", "O (→5)", "P (→6)", "→7", "→8"];
// view state that survives recomputation
const ui = {show: "both", thr: 1e-3, scale: "log", sel: null, ref: null, more: false, lo: 1, hi: null};

// The shown range of shells n = lo…hi. Flows into hidden shells are dropped. Everything drawn is normalised per muon that
// ENTERS the range: muons that start inside it (only if hi = n0) plus every step from above hi into it. A muon cannot come
// back up, so each muon enters at most once; muons that jump over the whole range are not counted.
function windowOf(m, F) {
  const n0 = m.params.n0, hi = Math.min(ui.hi ?? n0, n0), lo = Math.max(1, Math.min(ui.lo, hi - 1));
  let N = hi === n0 ? 1 : 0, exX = 0, exA = 0;
  for (const f of F.list) {
    if (f.n > hi && f.n2 <= hi && f.n2 >= lo) N += f.x + f.a;
    if (f.n <= hi && f.n >= lo && f.n2 < lo) { exX += f.x; exA += f.a; }
  }
  return {lo, hi, n0, N, exX, exA, full: lo === 1 && hi === n0, vis: (n) => n >= lo && n <= hi};
}

// ---------- derived quantities
function popOf(r, n, l) {
  if (r.pop.has(`${n},${l}`)) return r.pop.get(`${n},${l}`);
  let s = 0; for (const [k, v] of r.pop) { const p = k.split(","); if (+p[0] === n && +p[1] === l) s += v; } return s;
}
function flows(m) {
  const r = m.res, out = new Map(), list = [];
  for (const [k, x] of r.X) {
    const [n, l, n2, l2] = k.split(",").map(Number), a = r.auger?.get(k) || 0;
    const f = {k, n, l, n2, l2, x, a, E: r.Et?.get(k)}; list.push(f);
    const s = `${n},${l}`; if (!out.has(s)) out.set(s, []); out.get(s).push(f);
  }
  return {list, out};
}
function shellFractions(F, n0) {
  const res = {};
  for (let n = 2; n <= n0; n++) { let x = 0, a = 0; for (const f of F.list) if (f.n === n) { x += f.x; a += f.a; } if (x + a > 0) res[n] = {x, a, fa: a / (x + a)}; }
  return res;
}
function readings(m, F) {
  const r = m.res, n0 = m.params.n0, sf = shellFractions(F, n0);
  let nStar = null; for (let n = 2; n <= n0; n++) if (sf[n] && sf[n].fa >= 0.5) { nStar = n; break; }
  let p4 = 0; for (let l = 0; l < 4; l++) p4 += popOf(r, 4, l);
  const circ4 = p4 > 0 ? popOf(r, 4, 3) / p4 : 0;
  const ka = r.X.get("2,1,1,0") || 0;
  let jx = 0, ja = 0; for (const f of F.list) { jx += f.x; ja += f.a; }
  return {nStar, circ4, ka, jx, ja, P2s: r.P2s, conv2s: m.twoS.convOverRad, kTot: m.holes.kTotal, outer: m.holes.outer, sf};
}
function likelyPath(F, n, l, lo = 1) {
  const path = [[n, l]]; let p = 1;
  while (!(n === 1) && !(n === 2 && l === 0) && n >= lo) {
    const br = F.out.get(`${n},${l}`); if (!br) break;
    const tot = br.reduce((s, f) => s + f.x + f.a, 0), best = br.reduce((b, f) => f.x + f.a > b.x + b.a ? f : b);
    p *= (best.x + best.a) / tot; n = best.n2; l = best.l2; path.push([n, l]);
  }
  return {path, p};
}

// ---------- page
export function render(state, el) {
  const m = state.model, r = m.res, Z = m.Z, n0 = m.params.n0;
  const F = flows(m), R = readings(m, F), ref = ui.ref && ui.ref.Z === Z ? ui.ref : null, Wn = windowOf(m, F);
  if (ui.sel && !Wn.vis(+ui.sel.split(",")[0])) ui.sel = null;
  const iso = m.params.model === "iso";
  el.innerHTML = `
  <div class="cx-head">
    <div><h2>${SYM[Z]}-${m.A}: how the muon gets down</h2>
    <p class="sub">The muon arrives at n = ${n0} and drops shell by shell to 1s. Each step either emits an x-ray or ejects an electron (Auger).
    ${iso ? "Isolated atom: a finite stock of electrons, never refilled." : `Electron availability f<sub>K</sub> = ${fmt(m.params.fK, 3)}, f<sub>outer</sub> = ${fmt(m.params.fO, 3)} (sidebar).`}
    Change a parameter in the sidebar and watch the picture move.</p></div>
  </div>
  <div class="panel cx-panel">
    <div class="cx-tools">
      ${seg("show", [["both", "Both"], ["x", "X-rays"], ["a", "Auger"]], "Show")}
      ${seg("thr", [["1e-2", "≥ 1 %"], ["1e-3", "≥ 0.1 %"], ["1e-4", "≥ 0.01 %"]], "Flows per muon")}
      ${seg("scale", [["log", "Binding energy (log)"], ["n", "Equal n spacing"]], "Vertical")}
      <span class="spacer"></span>
      <button class="btn" id="cxPin">${ref ? "Re-pin reference" : "Pin as reference"}</button>
      ${ref ? '<button class="btn" id="cxUnpin">Clear reference</button>' : ""}
    </div>
    <div class="cx-body">
      ${Wn.full ? "" : `<p class="callout cx-win">Showing n = ${Wn.lo}–${Wn.hi}. <b>${pctS(Wn.N)}</b> of stopped muons enter this range${Wn.hi < n0 ? "; the rest jump over it" : ""}.
        Lines and bar darkness are <b>per muon entering the range</b>; steps to hidden shells are not drawn.
        ${Wn.lo > 1 ? `Of the entering muons, ${(100 * Wn.exX / Wn.N).toFixed(1)} % leave below n = ${Wn.lo} by an x-ray and ${(100 * Wn.exA / Wn.N).toFixed(1)} % by Auger.` : ""}</p>`}
      <div class="cx-diag">
        <div class="cx-range" role="group" aria-label="Shells shown">
          <label class="cx-nbox"><span>top n</span><input id="cxHi" type="number" min="2" max="${n0}" value="${Wn.hi}" aria-label="highest shell shown"></label>
          <div class="cx-nmid"><button data-r="all" class="${Wn.full ? "on" : ""}" title="show n = 1–${n0}">All</button><button data-r="low" title="show n = 1–8">≤ 8</button><button data-r="high" title="show n = 5–${n0}">≥ 5</button></div>
          <label class="cx-nbox"><span>bottom n</span><input id="cxLo" type="number" min="1" max="${n0 - 1}" value="${Wn.lo}" aria-label="lowest shell shown"></label>
        </div>
        <div class="cx-svgwrap" id="cxWrap">${diagram(m, F, R, ref, Wn)}<div class="cx-tip" id="cxTip" hidden></div></div>
      </div>
      <div class="cx-info" id="cxInfo"></div>
    </div>
    <p class="note cx-legend"><span class="sw rad"></span>x-ray &nbsp; <span class="sw aug"></span>Auger (electron ejected) &nbsp;·&nbsp;
      line width ∝ √(muons per ${Wn.full ? "stop" : "entering muon"} taking that step), faint = rare &nbsp;·&nbsp; bar darkness ∝ log(muons passing through the level) &nbsp;·&nbsp;
      right strip: how shell n is left${ref ? " (▸ tick = pinned reference)" : ""}. Click a level to follow it.</p>
  </div>
  <h4 class="cx-h">What the result says</h4>
  <div class="cx-read">${readCards(R, ref, n0)}</div>
  <details class="panel cx-more"${ui.more ? " open" : ""}><summary>Numbers and tables</summary>${numbers(m, r)}</details>`;
  const det = el.querySelector("details.cx-more"); det.addEventListener("toggle", () => ui.more = det.open);
  wire(state, el, m, F, Wn);
  info(el, m, F, Wn);
}

function seg(key, opts, label) {
  return `<span class="cx-seg" role="group" aria-label="${label}"><span class="muted">${label}</span>${opts.map(([v, t]) =>
    `<button data-k="${key}" data-v="${v}" class="${String(ui[key]) === v || (key === "thr" && ui.thr === +v) ? "on" : ""}">${t}</button>`).join("")}</span>`;
}
function delta(v, rv, f) { return rv === undefined || rv === null ? "" : `<span class="cx-ref">reference ${f(rv)}</span>`; }
function readCards(R, ref, n0) {
  const pr = ref?.R, pct = x => (100 * x).toFixed(1) + " %";
  const c = (title, big, text, refTxt) => `<div class="cx-card"><div class="k">${title}</div><div class="v">${big}</div><div class="t">${text}</div>${refTxt || ""}</div>`;
  return [
    c("Where Auger takes over", R.nStar ? `n ≥ ${R.nStar}` : "nowhere",
      R.nStar ? `Above this shell the muon mostly ejects electrons; below it, it mostly emits x-rays. Big steps at high n are cheap in energy, and Auger wins at low energy.`
        : "X-rays win in every shell.", delta(R.nStar, pr?.nStar, v => v ? `n ≥ ${v}` : "none")),
    c("Circular by n = 4", pct(R.circ4), `of muons reaching n = 4 sit in 4f (l = n−1). Circular states can only step to the next circular state, so they make the strong 4f→3d→2p→1s chain (2p→1s: ${pct(R.ka)} per muon).`,
      delta(R.circ4, pr?.circ4, pct)),
    c("Reach 2s", (100 * R.P2s).toFixed(2) + " %", `Only muons that stay at low l end in the metastable 2s. It decays mostly by ${R.conv2s > 1 ? "converting an electron" : "x-ray to 2p"} (conversion/x-ray = ${fmt(R.conv2s, 2)}).`,
      delta(R.P2s, pr?.P2s, v => (100 * v).toFixed(2) + " %")),
    c("Quantum jumps per muon", fmt(R.jx + R.ja, 3), `${fmt(R.jx, 2)} x-rays + ${fmt(R.ja, 2)} Auger steps from n = ${n0} to the bottom, so a typical step drops Δn ≈ ${fmt((n0 - 1) / (R.jx + R.ja), 2)}. (Vogel 1980 finds about 11 jumps, 2 of them x-rays, in Al.)`,
      delta(R.jx + R.ja, pr ? pr.jx + pr.ja : null, v => fmt(v, 3))),
    c("Electrons ejected per muon", `${fmt(R.kTot, 2)} K + ${fmt(R.outer, 2)} outer`, "Each Auger step removes one electron. K holes can show up as electronic K x-rays of the Z−1 atom.",
      delta(R.kTot, pr?.kTot, v => fmt(v, 2) + " K")),
  ].join("");
}

// ---------- the level diagram (plain SVG)
function geom(Wn) {
  const {lo, hi} = Wn, cols = hi, W = 820, L = 78, Rstrip = 118, T = 30, B = 22, H = Math.max(lo === 1 ? 440 : 300, Math.min(600, 32 * (hi - lo + 1)));
  const colW = (W - L - Rstrip - 14) / cols;
  const y = ui.scale === "log" ? n => T + H * (1 - Math.log(n / lo) / Math.log(hi / lo)) : n => T + H * (1 - (n - lo) / (hi - lo));
  return {lo, hi, W, L, T, B, H, colW, cx: l => L + (l + 0.5) * colW, y, sx: W - Rstrip + 6, sw: Rstrip - 30, height: T + H + B};
}
function diagram(m, F, R, ref, Wn) {
  const g = geom(Wn), r = m.res, N = Wn.N || 1, thr = ui.thr, lt = Math.log10(thr), B1 = bohr1(m.Z, m.A);
  const wOf = f => 0.6 + 7 * Math.sqrt(f), oOf = f => 0.22 + 0.7 * Math.min(1, Math.max(0, (Math.log10(f) - lt) / -lt));
  let s = `<svg class="cx-svg" viewBox="0 0 ${g.W} ${g.height}" role="img" aria-label="Level diagram of the muonic cascade">`;
  // column headers and row labels
  s += `<text class="ax" x="${g.L - 8}" y="${g.T - 14}" text-anchor="end">l →</text>`;
  for (let l = 0; l < g.hi; l++) s += `<text class="ax" x="${g.cx(l)}" y="${g.T - 14}" text-anchor="middle">${LET[l] ?? l}</text>`;
  const all = Array.from({length: g.hi - g.lo + 1}, (_, i) => g.lo + i), crowd = ui.scale === "log" && g.hi / g.lo > 6;
  const shownN = crowd ? all.filter(n => n <= 3 * g.lo + 5 || n % 2 === 0 || n === g.hi) : all;
  for (const n of shownN) {
    s += `<text class="ax" x="${g.L - 40}" y="${g.y(n) + 4}" text-anchor="end">n=${n}</text>`;
    s += `<text class="ax muted" x="${g.L - 6}" y="${g.y(n) + 4}" text-anchor="end">${B1 / n / n >= 100 ? (B1 / n / n).toFixed(0) : (B1 / n / n).toPrecision(2)}</text>`;
  }
  s += `<text class="ax muted" x="${g.L - 6}" y="${g.T + g.H + 18}" text-anchor="end">binding ≈ keV</text>`;
  // circular-chain guide
  s += `<polyline class="guide" points="${all.map(n => `${g.cx(n - 1).toFixed(1)},${g.y(n).toFixed(1)}`).join(" ")}"/>`;
  const nl = Math.min(g.hi, Math.max(g.lo, 4));
  s += `<text class="ax muted" x="${g.cx(nl - 1) + 14}" y="${g.y(nl) + 16}">circular chain l = n−1</text>`;
  // Auger/x-ray boundary
  if (R.nStar && R.nStar - 1 >= g.lo && R.nStar <= g.hi) {
    const yb = (g.y(R.nStar) + g.y(R.nStar - 1)) / 2;
    s += `<line class="bound" x1="${g.L}" x2="${g.sx + g.sw}" y1="${yb}" y2="${yb}"/>`;
    s += `<text class="ax aug-t" x="${g.sx - 10}" y="${yb - 5}" text-anchor="end">above: mostly Auger</text><text class="ax rad-t" x="${g.sx - 10}" y="${yb + 13}" text-anchor="end">below: mostly x-rays</text>`;
  }
  // flows: Auger underneath, x-rays on top, slight sideways offset so both stay visible
  const draw = (type, off) => {
    let t = "";
    for (const f of F.list) {
      if (!Wn.vis(f.n) || !Wn.vis(f.n2)) continue;
      const v = (type === "x" ? f.x : f.a) / N; if (!(v >= thr)) continue;
      t += `<line class="fl ${type === "x" ? "rad" : "aug"}" data-k="${f.k}" data-t="${type}" x1="${g.cx(f.l) + off}" y1="${g.y(f.n)}" x2="${g.cx(f.l2) + off}" y2="${g.y(f.n2)}" stroke-width="${wOf(v).toFixed(2)}" style="--o:${oOf(v).toFixed(2)}"/>`;
    }
    return t;
  };
  s += `<g class="flows">${ui.show !== "x" ? draw("a", ui.show === "both" ? 1.6 : 0) : ""}${ui.show !== "a" ? draw("x", ui.show === "both" ? -1.6 : 0) : ""}</g>`;
  // levels
  const lp = 1e-5, hw = Math.min(g.colW * 0.38, 12);
  for (let n = g.lo; n <= g.hi; n++) for (let l = 0; l < n; l++) {
    const p = popOf(r, n, l) / N, o = p > lp ? 0.18 + 0.82 * Math.min(1, (Math.log10(p) - Math.log10(lp)) / -Math.log10(lp)) : 0.08;
    const x = g.cx(l), y = g.y(n);
    s += `<g class="lv" data-n="${n}" data-l="${l}" tabindex="0" role="button" aria-label="${lname(n, l)}: ${(100 * p).toPrecision(2)} % of ${Wn.full ? "" : "entering "}muons pass through">
      <rect class="hit" x="${x - g.colW / 2}" y="${y - 7}" width="${g.colW}" height="14"/>
      <line class="bar" x1="${x - hw}" x2="${x + hw}" y1="${y}" y2="${y}" style="opacity:${o.toFixed(2)}"/></g>`;
  }
  // right strip: Auger vs x-ray fraction leaving each shell
  s += `<text class="ax" x="${g.sx}" y="${g.T - 14}">leaving shell n</text>`;
  for (const [nn, v] of Object.entries(R.sf)) {
    if (!Wn.vis(+nn)) continue;
    const n = +nn, y = g.y(n), wa = g.sw * v.fa, h = (g.y(Math.max(g.lo, n - 1)) - g.y(n) || 20) < 12 ? 4 : 7;
    s += `<g class="strip" data-n="${n}"><rect class="hit" x="${g.sx - 2}" y="${y - 7}" width="${g.sw + 4}" height="14"/>
      ${v.fa < 1 ? `<rect class="rad-f" x="${g.sx}" y="${y - h / 2}" width="${Math.max(0, g.sw - wa - 1)}" height="${h}" rx="2"/>` : ""}
      ${v.fa > 0 ? `<rect class="aug-f" x="${g.sx + g.sw - wa + 1}" y="${y - h / 2}" width="${Math.max(0, wa - 1)}" height="${h}" rx="2"/>` : ""}
      ${ref?.R.sf[n] ? `<path class="reftick" d="M${g.sx + g.sw - g.sw * ref.R.sf[n].fa} ${y - h / 2 - 4} l-3 -4 h6 z"/>` : ""}</g>`;
  }
  s += `<text class="ax muted" x="${g.sx}" y="${g.T + g.H + 18}">x-ray</text><text class="ax muted" x="${g.sx + g.sw}" y="${g.T + g.H + 18}" text-anchor="end">Auger</text>`;
  return s + "</svg>";
}

// ---------- interaction
function wire(state, el, m, F, Wn) {
  const n0 = m.params.n0, setR = (lo, hi) => { ui.hi = Math.min(n0, Math.max(2, hi)); ui.lo = Math.max(1, Math.min(lo, ui.hi - 1)); if (ui.hi === n0) ui.hi = null; render(state, el); };
  el.querySelector("#cxLo").onchange = e => setR(+e.target.value || 1, Wn.hi);
  el.querySelector("#cxHi").onchange = e => setR(Wn.lo, +e.target.value || n0);
  el.querySelectorAll(".cx-range button").forEach(b => b.onclick = () => b.dataset.r === "all" ? setR(1, n0) : b.dataset.r === "low" ? setR(1, Math.min(8, n0)) : setR(Math.min(5, n0 - 1), n0));
  el.querySelectorAll(".cx-seg button[data-k]").forEach(b => b.onclick = () => { const k = b.dataset.k; ui[k] = k === "thr" ? +b.dataset.v : b.dataset.v; render(state, el); });
  el.querySelector("#cxPin").onclick = () => { ui.ref = {Z: m.Z, R: readings(m, F)}; render(state, el); };
  const up = el.querySelector("#cxUnpin"); if (up) up.onclick = () => { ui.ref = null; render(state, el); };
  const wrap = el.querySelector("#cxWrap"), tip = el.querySelector("#cxTip");
  const showTip = (ev, html) => {
    tip.innerHTML = html; tip.hidden = false;
    const b = wrap.getBoundingClientRect(), x = ev.clientX - b.left, y = ev.clientY - b.top;
    tip.style.left = Math.min(x + 14, b.width - tip.offsetWidth - 4) + "px"; tip.style.top = Math.max(0, y - tip.offsetHeight - 10) + "px";
  };
  wrap.addEventListener("mousemove", ev => {
    const fl = ev.target.closest(".fl"), lv = ev.target.closest(".lv"), st = ev.target.closest(".strip");
    if (fl) {
      const f = F.list.find(q => q.k === fl.dataset.k), per = v => Wn.full ? `${pctS(v)} per muon` : `${pctS(v / Wn.N)} per entering muon (${pctS(v)} per stop)`;
      showTip(ev, `<b>${lname(f.n, f.l)} → ${lname(f.n2, f.l2)}</b>${f.E ? ` · ${fix(f.E, 3)} keV` : ""}<br>
        x-ray: ${per(f.x)}<br>Auger: ${per(f.a)}${f.x > 0 ? `<br>Auger / x-ray = ${fmt(f.a / f.x, 3)}` : ""}`);
    } else if (lv) {
      const n = +lv.dataset.n, l = +lv.dataset.l; const p = popOf(m.res, n, l); showTip(ev, `<b>${lname(n, l)}</b> · ${Wn.full ? `${pctS(p)} of muons pass through` : `${pctS(p / Wn.N)} of entering muons (${pctS(p)} of stops) pass through`}`);
    } else if (st) {
      const n = +st.dataset.n, v = shellFractions(F, m.params.n0)[n];
      showTip(ev, `<b>leaving n = ${n}</b><br>x-ray ${(100 * (1 - v.fa)).toFixed(1)} % · Auger ${(100 * v.fa).toFixed(1)} %`);
    } else tip.hidden = true;
  });
  wrap.addEventListener("mouseleave", () => tip.hidden = true);
  const pick = g => { const k = `${g.dataset.n},${g.dataset.l}`; ui.sel = ui.sel === k ? null : k; highlight(el, F, Wn); info(el, m, F, Wn); };
  el.querySelectorAll(".lv").forEach(g => {
    g.addEventListener("click", () => pick(g));
    g.addEventListener("keydown", e => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick(g); } });
  });
  highlight(el, F, Wn);
}
const pctS = v => v >= 0.01 ? (100 * v).toFixed(1) + " %" : v >= 1e-4 ? (100 * v).toFixed(3) + " %" : (100 * v).toExponential(1) + " %";
function highlight(el, F, Wn) {
  const svg = el.querySelector(".cx-svg"); svg.classList.toggle("focus", !!ui.sel);
  el.querySelectorAll(".on-path, .sel").forEach(e => e.classList.remove("on-path", "sel"));
  if (!ui.sel) return;
  const [n, l] = ui.sel.split(",").map(Number);
  el.querySelector(`.lv[data-n="${n}"][data-l="${l}"]`)?.classList.add("sel");
  el.querySelectorAll(".fl").forEach(e => { const p = e.dataset.k.split(",").map(Number); if ((p[0] === n && p[1] === l) || (p[2] === n && p[3] === l)) e.classList.add("on-path"); });
  const {path} = likelyPath(F, n, l, Wn.lo);
  for (let i = 0; i + 1 < path.length; i++) { const k = `${path[i][0]},${path[i][1]},${path[i + 1][0]},${path[i + 1][1]}`; el.querySelectorAll(`.fl[data-k="${k}"]`).forEach(e => e.classList.add("on-path", "path")); }
}
function info(el, m, F, Wn) {
  const box = el.querySelector("#cxInfo");
  if (!ui.sel) {
    box.innerHTML = `<h4>Reading the diagram</h4>
      <ul class="cx-how"><li>Each short bar is a level (n, l). Up is less bound. The darker the bar, the more muons pass through it.</li>
      <li>Lines are steps the muon takes, only Δl = ±1 (dipole). <span class="rad-t">Blue</span> steps emit an x-ray; <span class="aug-t">orange</span> steps eject an electron.</li>
      <li>Most muons slide down the diagonal of circular states (l = n−1), because a circular state can only go to the next circular state.</li>
      <li>Steps that skip shells (Δn ≥ 2) come from non-circular states: they make the weaker K<sub>β</sub>, K<sub>γ</sub>, … lines.</li></ul>
      <p class="note">Click a level to see where its muons come from and go.</p>`;
    return;
  }
  const [n, l] = ui.sel.split(",").map(Number), r = m.res, p = popOf(r, n, l);
  const outs = (F.out.get(ui.sel) || []).slice().sort((a, b) => b.x + b.a - (a.x + a.a)), tot = outs.reduce((s, f) => s + f.x + f.a, 0);
  const ins = F.list.filter(f => f.n2 === n && f.l2 === l).sort((a, b) => b.x + b.a - (a.x + a.a)), totIn = ins.reduce((s, f) => s + f.x + f.a, 0);
  const tx = outs.reduce((s, f) => s + f.x, 0), lp = likelyPath(F, n, l, Wn.lo);
  const row = (f, to) => `<tr><td class="l">${to ? lname(f.n2, f.l2) : lname(f.n, f.l)}${Wn.vis(to ? f.n2 : f.n) ? "" : ' <span class="muted">(hidden)</span>'}</td><td>${f.E ? fix(f.E, 2) : ""}</td><td>${(100 * (f.x + f.a) / (to ? tot : totIn)).toFixed(1)}</td><td>${tot ? (100 * f.x / (f.x + f.a)).toFixed(0) : ""}</td></tr>`;
  box.innerHTML = `<h4>${lname(n, l)} <span class="muted">(n = ${n}, l = ${l}${l === n - 1 ? ", circular" : ""})</span></h4>
    <p><b>${pctS(p)}</b> of stopped muons pass through${Wn.full ? "" : ` (${pctS(p / Wn.N)} of those entering the shown range)`}. ${tot ? `They leave by x-ray ${(100 * tx / tot).toFixed(0)} %, Auger ${(100 * (1 - tx / tot)).toFixed(0)} %.` : n === 2 && l === 0 ? "2s is metastable: see the 2s table under Numbers and tables." : ""}</p>
    ${outs.length ? `<div class="tablewrap cx-mini"><table class="t"><tr><th class="l">goes to</th><th>keV</th><th>share %</th><th>x-ray %</th></tr>${outs.slice(0, 6).map(f => row(f, true)).join("")}</table></div>` : ""}
    ${ins.length ? `<div class="tablewrap cx-mini"><table class="t"><tr><th class="l">fed from</th><th>keV</th><th>share %</th><th>x-ray %</th></tr>${ins.slice(0, 5).map(f => row(f, false)).join("")}</table></div>` : n === m.params.n0 ? '<p class="note">Starting level: filled directly at capture.</p>' : ""}
    ${lp.path.length > 1 ? `<p class="note">Most likely way down (highlighted): ${lp.path.map(([a, b]) => lname(a, b)).join(" → ")}${lp.path.at(-1)[0] < Wn.lo ? " (below the shown range)" : ""}, taken by ${(100 * lp.p).toFixed(0)} % of the muons here.</p>` : ""}
    <button class="btn" id="cxClear">Clear selection</button>`;
  box.querySelector("#cxClear").onclick = () => { ui.sel = null; highlight(el, F, Wn); info(el, m, F, Wn); };
}

// ---------- the full numbers, folded
function numbers(m, r) {
  const X = r.X, y = (n, l, n2, l2) => X.get(`${n},${l},${n2},${l2}`) || 0, tS = m.twoS, n0 = m.params.n0;
  const card = (k, v, u) => `<div class="card"><div class="k">${k}</div><div class="v">${v}</div><div class="u">${u}</div></div>`;
  const nmax = Math.min(n0, 20), cols = 8;
  let t = `<table class="t"><tr><th class="l">n</th>${SERIES.slice(0, cols).map(s => `<th>${s}</th>`).join("")}</tr>`;
  for (let n = 2; n <= nmax; n++) { t += `<tr><td class="l">${n}</td>`; for (let n2 = 1; n2 <= cols; n2++) t += `<td>${n2 < n ? fix(100 * seriesSum(X, n, n2), n2 === n - 1 ? 2 : 3) : ""}</td>`; t += "</tr>"; }
  setTimeout(() => wireNumbers(m, r), 0);
  return `<p class="note">Levels: ${esc(m.lev.note)}. Yields per stopped muon; captures that never reach the cascade are not modelled.</p>
  <div class="cards">
    ${card("P(2s)", (100 * r.P2s).toFixed(2), "% of muons reach 2s")}
    ${card("2p→1s (Kα)", (100 * y(2, 1, 1, 0)).toFixed(1), "% per muon")}
    ${card("3d→2p", (100 * y(3, 2, 2, 1)).toFixed(1), "% per muon")}
    ${card("(3p→2s)/(3d→2p)", fmt(y(3, 1, 2, 0) / y(3, 2, 2, 1), 3), "ratio")}
    ${card("2s→2p₁/₂", fmt(1e3 * r.P2s * tS.comp[0].brX, 3), "×10⁻³ per muon")}
    ${card("2s→2p₃/₂", fmt(1e3 * r.P2s * tS.comp[1].brX, 3), "×10⁻³ per muon")}
    ${card("K holes per muon", fmt(m.holes.kTotal, 3), `cascade ${fmt(m.holes.kCascade, 3)} + 2s ${fmt(m.holes.k2s, 2)}`)}
    ${card("Outer-shell holes per muon", fmt(m.holes.outer, 3), "L, M, … Auger emissions")}
    ${card("Σ Lyman", (100 * [...X].filter(([k]) => k.endsWith(",1,0")).reduce((s, [, v]) => s + v, 0)).toFixed(1), "% per muon")}
  </div>
  <div class="grid2">
    <div><h4>Series yields (per 100 μ)</h4><div class="tablewrap">${t}</table></div>
      <div class="row" style="margin-top:6px"><button class="btn" id="cDlSeries">Download all (n,l)→(n′,l′) yields (CSV)</button></div></div>
    <div><h4>Decay of the 2s level</h4>${twoSTable(tS)}
      <p class="note">2s module (added in this site, not validated): hydrogenic ⟨2p|r|2s⟩ = 3√3 a<sub>μ</sub>/Z with MuDirac energies; E1 conversion from the same tables and availability factors; 2s→1s two-photon E1 and M1 from point-nucleus Z⁶ and Z¹⁰ scalings.</p>
      <h4>K holes per muon, by the shell the muon leaves</h4><div class="plot" id="cKbyN" style="min-height:240px"></div></div>
  </div>`;
}
function wireNumbers(m, r) {
  const b = document.getElementById("cDlSeries"); if (!b) return;
  b.onclick = () => {
    const rows = [...r.X].map(([k, v]) => { const [n, l, n2, l2] = k.split(",").map(Number); return {n, l, n2, l2, v, E: r.Et?.get(k), au: r.auger?.get(k)}; });
    download(`cascade_${SYM[m.Z]}${m.A}.csv`, toCSV(rows, [{h: "n", v: x => x.n}, {h: "l", v: x => x.l}, {h: "n2", v: x => x.n2}, {h: "l2", v: x => x.l2},
      {h: "E_keV(j-weighted)", v: x => x.E?.toFixed(4) ?? ""}, {h: "radiative_yield_per_mu", v: x => x.v.toExponential(5)}, {h: "auger_per_mu", v: x => x.au?.toExponential(5) ?? ""}]));
  };
  const kb = m.holes.kByN || {}, kn = Object.keys(kb).map(Number).sort((a, c) => a - c), el = document.getElementById("cKbyN");
  const draw = () => plot(el, [{x: kn, y: kn.map(n => kb[n]), type: "bar", marker: {color: getComputedStyle(document.documentElement).getPropertyValue("--aug").trim() || "#eb6834"},
    hovertemplate: "n=%{x}: %{y:.4f} K holes/μ<extra></extra>"}], {xaxis: {title: {text: "n (shell the muon leaves)"}, dtick: 1}, yaxis: {title: {text: "K holes per μ"}, rangemode: "tozero"}, margin: {l: 56, r: 10, t: 10, b: 44}});
  const det = el.closest("details"); if (det.open) draw(); else det.addEventListener("toggle", function f() { if (det.open) { draw(); det.removeEventListener("toggle", f); } });
}
function twoSTable(t) {
  const row = c => `<tr><td class="l">2s₁/₂ → 2p${c.j2 === 0.5 ? "₁/₂" : "₃/₂"}</td><td>${fix(c.E, 3)}</td><td>${fmt(c.rad, 3)}</td><td>${fmt(c.aK, 3)}</td><td>${fmt(c.aO, 3)}</td><td>${fmt(c.auger, 3)}</td><td>${(100 * c.brX).toFixed(2)}</td></tr>`;
  return `<div class="tablewrap"><table class="t"><tr><th class="l">channel</th><th>E (keV)</th><th>Γ<sub>rad</sub> (s⁻¹)</th><th>α<sub>K</sub></th><th>α<sub>outer</sub></th><th>Γ<sub>Auger</sub> (s⁻¹)</th><th>x-ray BR (%)</th></tr>
  ${t.comp.map(row).join("")}<tr><td class="l">2s → 1s (2E1 + M1)</td><td></td><td>${fmt(t.twoE1 + t.M1, 3)}</td><td></td><td></td><td></td><td>${(100 * t.brTo1s).toFixed(2)}</td></tr></table></div>`;
}
