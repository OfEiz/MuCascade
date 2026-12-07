"""Transition rates of the Akylas-Vogel formalism (Vogel, PRA 22, 1600 (1980), Sec. III; Akylas, thesis 1978, App. A).

Radiative, multipole E_L (Vogel Eq. 6), atomic units (alpha c = 1):
    G_R = 2(L+1)(2L+1)(2l2+1) / (L [(2L+1)!!]^2) * (l1 L l2; 0 0 0)^2 * (w/c)^(2L+1) * I_L^2,
    I_L = int u_mu2 r^L u_mu1 dr  (hydrogenic muon, reduced mass).
Auger, multipole L, per electron of subshell (n', l') going to continuum l (Vogel Eq. 9):
    G_A = 2 pi (2l2+1)(2l+1)/(2L+1) * (l1 L l2; 000)^2 (l' L l; 000)^2 * [I_L I_el - I_pen]^2
    with energy-normalized continuum (<E|E'> = delta(E-E')), I_el = int u_k u_b r^-(L+1) dr and the penetration
    integral I_pen = int dr1 u_mu2 u_mu1 int_0^r1 u_k u_b (r1^L / r2^(L+1) - r2^L / r1^(L+1)) dr2 (Vogel Eq. 12),
    evaluated here by direct numerical quadrature instead of the fitted approximation (Vogel Eqs. 14-17).
The 2 pi and the angular factor were derived from Fermi's golden rule with the multipole expansion of 1/r12 and
agree with Akylas Eq. (A.10). E0 (L = 0) Auger exists only through penetration.
"""
import numpy as np
from functools import lru_cache
from scipy.special import gammaln
from .wavefunctions import u_hydrogenic, u_coulomb
from .penetration_av import kernel_av
from .atomdata import HARTREE_KEV, C_AU, AU_TIME, red_mass_ratio


# Numerical controls and switches used to reproduce the Akylas-Vogel program (avref/, tests):
#   hfac, rfac: electron step and box factors;
#   kin  = 'nr' (k = sqrt(2E)) or 'rel' (relativistic electron momentum, as AV);
#   mu   = 'reduced' (muon reduced mass) or 'full' (free muon mass 206.7686 m_e in the muon wave functions, as AV);
#   econt = 'pair' (one continuum energy per (n1, n2): the (2l+1)-weighted mean) or 'transition' (own energy, as AV).
GRID = {'hfac': 1.0, 'rfac': 1.0, 'kin': 'nr', 'mu': 'reduced', 'econt': 'pair'}
MU_FULL_AV = 206.7686


@lru_cache(None)
def threej0(a, b, c):
    """(a b c; 0 0 0) for integers."""
    J = a + b + c
    if J % 2 or c < abs(a - b) or c > a + b:
        return 0.0
    g = J // 2
    lnD = 0.5 * (gammaln(J - 2 * a + 1) + gammaln(J - 2 * b + 1) + gammaln(J - 2 * c + 1) - gammaln(J + 2))
    val = np.exp(lnD + gammaln(g + 1) - gammaln(g - a + 1) - gammaln(g - b + 1) - gammaln(g - c + 1))
    return (-1) ** g * val


def dfact(n):
    out = 1.0
    while n > 1:
        out *= n; n -= 2
    return out


def rad_coef(L, l1, l2):
    return 2 * (L + 1) * (2 * L + 1) * (2 * l2 + 1) / (L * dfact(2 * L + 1) ** 2) * threej0(l1, L, l2) ** 2


class MuonGrid:
    """Muon radial functions for all (n,l), n <= nmax, on r = rmax t^2 (dense near the nucleus)."""

    def __init__(self, Z, A, nmax, npts=8000):
        self.Zm = Z * (MU_FULL_AV if GRID['mu'] == 'full' else red_mass_ratio(A))
        self.nmax = nmax
        rmax = 4.5 * nmax * nmax / self.Zm
        t = np.linspace(0, 1, npts)
        self.r = rmax * t * t
        self.w = np.gradient(self.r)                     # trapezoid-like weights on the mapped grid
        self.w[0] *= 0.5; self.w[-1] *= 0.5
        self.U = {(n, l): u_hydrogenic(n, l, self.Zm, self.r) for n in range(1, nmax + 1) for l in range(n)}
        self.Un = {n: np.array([self.U[(n, l)] for l in range(n)]) for n in range(1, nmax + 1)}
        self._IL = {}

    def IL(self, n1, n2, L):
        """Matrix [l1, l2] of int u_n2l2 r^L u_n1l1 dr."""
        key = (n1, n2, L)
        if key not in self._IL:
            self._IL[key] = (self.Un[n1] * (self.r ** L * self.w)[None, :]) @ self.Un[n2].T
        return self._IL[key]

    def radial(self, n1, l1, n2, l2, L):
        return float(self.IL(n1, n2, L)[l1, l2])

    def weighted(self, n1, n2, f):
        """Matrix [l1, l2] of int u_n2l2 f(r) u_n1l1 dr for f sampled on the grid."""
        return (self.Un[n1] * (f * self.w)[None, :]) @ self.Un[n2].T


def transitions(nmax, Lmax_any):
    """Muon (n1,l1) -> (n2,l2), n2 < n1, with |l1-l2| <= Lmax_any."""
    out = []
    for n1 in range(2, nmax + 1):
        for l1 in range(n1):
            for n2 in range(1, n1):
                for l2 in range(n2):
                    if abs(l1 - l2) <= Lmax_any:
                        out.append((n1, l1, n2, l2))
    return out


def radiative_rates(Z, A, El, mg, Lmax=2):
    """{(n1,l1,n2,l2): {L: rate s^-1}} for E1..E_Lmax; El = l-averaged level energies (keV)."""
    out = {}
    for (n1, l1, n2, l2) in transitions(mg.nmax, Lmax):
        w = (El[(n1, l1)] - El[(n2, l2)]) / HARTREE_KEV
        if w <= 0:
            continue
        d = {}
        for L in range(max(1, abs(l1 - l2)), min(Lmax, l1 + l2) + 1):
            c = rad_coef(L, l1, l2)
            if c == 0:
                continue
            I = mg.radial(n1, l1, n2, l2, L)
            d[L] = c * (w / C_AU) ** (2 * L + 1) * I * I / AU_TIME
        if d:
            out[(n1, l1, n2, l2)] = d
    return out


def auger_rates_subshell(Z, A, El, mg, sub, zstar, B_keV, Lmax=2, penetration=True, pen_ycut=0.0, pen_mode="av",
                         monopole_always_pen=True, chunk=24):
    """Auger rates per electron of one subshell: {(n1,l1,n2,l2): {L: rate s^-1}}.
    sub = (name, n', l'). The continuum energy for all (l1,l2) of a pair (n1,n2) is taken at the (2l+1)-weighted mean
    transition energy of that pair; a transition is closed if its own energy is below the binding energy.
    pen_ycut: penetration only where y = Z*/k >= pen_ycut (Akylas' 'penetration cutoff'; 0 = always).
    pen_mode: 'av' = AV threshold expansion with fitted exponentials (Vogel Eqs. 14-17, penetration_av.py);
              'exact' = direct numerical quadrature of Eq. (12).
    monopole_always_pen: E0 is computed with penetration even when penetration=False (Vogel's 'normal treatment
              of monopoles', Fig. 4/5), since without penetration E0 vanishes identically."""
    name, ne, le = sub
    nmax = mg.nmax
    pairs = [(n1, n2) for n1 in range(2, nmax + 1) for n2 in range(1, n1)]
    # continuum-energy entries: (n1, n2, E_keV, [(l1, l2)] or None = all l of the pair)
    entries = []
    for n1, n2 in pairs:
        if GRID['econt'] == 'transition':
            for l1 in range(n1):
                for l2 in range(n2):
                    if abs(l1 - l2) <= Lmax:
                        entries.append((n1, n2, El[(n1, l1)] - El[(n2, l2)], [(l1, l2)]))
        else:
            ws = [(2 * l1 + 1) * (2 * l2 + 1) for l1 in range(n1) for l2 in range(n2)]
            es = [El[(n1, l1)] - El[(n2, l2)] for l1 in range(n1) for l2 in range(n2)]
            entries.append((n1, n2, np.dot(ws, es) / np.sum(ws), None))
    entries = [e for e in entries if e[2] > B_keV * 1.0001]
    if not entries:
        return {}
    eps = np.array([(e[2] - B_keV) / HARTREE_KEV for e in entries])
    ks = np.sqrt(2 * eps + (eps / C_AU) ** 2) if GRID['kin'] == 'rel' else np.sqrt(2 * eps)
    # electron grid: uniform, resolves the fastest continuum electron and the muon region (n >= 4)
    rmu4 = 16.0 / mg.Zm
    h = min(0.15 / ks.max(), rmu4 / 25.0, 0.02 / zstar) * GRID['hfac']
    rmax = 32.0 * ne * ne / zstar * GRID['rfac']
    nr = int(rmax / h) + 2
    re = np.arange(nr) * h
    ub = u_hydrogenic(ne, le, zstar, re)
    rinv = np.zeros(nr); rinv[1:] = 1.0 / re[1:]
    # interpolation of electron-grid cumulative integrals onto the muon grid
    rm = mg.r
    idx = np.clip((rm / h).astype(int), 0, nr - 2); frac = rm / h - idx
    out = {}
    ne_ = len(entries)
    for L in range(0, Lmax + 1):
        pen_L = penetration or (L == 0 and monopole_always_pen)
        if L == 0 and not pen_L:
            continue
        for lf in range(abs(le - L), le + L + 1):
            if (le + L + lf) % 2:
                continue
            ang_e = (2 * lf + 1) * threej0(le, L, lf) ** 2
            if ang_e == 0:
                continue
            Iel = np.zeros(ne_); K = np.zeros((ne_, len(rm))) if pen_L else None
            for c0 in range(0, ne_, chunk):
                kk = ks[c0:c0 + chunk]
                uf = u_coulomb(lf, zstar, kk, h, nr)
                f = uf * ub[None, :]
                gL1 = f * rinv[None, :] ** (L + 1); gL1[:, 0] = 0.0
                Iel[c0:c0 + chunk] = np.trapezoid(gL1, dx=h, axis=1)
                if pen_L and pen_mode == "av":
                    Kc = kernel_av(ne, le, lf, L, zstar, kk, rm)
                    if pen_ycut > 0:
                        Kc[(zstar / kk) < pen_ycut, :] = 0.0
                    K[c0:c0 + chunk] = Kc
                elif pen_L:
                    gL = f * re[None, :] ** L
                    A_ = np.concatenate([np.zeros((len(kk), 1)), np.cumsum((gL1[:, 1:] + gL1[:, :-1]) * h / 2, axis=1)], axis=1)
                    B_ = np.concatenate([np.zeros((len(kk), 1)), np.cumsum((gL[:, 1:] + gL[:, :-1]) * h / 2, axis=1)], axis=1)
                    Ai = A_[:, idx] * (1 - frac) + A_[:, idx + 1] * frac
                    Bi = B_[:, idx] * (1 - frac) + B_[:, idx + 1] * frac
                    with np.errstate(divide="ignore", invalid="ignore"):
                        Kc = rm[None, :] ** L * Ai - np.where(rm[None, :] > 0, Bi / rm[None, :] ** (L + 1), 0.0)
                    if pen_ycut > 0:
                        Kc[(zstar / kk) < pen_ycut, :] = 0.0
                    K[c0:c0 + chunk] = Kc
            # combine with muon transitions
            for e, (n1, n2, Ee, lls) in enumerate(entries):
                if lls is None:
                    Pm = mg.weighted(n1, n2, K[e]) if pen_L else None
                    lls = [(l1, l2) for l1 in range(n1) for l2 in range(max(0, l1 - L), min(n2 - 1, l1 + L) + 1)]
                else:
                    Pm = None
                ILm = mg.IL(n1, n2, L) if L > 0 else None
                for l1, l2 in lls:
                    a_mu = (2 * l2 + 1) * threej0(l1, L, l2) ** 2
                    if a_mu == 0 or El[(n1, l1)] - El[(n2, l2)] <= B_keV:
                        continue
                    D = ILm[l1, l2] * Iel[e] if L > 0 else 0.0
                    if pen_L:
                        D -= Pm[l1, l2] if Pm is not None else float(np.sum(mg.U[(n1, l1)] * K[e] * mg.w * mg.U[(n2, l2)]))
                    rate = 2 * np.pi * a_mu * ang_e / (2 * L + 1) * D * D / AU_TIME
                    d = out.setdefault((n1, l1, n2, l2), {})
                    d[L] = d.get(L, 0.0) + rate
    return out
