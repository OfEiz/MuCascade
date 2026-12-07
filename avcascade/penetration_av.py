"""Akylas-Vogel approximation of the penetration integral (Vogel 1980, Eqs. 13-17).

The inner electron integral of Eq. (12),
    g(r_mu) = int_0^r_mu u_k(r) u_b(r) (r_mu^L / r^(L+1) - r^L / r_mu^(L+1)) dr ,
is expanded near threshold (large y = Z*/k): the continuum is written as
    u_k = N_c sum_j A_j rho^((j+1)/2) J_(2l+1+j)(2 sqrt(2 rho)),   rho = Z* r,
    A_0 = 1, A_1 = 0, A_2 = -(l+1)/(2 y^2), A_3 = 1/(3 sqrt(2) y^2)            (Vogel Eq. 15)
and the bound electron as its finite polynomial sum over M'. Each universal term integral
    T_{M',j}(tau) = int_0^tau rho^(M'+1) e^(-rho/n') rho^((j+1)/2) J_(2l+1+j)(2 sqrt(2 rho)) (tau^L rho^-(L+1) - rho^L tau^-(L+1)) d rho
is replaced, as in the AV program, by I(tau) = beta tau^(M'+l+2+j) exp(-alpha tau)                (Vogel Eq. 16)
with alpha, beta fitted so that I matches T within ~1% for 0 <= r <= a0/Z, i.e. tau <= Z*/Z ~ 1.  Vogel does not
print the fitted numbers; here the fit is redone on the exact T (least squares in log T on 0 < tau <= 1).
Small-tau limit: beta -> 2^(l+(j+1)/2) (2L+1) / ((2l+1+j)! (p-L)(p+L+1)), p = M'+l+2+j  (Vogel Eq. 17).
Normalization N_c is fixed by matching the exact energy-normalized Coulomb function at r -> 0.
"""
from functools import lru_cache
from math import factorial, sqrt, pi
import numpy as np
from scipy.special import jv
from .wavefunctions import coulomb_norm_c


def _T_exact(ne, M, l, L, j, tau):
    """T_{M',j}(tau) on an array of tau, by cumulative quadrature."""
    rho = np.linspace(0, tau.max(), 4001)[1:]
    base = rho ** (M + 1) * np.exp(-rho / ne) * rho ** ((j + 1) / 2) * jv(2 * l + 1 + j, 2 * np.sqrt(2 * rho))
    a = base * rho ** (-L - 1); b = base * rho ** L
    ca = np.concatenate([[0], np.cumsum((a[1:] + a[:-1]) / 2 * np.diff(rho))])
    cb = np.concatenate([[0], np.cumsum((b[1:] + b[:-1]) / 2 * np.diff(rho))])
    # leading analytic piece on [0, rho_0] is negligible (integrand ~ rho^(p-L-1), p-L-1 >= 0)
    A = np.interp(tau, rho, ca); B = np.interp(tau, rho, cb)
    return tau ** L * A - B / tau ** (L + 1)


@lru_cache(None)
def fit_params(ne, M, l, L, j, taumax=1.0):
    """(beta, alpha) of Vogel Eq. (16) for one term, fitted on 0 < tau <= taumax."""
    p = M + l + 2 + j
    tau = np.linspace(0.02, taumax, 60)
    T = _T_exact(ne, M, l, L, j, tau)
    beta0 = 2 ** (l + (j + 1) / 2) * (2 * L + 1) / (factorial(2 * l + 1 + j) * (p - L) * (p + L + 1))
    if np.any(T <= 0):          # sign change inside the fit window (does not happen for tau <= 1): keep leading term
        return beta0, 0.0
    # log T - p log tau = log beta - alpha tau  -> linear least squares
    yv = np.log(T) - p * np.log(tau)
    Aa = np.vstack([np.ones_like(tau), -tau]).T
    (lb, alpha), *_ = np.linalg.lstsq(Aa, yv, rcond=None)
    return float(np.exp(lb)), float(alpha)


def kernel_av(ne, le, lf, L, zstar, k, r):
    """AV approximation of g(r) (same normalization as the exact kernel in rates.py) on muon radii r; k array."""
    k = np.atleast_1d(k)
    y = zstar / k
    amp = np.sqrt(2.0 / (pi * k)) * coulomb_norm_c(lf, -y) * k ** (lf + 1)
    Nc = amp / zstar ** (lf + 1) * factorial(2 * lf + 1) / 2 ** (lf + 0.5)
    Nb = (2.0 / ne) ** 1.5 * sqrt(factorial(ne + le) * factorial(ne - le - 1) / (2 * ne))
    Aj = [np.ones_like(y), np.zeros_like(y), -(lf + 1) / (2 * y * y), 1.0 / (3 * sqrt(2) * y * y)]
    tau = np.asarray(r) * zstar
    tot = np.zeros((len(k), len(tau)))
    for M in range(le, ne):
        b = (-1) ** (M - le) * (2.0 / ne) ** M / (factorial(ne - M - 1) * factorial(le + M + 1) * factorial(M - le))
        for j in (0, 2, 3):
            beta, alpha = fit_params(ne, M, lf, L, j)
            p = M + lf + 2 + j
            tot += (b * Aj[j])[:, None] * (beta * tau ** p * np.exp(-alpha * tau))[None, :]
    return (Nc * sqrt(zstar) * Nb)[:, None] * tot
