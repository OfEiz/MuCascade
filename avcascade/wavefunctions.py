"""Radial wave functions used by the Akylas-Vogel formalism (atomic units throughout: hbar = m_e = e = 1).

All functions return u(r) = r R(r).
- Bound muon: nonrelativistic hydrogenic, point nucleus, reduced mass (Vogel 1980, Sec. III).
- Bound electron: nonrelativistic hydrogenic with an effective charge Z* (Vogel 1980, Eq. 10; Akylas 1978, Sec. 2.6).
- Continuum electron: Coulomb wave in the field of the same Z*, normalized per unit energy,
  u ~ sqrt(2/(pi k)) sin(kr + ...), i.e. <u_E|u_E'> = delta(E - E') (Akylas 1978, Eq. A.11 up to normalization convention).
"""
import numpy as np
try:
    from numba import njit
    HAVE_NUMBA = True
except ImportError:                     # no numba (e.g. Pyodide in the browser): numpy version below, same arithmetic
    HAVE_NUMBA = False

    def njit(*a, **k):
        return (lambda f: f) if not (len(a) == 1 and callable(a[0])) else a[0]
try:                                    # in the browser worker (js/pyworker.js) the loop runs as JavaScript (same arithmetic)
    import js
    _JS_NUMEROV = getattr(js, "mc_numerov", None)
except ImportError:
    _JS_NUMEROV = None
from scipy.special import gammaln, loggamma, eval_genlaguerre


def u_hydrogenic(n, l, Z, r):
    """u = r R_nl for charge Z and unit mass (multiply Z by m_r/m_e for a muon). Normalized: int u^2 dr = 1."""
    rho = 2.0 * Z * np.asarray(r, float) / n
    lnN = 0.5 * (3 * np.log(2.0 * Z / n) + gammaln(n - l) - np.log(2.0 * n) - gammaln(n + l + 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        lp = np.where(rho > 0, l * np.log(np.maximum(rho, 1e-300)), 0.0 if l == 0 else -np.inf)
    return np.asarray(r, float) * np.exp(lnN - rho / 2 + lp) * eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


def coulomb_norm_c(l, eta):
    """Gamow-type factor C_l(eta) = 2^l exp(-pi eta/2) |Gamma(l+1+i eta)| / Gamma(2l+2); F_l(eta, rho) ~ C_l rho^(l+1)."""
    eta = np.asarray(eta, float)
    return np.exp(l * np.log(2.0) - np.pi * eta / 2 + np.real(loggamma(l + 1 + 1j * eta)) - gammaln(2 * l + 2))


@njit(cache=True)
def _numerov_coulomb(l, Z, ks, h, nr, start, amp):
    """Numerov for u'' = (l(l+1)/r^2 - 2Z/r - k^2) u on r_i = i h, u(0) = 0; one row per k.
    start[j] = u(h) for row j; the r = 0 term uses lim_{r->0} Q u from the series u = C r^(l+1)(1 - Z r/(l+1) + ...)."""
    nk = ks.shape[0]
    u = np.zeros((nk, nr))
    h2 = h * h / 12.0
    ll = l * (l + 1.0)
    for j in range(nk):
        k2 = ks[j] * ks[j]
        u[j, 1] = start[j]
        C = amp[j]
        if l == 0:
            q0u0 = -2.0 * Z * C
        elif l == 1:
            q0u0 = 2.0 * C
        else:
            q0u0 = 0.0
        prev_term = -h2 * q0u0                       # (1 - h^2 Q_0/12) u_0 with u_0 = 0
        r = h
        Q1 = ll / (r * r) - 2.0 * Z / r - k2
        cur = u[j, 1]
        for i in range(1, nr - 1):
            r1 = (i + 1) * h
            Q2 = ll / (r1 * r1) - 2.0 * Z / r1 - k2
            nxt = (2.0 * cur * (1.0 + 5.0 * h2 * Q1) - prev_term) / (1.0 - h2 * Q2)
            prev_term = cur * (1.0 - h2 * Q1)
            u[j, i + 1] = nxt
            cur = nxt
            Q1 = Q2
    return u


def _numerov_coulomb_np(l, Z, ks, h, nr, start, amp):
    """Same recursion as _numerov_coulomb, vectorized over k (used without numba)."""
    nk = ks.shape[0]
    u = np.zeros((nk, nr))
    h2 = h * h / 12.0
    ll = l * (l + 1.0)
    k2 = ks * ks
    u[:, 1] = start
    q0u0 = -2.0 * Z * amp if l == 0 else (2.0 * amp if l == 1 else np.zeros(nk))
    prev_term = -h2 * q0u0
    r = h
    Q1 = ll / (r * r) - 2.0 * Z / r - k2
    cur = u[:, 1].copy()
    for i in range(1, nr - 1):
        r1 = (i + 1) * h
        Q2 = ll / (r1 * r1) - 2.0 * Z / r1 - k2
        nxt = (2.0 * cur * (1.0 + 5.0 * h2 * Q1) - prev_term) / (1.0 - h2 * Q2)
        prev_term = cur * (1.0 - h2 * Q1)
        u[:, i + 1] = nxt
        cur = nxt
        Q1 = Q2
    return u


def u_coulomb(l, Z, k, h, nr):
    """Energy-normalized regular Coulomb function (attractive charge Z) on r = i h, i = 0..nr-1; k may be an array.
    Returns array (len(k), nr)."""
    k = np.atleast_1d(np.asarray(k, float))
    eta = -Z / k
    amp = np.sqrt(2.0 / (np.pi * k)) * coulomb_norm_c(l, eta) * k ** (l + 1)    # u ~ amp r^(l+1) near 0
    # power series u = amp r^(l+1) sum_m a_m r^m, a_m [(m+l+1)(m+l) - l(l+1)] = -2Z a_(m-1) - k^2 a_(m-2)
    a = [np.ones_like(k), np.full_like(k, -Z / (l + 1.0))]
    for m in range(2, 12):
        a.append((-2 * Z * a[m - 1] - k * k * a[m - 2]) / ((m + l + 1) * (m + l) - l * (l + 1)))
    ser = sum(am * h ** m for m, am in enumerate(a))
    start = amp * h ** (l + 1) * ser
    start = np.ascontiguousarray(start, float); amp = np.ascontiguousarray(amp, float)
    if HAVE_NUMBA:
        return _numerov_coulomb(l, float(Z), k, float(h), int(nr), start, amp)
    if _JS_NUMEROV is not None:
        from pyodide.ffi import to_js
        res = _JS_NUMEROV(int(l), float(Z), to_js(np.ascontiguousarray(k, float)), float(h), int(nr), to_js(start), to_js(amp))
        return np.frombuffer(res.to_py(), dtype=float).reshape(len(k), int(nr)).copy()
    return _numerov_coulomb_np(l, float(Z), k, float(h), int(nr), start, amp)
