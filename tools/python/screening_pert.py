"""First-order electron-screening shift of muonic levels (keV) from a hydrogenic electron cloud; nonrelativistic muon."""
import numpy as np
from scipy.special import genlaguerre, gammaln
from scipy.integrate import trapezoid
a0_fm = 52917.72109; amu_keV = 931494.10242; mmu_keV = 105658.3755; me_keV = 510.99895; e2_keVfm = 1.43996448e-3*1e3/1e3   # e^2 = 1.44 MeV fm = 1440 keV fm
e2 = 1439.96448e-3*1e3   # keV fm
def u_bound(n, l, Z, r, a):   # hydrogenic radial u = r R, Bohr radius a (fm)
    rho = 2*Z*r/(n*a); lnN = 0.5*(3*np.log(2*Z/(n*a)) + gammaln(n - l) - np.log(2*n) - gammaln(n + l + 1))
    return r*np.exp(lnN - rho/2 + l*np.log(np.maximum(rho, 1e-300)))*genlaguerre(n - l - 1, 2*l + 1)(rho)
def k_screen(n, l, Z, A, Zeff, Nel=2):
    """shift of muon level (n, l) from Nel 1s electrons with effective charge Zeff (keV, positive = less bound)"""
    mr = mmu_keV/(1 + mmu_keV/(A*amu_keV)); a_mu = a0_fm*me_keV/mr; beta = Zeff/a0_fm
    r = np.linspace(1e-3, 6*n*n*a_mu/Z + 50, 40000); u = u_bound(n, l, Z, r, a_mu)
    V = e2*(1/r - np.exp(-2*beta*r)*(1/r + beta))                     # potential energy of the muon in one 1s electron's field, outside-in
    V_far = e2/r
    return Nel*(trapezoid(u**2*V_far, r) - trapezoid(u**2*(V_far - V), r))
