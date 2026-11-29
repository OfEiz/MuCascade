"""Muonic-atom cascade (radiative E1 + dipole Auger), Z = 6..41.\n\ncascade(Z, A, ...): constant electron-availability factors fK (K shell) and fO (outer shells);\n  Fe-calibrated defaults: P(l) ~ 1 + 0.10 l at n0 = 20, fK = 0.82, fO = 1.19.\nSee cascade_iso.py for the isolated-atom (finite electron reservoir) variant.\n"""
import numpy as np, json, sys
from scipy.special import genlaguerre, gammaln, factorial
from scipy.integrate import trapezoid
c = 137.035999; Ha = 0.0272113862   # keV
# ---------- conversion coefficients (hydrogenic bound, Numerov continuum, energy-normalised)
def u_bound(n, l, Z, r):
    rho = 2*Z*r/n; lnN = 0.5*(3*np.log(2*Z/n) + gammaln(n-l) - np.log(2*n) - gammaln(n+l+1))
    return r*np.exp(lnN - rho/2 + l*np.log(np.maximum(rho, 1e-300)))*genlaguerre(n-l-1, 2*l+1)(rho)
def u_cont(l, Z, eps, r):
    h = r[1]-r[0]; rr = np.maximum(r, 1e-12); k2 = 2*eps + 2*Z/rr - l*(l+1)/rr**2
    f = 1 + h*h*k2/12; u = np.zeros_like(r); u[1] = r[1]**(l+1)
    for i in range(1, len(r)-1):
        u[i+1] = ((12 - 10*f[i])*u[i] - f[i-1]*u[i-1])/f[i+1]
        if abs(u[i+1]) > 1e200: u[:i+2] *= 1e-200
    m = slice(int(0.8*len(r)), len(r)-1); kl = np.sqrt(np.maximum(k2[m], 1e-12)); up = np.gradient(u, h)[m]
    return u*np.sqrt(2/np.pi/np.median(u[m]**2*kl + up**2/kl))
def alpha_shell(n, l, N, Zb, Zc, E_keV, B_keV=None):
    w = E_keV/Ha; B = Zb**2/(2*n**2) if B_keV is None else B_keV/Ha; eps = w - B
    if eps <= 0: return 0.0
    k = np.sqrt(2*eps); rmax = max(40*n**2/Zb, 60/k); npts = int(min(4e5, max(2e4, 40*rmax*k)))
    r = np.linspace(0, rmax, npts); ub = u_bound(n, l, Zb, r); tot = 0.0
    for lf in (l-1, l+1):
        if lf < 0: continue
        uc = u_cont(lf, Zc, eps, r); I = trapezoid(np.where(r > 0, uc*ub/np.maximum(r, 1e-12)**2, 0.0), r)
        tot += max(l, lf)/(2*l+1)*I**2
    return (N/2)*np.pi*c**3/w**3*tot
# ---------- electron structure (element Z-1 binding energies, keV: K, L1, L23, M1, M23, M45, N1)
# approximate electron binding energies (keV) of element Z: K, L1, L23, M1, M23, M45, N1, N23, N45, O1
_LIGHT = {5:(0.188,.0129,.0083,0,0,0,0), 6:(0.284,.0164,.0113,0,0,0,0), 7:(0.410,.0204,.0145,0,0,0,0), 8:(0.543,.0286,.0136,0,0,0,0), 9:(0.697,.0340,.0174,0,0,0,0),
        10:(0.870,.0485,.0216,0,0,0,0), 11:(1.071,.0636,.0306,.0051,0,0,0), 12:(1.303,.0887,.0496,.0076,0,0,0), 13:(1.560,.1177,.0728,.0060,.0060,0,0),
        14:(1.839,.1495,.0995,.0080,.0080,0,0), 15:(2.146,.189,.136,.0100,.0100,0,0), 16:(2.472,.2292,.1647,.0120,.0100,0,0), 17:(2.822,.2702,.2000,.0130,.0130,0,0),
        18:(3.206,.3263,.2484,.0293,.0159,0,0), 19:(3.608,.377,.294,.034,.018,0,.004), 20:(4.038,.438,.347,.044,.025,.005,.006), 21:(4.492,.498,.401,.051,.028,.007,.006),
        22:(4.966,.561,.457,.059,.033,.004,.007), 23:(5.465,.627,.516,.066,.037,.002,.007), 24:(5.989,.696,.579,.074,.042,.002,.007), 25:(6.539,.769,.644,.084,.048,.004,.007),
        26:(7.112,.845,.713,.093,.053,.004,.007), 27:(7.709,.926,.786,.101,.060,.003,.008), 28:(8.333,1.008,.861,.112,.068,.004,.008)}
BIND = {k: tuple(v) + (0,)*(10 - len(v)) for k, v in _LIGHT.items() if k < 20}
BIND.update({20:(4.038,.438,.347,.044,.025,.005,.006,0,0,0),21:(4.492,.498,.401,.051,.028,.007,.006,0,0,0),22:(4.966,.561,.457,.059,.033,.004,.007,0,0,0),
 23:(5.465,.627,.516,.066,.037,.002,.007,0,0,0),24:(5.989,.696,.579,.074,.042,.002,.007,0,0,0),25:(6.539,.769,.644,.084,.048,.004,.007,0,0,0),
 26:(7.112,.845,.713,.093,.053,.004,.007,0,0,0),27:(7.709,.926,.786,.101,.060,.003,.008,0,0,0),28:(8.333,1.008,.861,.112,.068,.004,.008,0,0,0),
 29:(8.979,1.096,.943,.120,.074,.002,.008,0,0,0),30:(9.659,1.194,1.032,.137,.087,.010,.009,0,0,0),31:(10.367,1.298,1.130,.158,.106,.018,.010,.006,0,0),
 32:(11.103,1.415,1.232,.181,.126,.029,.012,.006,0,0),33:(11.867,1.527,1.341,.204,.145,.042,.015,.006,0,0),34:(12.658,1.654,1.454,.232,.164,.055,.020,.006,0,0),
 35:(13.474,1.782,1.570,.257,.186,.070,.027,.006,0,0),36:(14.326,1.921,1.700,.289,.217,.089,.024,.011,0,0),37:(15.200,2.065,1.834,.322,.243,.111,.030,.015,0,.004),
 38:(16.105,2.216,1.966,.358,.274,.134,.038,.020,0,.005),39:(17.038,2.373,2.111,.395,.305,.157,.046,.026,.003,.006),40:(17.998,2.532,2.263,.431,.338,.180,.052,.029,.003,.006),
 41:(18.986,2.698,2.413,.469,.370,.205,.058,.034,.003,.006)})
def config(Z):
    """ground-state occupations of neutral element Z: list of (n, l, N)"""
    if Z <= 20:
        occ, left = [], Z
        for (n, l, cap) in [(1,0,2),(2,0,2),(2,1,6),(3,0,2),(3,1,6),(4,0,2)]:
            k = min(cap, left); left -= k
            if k: occ.append((n, l, k))
        return occ
    occ = [(1,0,2),(2,0,2),(2,1,6),(3,0,2),(3,1,6)]
    d3 = {21:1,22:2,23:3,24:5,25:5,26:6,27:7,28:8,29:10}.get(Z, 10 if Z >= 30 else 0); s4 = {24:1,29:1}.get(Z, 2)
    occ += [(3,2,d3),(4,0,s4)]
    if Z >= 31: occ.append((4,1,min(Z-30,6)))
    if Z >= 39: occ.append((4,2,{39:1,40:2,41:4}[Z]))
    if Z >= 37: occ.append((5,0,{37:1,38:2,39:2,40:2,41:1}[Z]))
    return [o for o in occ if o[2] > 0]
def slater(occ, Ze):
    grp = lambda n, l: (n, 0 if l < 2 else 1); out = []
    for (n, l, N) in occ:
        S = 0.0
        for (n2, l2, N2) in occ:
            cnt = N2 - (1 if (n2, l2) == (n, l) else 0)
            if grp(n, l) == grp(n2, l2): S += (0.30 if n == 1 else 0.35)*cnt
            elif l < 2: S += (0.85 if n2 == n-1 else 1.0 if n2 < n-1 else 0.0)*N2
            else: S += 1.0*N2 if (n2 < n or (n2 == n and l2 < 2)) else 0.0
        out.append((n, l, N, max(Ze - S, 1.0)))
    return out
def Bshell(Zel, n, l):
    b = BIND[Zel]; return {(1,0):b[0],(2,0):b[1],(2,1):b[2],(3,0):b[3],(3,1):b[4],(3,2):b[5],(4,0):b[6],(4,1):b[7],(4,2):b[8],(5,0):b[9]}.get((n, l), 0.0)
# ---------- muonic hydrogenic E1 radiative rates (Z = 1 units; branching ratios scale-free)
NMAX = 20
rr = np.linspace(1e-6, 2.6*NMAX**2 + 60, 60000)
U = {(n, l): u_bound(n, l, 1.0, rr) for n in range(1, NMAX+1) for l in range(n)}
ARAD = {}
for (n, l) in U:
    for n2 in range(1, n):
        for l2 in (l-1, l+1):
            if 0 <= l2 < n2:
                w = 0.5*(1/n2**2 - 1/n**2); R = trapezoid(U[(n,l)]*U[(n2,l2)]*rr, rr)
                ARAD[(n,l,n2,l2)] = (4/3)*w**3/c**3*max(l, l2)/(2*l+1)*R**2
def cascade(Z, A, a=0.10, b=0.0, fK=0.82, fO=1.19, n0=20, stat_alpha=None):
    mr = 105.658/(1 + 105.658/(A*931.494)); B1 = (Z/137.036)**2*mr/2*1e3
    Ze = Z - 1; occ = slater(config(Z), Ze); inner = {1:0, 2:2, 3:10, 4:28, 5:36}; cache = {}
    def alphas(n, n2):
        if (n, n2) not in cache:
            E = B1*(1/n2**2 - 1/n**2); aK = aO = 0.0
            for (ne, le, N, Zb) in occ:
                Bk = Bshell(Ze, ne, le)
                if Bk <= 0 or E <= Bk: continue
                a_ = alpha_shell(ne, le, N, Zb, max(Ze - inner[ne], 1.0), E, Bk)
                if ne == 1: aK += a_
                else: aO += a_
            cache[(n, n2)] = (aK, aO)
        return cache[(n, n2)]
    pop = {(n, l): 0.0 for n in range(1, NMAX+1) for l in range(n)}
    ls = np.arange(n0); w = (2*ls + 1)*np.exp(stat_alpha*ls) if stat_alpha is not None else np.maximum(1 + a*ls + b*ls**2, 0); w /= w.sum()
    for l in range(n0): pop[(n0, l)] = w[l]
    out = {}
    for k in ARAD: out.setdefault((k[0], k[1]), []).append(k)
    X = {}
    for n in range(n0, 1, -1):
        for l in range(n):
            p = pop[(n, l)]
            if p == 0 or (n, l) == (2, 0): continue
            tr = out[(n, l)]; Wt = []
            for k in tr:
                aK, aO = alphas(k[0], k[2]); Wt.append(ARAD[k]*(1 + fK*aK + fO*aO))
            S = sum(Wt)
            for k, wk in zip(tr, Wt):
                pop[(k[2], k[3])] += p*wk/S; X[k] = p*ARAD[k]/S
    return X, pop[(2, 0)]
if __name__ == "__main__":
    import time; t = time.time()
    aK = alpha_shell(1,0,2,23.7,24.0,21.568); aL = alpha_shell(2,0,2,19.85,22.0,21.568) + alpha_shell(2,1,6,19.85,22.0,21.568); aV = alpha_shell(1,0,2,21.7,22.0,15.311)
    print(f"ICC check: Mn K {aK:.3f} (3.306), L {aL:.3f} (0.316); V K {aV:.3f} (7.637)")
    X, P2s = cascade(26, 56); print(f"Fe: model P(2s) = {100*P2s:.2f}% (earlier 3.94%)")
    X, P2s = cascade(29, 63); print(f"Cu: (3p->2s)/(3d->2p) = {X[(3,1,2,0)]/X[(3,2,2,1)]:.4f} (earlier 0.0213), P(2s) = {100*P2s:.2f}% (earlier 3.63%); time {time.time()-t:.0f}s")

# ---------- fine structure: statistical j-splitting of E1 lines and point-nucleus Dirac energies (no hyperfine anywhere)
from math import factorial as _f, sqrt as _sqrt
def _tri(a, b, c):
    return _f(int(round(a + b - c)))*_f(int(round(a - b + c)))*_f(int(round(-a + b + c)))/_f(int(round(a + b + c)) + 1)
def sixj(a, b, c, d, e, f):
    """Wigner 6j symbol {a b c; d e f} (Racah formula); half-integers allowed."""
    for t in ((a, b, c), (a, e, f), (d, b, f), (d, e, c)):
        if t[2] > t[0] + t[1] + 1e-9 or t[2] < abs(t[0] - t[1]) - 1e-9 or abs((sum(t)) - round(sum(t))) > 1e-9: return 0.0
    pre = _sqrt(_tri(a, b, c)*_tri(a, e, f)*_tri(d, b, f)*_tri(d, e, c))
    lo = int(round(max(a + b + c, a + e + f, d + b + f, d + e + c))); hi = int(round(min(a + b + d + e, b + c + e + f, a + c + d + f)))
    s = 0.0
    for k in range(lo, hi + 1):
        s += (-1)**k*_f(k + 1)/(_f(int(round(k - a - b - c)))*_f(int(round(k - a - e - f)))*_f(int(round(k - d - b - f)))*_f(int(round(k - d - e - c)))
                                 *_f(int(round(a + b + d + e - k)))*_f(int(round(b + c + e + f - k)))*_f(int(round(a + c + d + f - k))))
    return pre*s
def fs_weights(l, l2):
    """fractions of an E1 (l -> l2) line in each (j -> j2) component, for statistically populated upper j"""
    w = {}
    for j in ([l + 0.5, l - 0.5] if l else [0.5]):
        for j2 in ([l2 + 0.5, l2 - 0.5] if l2 else [0.5]):
            if abs(j - j2) <= 1: w[(j, j2)] = (2*j + 1)*(2*j2 + 1)*sixj(l, j, 0.5, j2, l2, 1)**2
    tot = sum(w.values()); return {k: v/tot for k, v in w.items()}
def dirac_energy(Z, A, n, l, j):
    """binding energy (keV, negative) of a point-nucleus Dirac level with reduced mass; no finite size, QED or screening"""
    mr = 105.658/(1 + 105.658/(A*931.494)); za = Z/137.035999; k = j + 0.5
    return (mr/_sqrt(1 + (za/(n - k + _sqrt(k*k - za*za)))**2) - mr)*1e3
def lines(Z, A, X, ymin=0.0):
    """j-resolved line list [(E_keV, yield per muon, (n, l, j), (n2, l2, j2))] from cascade yields X"""
    out = []
    for (n, l, n2, l2), y in X.items():
        for (j, j2), w in fs_weights(l, l2).items():
            if y*w > ymin: out.append((dirac_energy(Z, A, n, l, j) - dirac_energy(Z, A, n2, l2, j2), y*w, (n, l, j), (n2, l2, j2)))
    return sorted(out)

# ---------- v2: accurate level energies + tabulated conversion coefficients ----------------------------------------
def alpha_tables(Z, A, Emax, npts=48):
    """conversion coefficient per occupied electron subshell on a log energy grid (element Z-1 electrons around the muonic atom).
    returns list of (n_e, l_e, B_keV, logE_grid, log_alpha_grid)"""
    Ze = Z - 1; occ = slater(config(Z), Ze); inner = {1:0, 2:2, 3:10, 4:28, 5:36}; out = []
    for (ne, le, N, Zb) in occ:
        B = Bshell(Ze, ne, le)
        if B <= 0 or B >= Emax: continue
        Es = np.exp(np.linspace(np.log(B*1.002), np.log(Emax*1.05), npts))
        al = np.array([alpha_shell(ne, le, N, Zb, max(Ze - inner[ne], 1.0), E, B) for E in Es])
        out.append((ne, le, B, np.log(Es), np.log(np.maximum(al, 1e-300))))
    return out
def alpha_interp(tables, E):
    """(alpha_K, alpha_outer) at transition energy E (keV) from alpha_tables"""
    aK = aO = 0.0
    for (ne, le, B, lE, la) in tables:
        if E <= B: continue
        a = float(np.exp(np.interp(np.log(E), lE, la)))
        if ne == 1: aK += a
        else: aO += a
    return aK, aO
def transition_energy(Z, A, n, l, n2, l2, levels=None):
    """(n,l)->(n2,l2) energy in keV: statistically weighted over j components from `levels`, else point Dirac"""
    if levels is None: levels = {}
    E = 0.0
    for (j, j2), w in fs_weights(l, l2).items():
        e1 = levels.get((n, l, j)); e2 = levels.get((n2, l2, j2))
        if e1 is None: e1 = dirac_energy(Z, A, n, l, j)
        if e2 is None: e2 = dirac_energy(Z, A, n2, l2, j2)
        E += w*(e1 - e2)
    return E

def cascade_v2(Z, A, levels=None, a=0.10, b=0.0, fK=0.82, fO=1.19, n0=20, stat_alpha=None, tables=None, return_energies=False):
    """Cascade with real transition energies. levels: {(n,l,j): E_keV} (e.g. mudirac/hybrid); None -> point Dirac.
    Radiative rates: hydrogenic radial integrals scaled by (E/E_Bohr)^3. Auger: tabulated conversion coefficients at E.
    Defaults are the Fe-calibrated parameters of the original model."""
    mr = 105.658/(1 + 105.658/(A*931.494)); B1 = (Z/137.036)**2*mr/2*1e3
    Et = {}
    for (n, l, n2, l2) in ARAD:
        if n <= n0: Et[(n, l, n2, l2)] = transition_energy(Z, A, n, l, n2, l2, levels)
    tables = tables or alpha_tables(Z, A, 1.05*max(Et.values()))
    pop = {(n, l): 0.0 for n in range(1, NMAX + 1) for l in range(n)}
    ls = np.arange(n0); w = (2*ls + 1)*np.exp(stat_alpha*ls) if stat_alpha is not None else np.maximum(1 + a*ls + b*ls**2, 0); w /= w.sum()
    for l in range(n0): pop[(n0, l)] = w[l]
    out = {}
    for k in ARAD: out.setdefault((k[0], k[1]), []).append(k)
    X = {}
    for n in range(n0, 1, -1):
        for l in range(n):
            p = pop[(n, l)]
            if p == 0 or (n, l) == (2, 0): continue
            tr = out[(n, l)]; Wt = []
            for k in tr:
                E = Et[k]; EB = B1*(1/k[2]**2 - 1/k[0]**2)
                aK, aO = alpha_interp(tables, E)
                Wt.append(ARAD[k]*(E/EB)**3*(1 + fK*aK + fO*aO))
            S = sum(Wt)
            for k, wk in zip(tr, Wt):
                aK, aO = alpha_interp(tables, Et[k]); rad = wk/(1 + fK*aK + fO*aO)
                pop[(k[2], k[3])] += p*wk/S; X[k] = p*rad/S
    return (X, pop[(2, 0)], Et) if return_energies else (X, pop[(2, 0)])

def level_table(element, isotope, Z, A, nmax=20, electrons="1s2", n_mudirac=7, wd="."):
    """accurate level energies up to nmax: mudirac for n <= n_mudirac (if the executable exists), hybrid above;
    otherwise point Dirac + first-order screening. Nuclear polarization is NOT included (about 1 % of the
    finite-size shift; eV-level for low-n s states, irrelevant for cascade rates)."""
    import os
    from screening_pert import k_screen
    try:
        import mudirac_levels as ml
        if not os.path.exists(ml.MUDIRAC): raise FileNotFoundError(ml.MUDIRAC)
        md = ml.levels(element, isotope, n_mudirac, electrons, wd=wd)
        md = {k: v for k, v in md.items() if k[0] <= n_mudirac}
        lev, _ = ml.hybrid_levels(md, Z, A, nmax, Nel=2 if electrons == "1s2" else 0)
        return lev
    except Exception as e:
        print(f"  (mudirac unavailable: {e}; using point Dirac + screening)")
        Nel = 2 if electrons == "1s2" else 0
        return {(n, l, j): dirac_energy(Z, A, n, l, j) + (k_screen(n, l, Z, A, Z - 1.3125, Nel) if Nel else 0.0)
                for n in range(1, nmax + 1) for l in range(n) for j in ([l + 0.5, l - 0.5] if l else [0.5])}
