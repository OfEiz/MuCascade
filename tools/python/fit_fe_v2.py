"""Refit of the Hartmann et al. (1976) muonic-Fe intensities with cascade_v2 (accurate level energies).
Data and observable mapping copied verbatim from the original fit_fe.py."""
import json, time, numpy as np
from scipy.optimize import minimize
import muon_cascade as mc
# ---- Hartmann et al. 1976, intensities per 100 stopped muons (exp, err)
K = {2:(71.61,1.65),3:(8.17,.25),4:(2.82,.12),5:(1.75,.12),6:(2.24,.11),7:(2.10,.08),8:(1.54,.07),9:(2.03,.09),10:(1.44,.07),11:(1.37,.07),12:(1.38,.07),
     13:(.58,.06),14:(.64,.06),15:(.40,.06),16:(.21,.06),17:(.21,.06),18:(.26,.06),19:(.27,.06),20:(.27,.06)}
NS2P = {3:(1.22,.30),4:(.62,.12),5:(.34,.08)}
NP2S = {3:(1.21,.10),4:(.46,.06),5:(.36,.04),6:(.43,.04),7:(.34,.04),8:(.29,.04),9:(.42,.03),10:(.17,.03),11:(.33,.03),13:(.18,.03),14:(.16,.03),15:(.08,.03),16:(.07,.03),17:(.05,.03),18:(.09,.03)}
ND2P = {3:(44.05,1.28),4:(6.79,.26),5:(3.03,.14)}
NDS2P = {6:(2.99,.12),7:(2.65,.09),8:(1.30,.05),12:(.47,.05),15:(.33,.05),16:(.26,.05),18:(.21,.05)}   # nd+ns -> 2p
M = {4:(33.21,1.17),5:(7.80,.46),6:(4.57,.37),7:(2.55,.20),8:(1.19,.10),9:(1.93,.19),10:(1.07,.17),11:(.68,.13),12:(.34,.06),13:(.23,.15)}
N = {5:(25.66,1.75),6:(5.63,.85),7:(2.63,.14),8:(1.54,.43),9:(.90,.22),10:(.82,.13),11:(.24,.10),12:(.26,.10),13:(.15,.03)}
O = {6:(9.9,5.0),7:(2.62,.28),8:(.73,.06),9:(1.14,.16),10:(.48,.06),11:(.45,.09),12:(.41,.06),13:(.24,.08)}
def model(X):
    g = lambda n,l,n2,l2: X.get((n,l,n2,l2), 0.0)*100
    tot = lambda n, n2: sum(v for k,v in X.items() if k[0] == n and k[2] == n2)*100
    pred = []
    for n,(e,s) in K.items(): pred.append(("K", n, e, s, g(n,1,1,0)))
    for n,(e,s) in NS2P.items(): pred.append(("ns2p", n, e, s, g(n,0,2,1)))
    for n,(e,s) in NP2S.items(): pred.append(("np2s", n, e, s, g(n,1,2,0)))
    for n,(e,s) in ND2P.items(): pred.append(("nd2p", n, e, s, g(n,2,2,1)))
    for n,(e,s) in NDS2P.items(): pred.append(("nds2p", n, e, s, g(n,2,2,1)+g(n,0,2,1)))
    for ser, D, n2 in (("M", M, 3), ("N", N, 4), ("O", O, 5)):
        for n,(e,s) in D.items(): pred.append((ser, n, e, s, tot(n, n2)))
    return pred

def make(levels):
    tab = mc.alpha_tables(26, 56, 380.0)
    def chi2(p, verbose=False):
        a, lfK, lfO, b = p
        X, P2s = mc.cascade_v2(26, 56, levels=levels, a=a, b=b, fK=np.exp(lfK), fO=np.exp(lfO), tables=tab)
        pr = model(X); c2 = sum(((m - e)/np.hypot(s, 0.10*e))**2 for _, _, e, s, m in pr)
        return (c2, pr, P2s, X) if verbose else c2
    return chi2
if __name__ == "__main__":
    t = time.time(); lev = mc.level_table("Fe", 56, 26, 56, nmax=20); print("Fe level table:", len(lev), "levels")
    res = {}
    for lab, L in (("point Dirac", None), ("mudirac + hybrid", lev)):
        chi2 = make(L)
        c0 = chi2([0.0987, np.log(0.821), np.log(1.189), 0.0])
        r = minimize(chi2, [0.0987, np.log(0.821), np.log(1.189), 0.0], method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-4, "fatol": 1e-3})
        c2, pr, P2s, X = chi2(r.x, verbose=True); ndf = len(pr) - 4
        a, fK, fO, b = r.x[0], np.exp(r.x[1]), np.exp(r.x[2]), r.x[3]
        print(f"{lab:17s}: chi2 with old parameters {c0:.1f}; refit a={a:.4f} b={b:.5f} fK={fK:.3f} fO={fO:.3f}  chi2/ndf={c2:.1f}/{ndf}={c2/ndf:.2f}  P(2s)={100*P2s:.2f}%  "
              f"sum np->2s={100*sum(v for k, v in X.items() if k[1] == 1 and k[2] == 2 and k[3] == 0):.2f}% (meas 4.9%)", flush=True)
        res[lab] = dict(a=a, b=b, fK=fK, fO=fO, chi2=c2, ndf=ndf, P2s=P2s)
    json.dump(res, open("fit_fe_v2.json", "w"), indent=1); print(f"({time.time() - t:.0f} s)")
