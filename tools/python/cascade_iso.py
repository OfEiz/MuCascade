import numpy as np, sys, json
import muon_cascade as c2
def alphas_table(Z, A):
    mr = 105.658/(1 + 105.658/(A*931.494)); B1 = (Z/137.036)**2*mr/2*1e3
    Ze = Z - 1; occ = c2.slater(c2.config(Z), Ze); inner = {1:0, 2:2, 3:10, 4:28}; tab = {}
    for n in range(2, c2.NMAX + 1):
        for n2 in range(1, n):
            E = B1*(1/n2**2 - 1/n**2); aK = aO = 0.0
            for (ne, le, N, Zb) in occ:
                Bk = c2.Bshell(Ze, ne, le)
                if Bk <= 0 or E <= Bk: continue
                a_ = c2.alpha_shell(ne, le, N, Zb, max(Ze - inner[ne], 1.0), E, Bk)
                if ne == 1: aK += a_
                else: aO += a_
            tab[(n, n2)] = (aK, aO)
    return tab
def cascade_iso(Z, tab, ne0, alpha, n0=16, flat=False):
    """isolated atom/molecule: finite electron reservoir ne0 at n0 (non-integer = mixture), no external refilling"""
    Nout = max(Z - 2, 1); Nmax = int(np.ceil(ne0)) + 1
    w_lo = np.ceil(ne0) - ne0; Ns = [(int(np.floor(ne0)), w_lo if ne0 % 1 else 1.0), (int(np.ceil(ne0)), 1 - w_lo if ne0 % 1 else 0.0)]
    pop = {}
    ls = np.arange(n0); wl = np.ones(n0) if flat else (2*ls + 1)*np.exp(alpha*ls); wl /= wl.sum()
    for N, wN in Ns:
        if wN <= 0: continue
        for l in range(n0): pop[(n0, l, N)] = pop.get((n0, l, N), 0) + wN*wl[l]
    out = {}
    for k in c2.ARAD: out.setdefault((k[0], k[1]), []).append(k)
    X = {}; P2s = 0.0
    for n in range(n0, 1, -1):
        for l in range(n):
            for N in range(Nmax, -1, -1):
                p = pop.get((n, l, N), 0.0)
                if p == 0 or (n, l) == (2, 0): continue
                tr = out[(n, l)]; ch = []
                for k in tr:
                    aK, aO = tab[(k[0], k[2])]
                    aeff = (aK*min(N, 2)/2 if N >= 1 else 0.0) + aO*min(max(N - 2, 0), Nout)/Nout
                    ch.append((k, c2.ARAD[k], c2.ARAD[k]*aeff))
                S = sum(r + a for _, r, a in ch)
                for k, r, a in ch:
                    pop[(k[2], k[3], N)] = pop.get((k[2], k[3], N), 0) + p*r/S
                    if a > 0: pop[(k[2], k[3], N - 1)] = pop.get((k[2], k[3], N - 1), 0) + p*a/S
                    X[k] = X.get(k, 0) + p*r/S
    P2s = sum(v for (n, l, N), v in pop.items() if (n, l) == (2, 0))
    return X, P2s
def series(X, n2):
    o = {}
    for (n, l, m, l2), y in X.items():
        if m == n2: o[n] = o.get(n, 0) + y
    return o
def report(lab, X, P2s, meas=None):
    L, B, M = series(X, 1), series(X, 2), series(X, 3); r = X[(3,1,2,0)]/X[(3,2,2,1)]
    s = f"{lab:24s}: ratio {r:.4f} | Y2→1 {L.get(2,0):.3f} Y3→1 {L.get(3,0):.3f} Y4→1 {L.get(4,0):.3f} | Y3→2 {B.get(3,0):.3f} Y4→2 {B.get(4,0):.3f} | Y4→3 {M.get(4,0):.3f} Y5→3 {M.get(5,0):.3f} | P2s {100*P2s:.2f}%"
    if meas: s += f"\n{'':24s}  Kirch measured: Y2→1 {meas[0]} Y3→1 {meas[1]} Y4→1 {meas[2]} | Y3→2 {meas[3]} Y4→2 {meas[4]} | Y4→3 {meas[5]} Y5→3 {meas[6]}"
    print(s, flush=True); return r
if __name__ == "__main__":
    K = {"O2": (8, 16, 6.2, 0.065, (0.888, 0.040, 0.022, 0.801, 0.029, 0.740, 0.044)), "N2": (7, 14, 4.7, 0.040, (0.927, 0.027, 0.012, 0.834, 0.037, 0.766, 0.044)),
         "Ne": (10, 20, 4.7, 0.090, (0.938, 0.024, 0.007, 0.872, 0.028, 0.820, 0.031)), "CH4": (6, 12, 5.7, -0.065, (0.842, 0.061, 0.020, 0.665, 0.065, 0.571, 0.066))}
    res = {}
    for name in sys.argv[1:]:
        Z, A, ne0, al, meas = K[name]; tab = alphas_table(Z, A); X, P2s = cascade_iso(Z, tab, ne0, al)
        res[name] = report(f"{name} (ne={ne0}, α={al})", X, P2s, meas)
    json.dump(res, open("iso_valid.json", "w"))
