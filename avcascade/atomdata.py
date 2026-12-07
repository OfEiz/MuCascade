"""Physical constants, muonic level energies and electron-shell data of the Z-1 atom.

Electron data follow the Akylas-Vogel conventions:
- the electrons are those of the Z-1 atom (Vogel 1980, Sec. I);
- K, L and M shells only (Akylas 1978, Sec. 5.1 item 2), each subshell with its own effective charge Z*;
- binding energies from tables (here: X-ray Data Booklet, data/binding_xdb.csv) for element Z-1.
"""
import csv, json, os
from functools import lru_cache
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HARTREE_KEV = 0.0272113862
C_AU = 137.035999
AU_TIME = 2.418884326e-17          # s
HBAR_EVS = 6.582119569e-16
ME_KEV = 510.99895
MMU_KEV = 105658.3755
AMU_KEV = 931494.10242
SYM = ("n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
       "In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi").split()


def red_mass_ratio(A):
    """m_r / m_e for a muon bound to a nucleus of mass number A."""
    mr = MMU_KEV / (1 + MMU_KEV / (A * AMU_KEV))
    return mr / ME_KEV


# ---------------------------------------------------------------- electron shells of the Z-1 atom
SUBSHELLS = [("1s", 1, 0, 2), ("2s", 2, 0, 2), ("2p", 2, 1, 6), ("3s", 3, 0, 2), ("3p", 3, 1, 6), ("3d", 3, 2, 10)]
D3 = {21: 1, 22: 2, 23: 3, 24: 5, 25: 5, 26: 6, 27: 7, 28: 8, 29: 10}   # 3d count of neutral Sc..Cu; Zn and above: 10


def occupancy(Zel):
    """Ground-state K, L, M subshell occupancies of the neutral atom Zel."""
    left = Zel; occ = {}
    for name, n, l, full in SUBSHELLS[:5]:
        occ[name] = min(full, max(left, 0)); left -= occ[name]
    occ["3d"] = 0 if Zel <= 20 else D3.get(Zel, 10)
    return occ


@lru_cache(None)
def _binding_table():
    rows = {}
    with open(os.path.join(ROOT, "data", "binding_xdb.csv")) as f:
        lines = [x for x in f if not x.startswith("#")]
    for r in csv.DictReader(lines):
        rows[int(r["Z"])] = {k: (float(v) if v.strip() else None) for k, v in r.items() if k != "Z"}
    return rows


def binding_keV(Zel, sub):
    """Binding energy (keV) of a subshell of element Zel; spin-orbit partners averaged with weights 2j+1.
    Returns (value, note); value None if the table has no entry."""
    t = _binding_table().get(Zel, {})
    pick = {"1s": [("K", 1)], "2s": [("L1", 1)], "2p": [("L2", 2), ("L3", 4)], "3s": [("M1", 1)], "3p": [("M2", 2), ("M3", 4)],
            "3d": [("M4", 4), ("M5", 6)]}[sub]
    vals = [(t.get(k), w) for k, w in pick if t.get(k) is not None]
    if not vals:
        return None, "not tabulated"
    return sum(v * w for v, w in vals) / sum(w for _, w in vals) / 1e3, "X-ray Data Booklet"


# effective charges ----------------------------------------------------------------
def zstar_vogel(Z, sub):
    """Vogel (1980) Sec. III: Z*_K = 0.975 Z, Z*_L = 0.95 Z - 2.5 (chosen so that hydrogenic E1 ICCs match
    Band et al. 1976 for 10 <= Z <= 30). Z is the muonic-atom charge. M shell: not given by Vogel (returns None)."""
    if sub == "1s":
        return 0.975 * Z
    if sub in ("2s", "2p"):
        return 0.95 * Z - 2.5
    return None


# ---------------------------------------------------------------- muonic level energies
def dirac_energy(Z, A, n, l, j):
    """Point-nucleus Dirac binding energy with reduced mass (keV, negative)."""
    mr = MMU_KEV / (1 + MMU_KEV / (A * AMU_KEV)) / 1e3   # MeV
    za = Z / C_AU; k = j + 0.5
    return (mr / np.sqrt(1 + (za / (n - k + np.sqrt(k * k - za * za))) ** 2) - mr) * 1e3


def level_table(Z, A, nmax, energies="mudirac", log=print):
    """{(n,l,j): E_keV}. Default: MuDirac (Dirac, Fermi-2 nucleus, Uehling, reduced mass, static screening by the
    neutral Z-1 electron configuration), every level a converged MuDirac eigenvalue; the table data/levels/
    <El><A>_neutral.json is computed on first use (about a minute) and cached. Alternatives for comparison: point
    Dirac or Bohr energies."""
    if energies == "bohr":        # nonrelativistic point-Coulomb, reduced mass (degenerate in l and j)
        Ry = red_mass_ratio(A) * HARTREE_KEV * Z * Z / 2
        return ({(n, l, j): -Ry / n ** 2 for n in range(1, nmax + 1) for l in range(n)
                 for j in ([l + 0.5, l - 0.5] if l else [0.5])}, "nonrelativistic point-Coulomb (Bohr)")
    if energies == "dirac":       # point-nucleus Dirac, no screening, no QED
        return ({(n, l, j): dirac_energy(Z, A, n, l, j) for n in range(1, nmax + 1) for l in range(n)
                 for j in ([l + 0.5, l - 0.5] if l else [0.5])}, "point-nucleus Dirac")
    from . import mudirac
    d = mudirac.load_or_compute(Z, A, nmax, log=log)
    md = {tuple(float(x) if i == 2 else int(x) for i, x in enumerate(k.split(","))): v
          for k, v in d["levels_keV"].items()}
    need = [(n, l, j) for n in range(1, nmax + 1) for l in range(n) for j in ([l + 0.5, l - 0.5] if l else [0.5])]
    miss = [s for s in need if s not in md]
    if miss:
        raise RuntimeError(f"MuDirac levels of {SYM[Z]}{A} are complete only up to n = "
                           f"{min(s[0] for s in miss) - 1}; choose n0 <= {min(s[0] for s in miss) - 1}")
    out = {(n, l, j): md[(n, l, j)] for n in range(1, nmax + 1) for l in range(n)
           for j in ([l + 0.5, l - 0.5] if l else [0.5])}
    return out, f"MuDirac: Dirac, Fermi-2 nucleus, Uehling, reduced mass, neutral {SYM[Z - 1]} electron configuration, n <= {d['nmax']}"


def l_energies(levels, nmax):
    """(2j+1)-weighted level energy of each (n,l), keV."""
    E = {}
    for n in range(1, nmax + 1):
        for l in range(n):
            js = [l + 0.5, l - 0.5] if l else [0.5]
            E[(n, l)] = sum((2 * j + 1) * levels[(n, l, j)] for j in js) / sum(2 * j + 1 for j in js)
    return E
