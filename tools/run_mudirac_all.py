"""Compute and store MuDirac level tables (neutral Z-1 configuration, Fermi-2, Uehling, n <= 20) for many isotopes.

Usage:
    MUDIRAC=/path/to/patched/mudirac python3 tools/run_mudirac_all.py [El-A ...]

Without arguments: every isotope that has a data/levels/<El><A>_1s2.json table. Tables already stored in
data/levels/<El><A>_neutral.json are not recomputed. See avcascade/mudirac.py and tools/mudirac_patch.md.
"""
import os, re, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from avcascade import mudirac

tags = sys.argv[1:] or sorted(f[:-9] for f in os.listdir(mudirac.OUT) if f.endswith("_1s2.json"))
for tag in tags:
    sym, A = re.match(r"([A-Za-z]+)-?(\d+)", tag).groups()
    d = mudirac.load_or_compute(mudirac.SYM.index(sym), int(A), 20)
    print(f"{tag}: complete to n = {d.get('complete_to_n')}, missing {len(d['missing'])}", flush=True)
