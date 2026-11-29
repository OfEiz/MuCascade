"""Export the hydrogenic E1 radiative rates (Z = 1, atomic units) of muon_cascade.ARAD to data/arad.json.
Keys "n,l,n2,l2" in the same order as the Python dictionary (the cascade loops over them in this order)."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "python"))
import muon_cascade as mc
json.dump({"note": "E1 rates (4/3) w^3/c^3 max(l,l')/(2l+1) R^2 for Z=1, a.u.; from muon_cascade.ARAD", "nmax": mc.NMAX,
           "rates": [[*k, v] for k, v in mc.ARAD.items()]}, open(os.path.join(os.path.dirname(HERE), "data", "arad.json"), "w"))
