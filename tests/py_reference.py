"""Reference outputs from the Python model (cascade_v2 with mudirac+hybrid levels, adopted Fe v2 parameters)."""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools", "python"))
import muon_cascade as mc, mudirac_levels as ml
P = json.load(open(os.path.join(os.path.dirname(__file__), "..", "tools", "python", "fit_fe_v2.json")))["mudirac + hybrid"]
out = {}
for el, Z, A in (("Fe", 26, 56), ("Cu", 29, 63), ("O", 8, 16)):
    t = time.time()
    md = {tuple(float(x) if i == 2 else int(x) for i, x in enumerate(k.split(","))): v for k, v in json.load(open(f"tools/python/levels_{el}{A}_1s2.json")).items()}
    md = {k: v for k, v in md.items() if k[0] <= 7}
    lev, _ = ml.hybrid_levels(md, Z, A, 20, Nel=2)
    X, P2s, Et = mc.cascade_v2(Z, A, levels=lev, a=P["a"], b=P["b"], fK=P["fK"], fO=P["fO"], return_energies=True)
    Emax = 1.05*max(Et.values())
    out[el] = {"Emax": Emax, "P2s": P2s, "X": {",".join(map(str, k)): v for k, v in X.items()},
               "levels": {f"{k[0]},{k[1]},{k[2]}": v for k, v in lev.items()}}
    print(el, f"P2s={100*P2s:.3f}%  ratio={X[(3,1,2,0)]/X[(3,2,2,1)]:.4f}  {time.time()-t:.0f}s", flush=True)
json.dump(out, open(os.path.join(os.path.dirname(__file__), "py_reference.json"), "w"))
