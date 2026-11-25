"""Stage 15: the complete linear part of the map between physical and holomorphic operators.

For the free chiral and vector multiplets twisted at xi_0, prints
  p^*  : each generator h_a of the holomorphic complex as a closed combination of physical fields
         and antifields (the closed representative), and
  iota^*: each physical field and antifield restricted to the holomorphic fields.
v_i, w_i are the symbols of the holomorphic and antiholomorphic derivatives d_i, dbar_i.
The generators h_a are ordered by twisted degree; their type is read from Table 3 of the paper.
"""
import os, sys, json
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage1"))
from split import load, split, models, zero

log = {}
for name, model in models().items():
    d = split(load(model))
    names, iotap, pip, n = d["names"], d["iotap"], d["pip"], d["n"]
    nH = iotap.shape[1]
    ok = zero(pip * iotap - sp.eye(nH)) and zero(d["M"] * iotap - iotap * d["DH"]) and zero(pip * d["M"] - d["DH"] * pip)
    log[f"{name}: p iota = 1 and both are cochain maps"] = ok
    log[f"{name}: twisted degrees of the generators h_0..h_{nH - 1}"] = [str(x) for x in d["hdeg"]]
    P = {}
    for a in range(nH):
        P[f"p^* h{a}"] = " + ".join(f"({sp.factor(iotap[j, a])}) {names[j]}" for j in range(n) if iotap[j, a] != 0)
    log[f"{name}: closed representatives"] = P
    R = {}
    for j in range(n):
        terms = [f"({sp.factor(pip[a, j])}) h{a}" for a in range(nH) if pip[a, j] != 0]
        R[f"iota^* {names[j]}"] = " + ".join(terms) if terms else "0"
    log[f"{name}: restrictions"] = R
    log[f"{name}: differential on the generators (D_H)"] = {
        f"h{a}": " + ".join(f"({d['DH'][b_, a]}) h{b_}" for b_ in range(nH) if d["DH"][b_, a] != 0) or "0" for a in range(nH)}
for k, v in log.items():
    if isinstance(v, dict):
        print(k)
        for kk, vv in v.items():
            print("    ", kk, "=", vv)
    else:
        print(k, ":", v)
json.dump(log, open(os.path.join(HERE, "linear_map.json"), "w"), indent=1, default=str)
