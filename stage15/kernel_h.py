"""Stage 15: on which physical coordinates does the contracting homotopy vanish?

For a coordinate function x of the physical fields,
        iota_infty^* x = iota^* x - iota_infty^*( s_nonlinear ( h^* x ) ),
so iota_infty^* x = iota^* x exactly, to all orders in the fields, whenever h^* x = 0, and
otherwise the correction is the transfer of the non-linear part of s on h^* x.
This script lists h^* x for every coordinate of the free chiral and vector multiplets.
"""
import os, sys, json
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage1"))
from split import load, split, models, zero

log = {}
for name, model in models().items():
    d = split(load(model))
    names, hp, M, n = d["names"], d["hp"], d["M"], d["n"]
    log[f"{name}: h is a constant matrix"] = all(e.free_symbols == set() for e in hp)
    H, Sx = {}, {}
    for j in range(n):
        col = [(hp[i, j], names[i]) for i in range(n) if hp[i, j] != 0]
        H[f"h^* {names[j]}"] = " + ".join(f"({c}) {nm}" for c, nm in col) if col else "0"
        colM = [(sp.factor(M[i, j]), names[i]) for i in range(n) if M[i, j] != 0]
        Sx[f"(Q+delta) {names[j]}"] = " + ".join(f"({c}) {nm}" for c, nm in colM) if colM else "0"
    log[f"{name}: h^* on coordinates"] = H
    log[f"{name}: coordinates annihilated by h^*"] = [names[j] for j in range(n) if all(hp[i, j] == 0 for i in range(n))]
    log[f"{name}: linear differential on coordinates"] = Sx
for k, v in log.items():
    if isinstance(v, dict):
        print(k)
        for kk, vv in v.items():
            print("    ", kk, "=", vv)
    else:
        print(k, ":", v)
json.dump(log, open(os.path.join(HERE, "kernel_h.json"), "w"), indent=1, default=str)
