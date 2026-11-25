"""Stage 10: the rule tables of the article, generated from wheel.json.

engine rule:    tr(R X Y) -> (-1)^{|X||Y|} n tr(R E1 E2)
conventions:    c = -c_hat, b = -b_hat      (so that Q_0 c_hat = c_hat^2)
physical:       gamma = phib, beta = -psi1, b_hat = -i f
"""
import json, os
OUT = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUT, "wheel.json")))["configuration 0: wheels"]
par = {"c": 1, "g": 0, "b": 0, "be": 1}
hat = {"c": -1, "g": 1, "b": -1, "be": 1}
kap = {"c": 1, "g": 1, "b": -1j, "be": -1}
phys = {"c": "c", "g": "phib", "b": "f", "be": "psi1"}
names = {"c": "c", "g": "gamma", "b": "b", "be": "beta"}
out = {"holomorphic": {}, "physical": {}}
for key, entries in r.items():
    X, Y = key.split(",")
    for e in entries:
        w = [t.split("(")[0] for t in e["monomial"].split()]
        if "R" in w[:2] or any(t.startswith("#") for t in w):
            continue                                   # spectator flavour
        E1, E2 = w[0], w[1]
        n = int(e["n1,n2,n3"][0])
        nh = (-1) ** (par[X] * par[Y]) * n * hat[X] * hat[Y] * hat[E1] * hat[E2]
        out["holomorphic"].setdefault(f"{names[X]} {names[Y]}", []).append(f"{nh:+d} {names[E1]} {names[E2]}")
        cp = nh * kap[E1] * kap[E2] / (kap[X] * kap[Y])
        cs = (f"{int(cp.real):+d}" if abs(cp.imag) < 1e-12 else f"{int(cp.imag):+d}i")
        out["physical"].setdefault(f"{phys[X]} {phys[Y]}", []).append(f"{cs} {phys[E1]} {phys[E2]}")
for k, v in out.items():
    print(k)
    for kk, vv in v.items():
        print(f"   {kk:14s} -> {'  '.join(vv)}")
json.dump(out, open(os.path.join(OUT, "tables.json"), "w"), indent=1)
