#!/usr/bin/env python3
"""Ch3-2 (2): compare the ghost/antifield channels of s_1(kappa frak f frak f) with the ghost-dependent part of
s_0 B, B the engine-language form of B_glue fixed at c = Phi^dd = 0:
   s_1(kappa frak f frak f) = 6 T1 + s_0 B,   B = -i [ 2 f.L1 - V_a . nabla^a L1 + beta [V_a, V^a] . L1 ],
   L1 := Lambda^dd_1 (antifield of lambda_-; frak f = (i/2) f_N + L1, s_0 L1 = i E at c = 0),
   beta = 3/4 (engine) <-> g/2 (article);  the article's g/6 is beta = 1/4.
Ghost-dependent part of s_0 B (engine BRST: s V = nabla c, every covariant letter rotates by -g[c, .]):
   i (d_a c).(d^a L1)  +  (1 - 2 beta)(-i)... = i (d_a c).(d^a L1) - i (2 beta - 1) (d_a c).[V^a, L1]
-> out/cdd_fit.json"""
import json, warnings
import numpy as np, sympy as sp
import lib36 as L, ops36 as O
import ana_glue as G
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "cdd_offshell.json"))
out = {}
dc = lambda a: O.d(O.ghost(), "+", a)
L1 = O.Ldd(1)
Y0 = O.raise_contract(dc, lambda b: O.d(L1, "+", b))                      # (d_a c).(d^a L1)
Y1 = O.raise_contract(dc, lambda b: O.bracket(O.Vp(b), L1))               # (d_a c).[V^a, L1]
for ch, ext, free, basis, names in [
        ("g2_cLd", [("c", 0, "E"), ("Ld", 1, "G")], ["E", "G"], [Y0], ["(d c).(d L1)"]),
        ("g3_cVLd", [("c", 0, "E"), ("V", 1, "D"), ("Ld", 2, "G")], ["E", "D", "G"], [Y1], ["(d c).[V, L1]"])]:
    tot = {}
    for lab, ent in d[ch].items():
        tot = L.add_cdict(tot, G.kappa(L.to_cdict(ent)))
    syms = L.syms_for(ext)
    other = {ck: sp.expand(e.subs({L.LEGS[len(ext) - 1]["Ld"][1]: 0})) for ck, e in tot.items()}
    other = {k: v for k, v in other.items() if v != 0}
    r, mx, nr, ny = L.fit(tot, [O.me(b, ext) for b in basis], free, syms)
    out[ch] = dict(coeffs={n: str(L.qround(x)) for n, x in zip(names, r)}, resid=mx, norm=ny,
                   components_other_than_lambda_dd_minus=(L.fit(other, [], free, syms)[3] if other else 0.0))
    print(ch, out[ch])
beta = {"article g/6": 0.25, "corrected g/2": 0.75}
out["prediction_g2"] = "i (d c).(d L1)"
out["prediction_g3"] = {k: str(L.qround(-1j * (2 * b - 1))) + " (d c).[V, L1]" for k, b in beta.items()}
print(out["prediction_g3"])
json.dump(out, open(L.OUT / "cdd_fit.json", "w"), indent=1)
