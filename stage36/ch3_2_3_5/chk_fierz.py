#!/usr/bin/env python3
"""Ch3-2: the three-field identity behind the rank deficiency of the order-g^3 glueball basis,
   [ T1 + 2 T2 - T3 + 1/2 T4 ]_{three fields} = 0,
and its origin  T1 + 2T2 - T3 + 1/2 T4 = d_{+a}( f.lambdabar^a + V^a.E ) + (four fields),
with the two-component Fierz identity  f^(2).lambdabar^a + V^a.[V_b, lambdabar^b] = 0.  -> out/fierz.json"""
import json, warnings
import numpy as np, sympy as sp
import lib36 as L, ops36 as O
import ana_glue as G
warnings.filterwarnings("ignore")
ext3 = G.ext3; free = ["C", "D", "E"]; syms = L.syms_for(ext3)
T1, T2, T3, T4 = (b for _, b in G.mes(ext3))
comb = {}
for c, Tm in [(1, T1), (2, T2), (-1, T3), (0.5, T4)]:
    comb = L.add_cdict(comb, {k: v * c for k, v in Tm.items()})
n_comb = L.fit(comb, [], free, syms)[3] if comb else 0.0
# Fierz: f^(2).lambdabar^a + V^a.[V_b, lambdabar^b]  for each a (two-field-free, three-field matrix elements)
out = {"norm[T1+2T2-T3+T4/2]_g3": n_comb}
for a in (0, 1):
    fnl = O.bracket(O.Vp(0), O.Vp(1))
    left = O.contract(fnl, O.lbN(1 - a))                 # f^(2) . lambdabar^a  (lambdabar^0 = lambdabar_1, lambdabar^1 = -lambdabar_0)
    sgn = 1 if a == 0 else -1
    def VlbAll(lab):
        out_ = []
        for (b, c), e in O.EPS.items():
            out_ += [(e * k, cc, fs) for (k, cc, fs) in O.bracket(O.Vp(b), O.lbN(c))(lab)]
        return out_
    right = O.contract(O.Vp(1 - a), VlbAll)               # V^a . [V_b, lambdabar^b]
    me = L.add_cdict({k: v * sgn for k, v in O.me(left, ext3).items()}, {k: v * sgn for k, v in O.me(right, ext3).items()})
    out[f"norm[Fierz a={a}]"] = L.fit(me, [], free, syms)[3] if me else 0.0
print(out)
json.dump(out, open(L.OUT / "fierz.json", "w"), indent=1)

# two-field part: T1 + 2T2 - T3 + T4/2 = d_{+a}( f_lin.lambdabar^a + V^a.E_lin )
ext2 = G.ext2
T1b, T2b, T3b, T4b = (b for _, b in G.mes(ext2))
lhs = {}
for c, Tm in [(1, T1b), (2, T2b), (-1, T3b), (0.5, T4b)]:
    lhs = L.add_cdict(lhs, {k: v * c for k, v in Tm.items()})
fl = O.add(O.d(O.Vp(1), "+", 0), O.scale(O.d(O.Vp(0), "+", 1), -1))
El = O.add(O.d(O.lbN(1), "+", 0), O.scale(O.d(O.lbN(0), "+", 1), -1))
def rhs_op(_lab=None):
    out_ = []
    for (a, b), e in O.EPS.items():
        Xb = O.add(lambda lab: O.contract(fl, O.lbN(b))(), lambda lab: O.contract(O.Vp(b), El)())
        out_ += [(e * k, cc, fs) for (k, cc, fs) in O.d(Xb, "+", a)(None)]
    return out_
rhs = O.me(rhs_op, ext2)
diff = L.add_cdict(lhs, rhs, -1)
out["norm[two-field identity residual]"] = L.fit(diff, [], ["C", "D"], L.syms_for(ext2))[3] if diff else 0.0
out["norm[two-field lhs]"] = L.fit(lhs, [], ["C", "D"], L.syms_for(ext2))[3]
print(out)
json.dump(out, open(L.OUT / "fierz.json", "w"), indent=1)
