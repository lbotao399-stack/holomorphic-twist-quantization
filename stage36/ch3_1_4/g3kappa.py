"""Ch3-4: kappa-contracted (adjoint, eta = kappa) order-g^3 lambdabar-channel coefficient of
kappa^{AB} phibar_A fhat_B, in units of the covariant completion of the order-g^2 term (d phibar) lambdabar alone
(the normalization of eq:bmhv-matter-g3-sum), per diagram, and the same for the full off-shell order-g^2 output
(d phibar) lambdabar + b phibar d lambdabar.  Usage: python3 g3kappa.py VARIANT"""
import json, pickle, sys
import numpy as np
import sympy as sp
import g3analyze as GA
import majcompare as MC
variant = sys.argv[1]
R = MC.reps()["su3_adj"]
s2 = pickle.load(open(f"out/g3_{variant}_O1_2.pkl", "rb"))["store"]
s3 = pickle.load(open(f"out/g3_{variant}_O1_3.pkl", "rb"))["store"]
# split the g^2 output into its b (d phibar) and c (d lambdabar) parts
s2b = {l: {ck: sp.expand(e.subs({GA.c1: 0, GA.c2: 0})) for ck, e in d.items()} for l, d in s2.items()}
s2c = {l: {ck: sp.expand(e.subs({GA.b1: 0, GA.b2: 0})) for ck, e in d.items()} for l, d in s2.items()}
kap = lambda acc: {k: np.einsum("aacde->cde", v) for k, v in acc.items()}
pb = kap(GA.covariant_prediction_O1(s2b, R))
pc = kap(GA.covariant_prediction_O1(s2c, R))
act = kap(GA.actual_O1(s3, R))
def ratio(x, y):
    keys = set(x) | set(y)
    num = sum(np.vdot(np.ravel(y.get(k, 0 * next(iter(y.values())))), np.ravel(x.get(k, 0 * next(iter(y.values()))))) for k in keys)
    den = sum(np.vdot(np.ravel(v), np.ravel(v)) for v in y.values())
    r = num / den
    res = max(float(np.abs(x.get(k, 0) - r * y.get(k, 0)).max()) for k in keys)
    return complex(r), res
out = {}
r_cb, res_cb = ratio(pc, pb)
out["conn' / conn (completion of the phibar d lambdabar term relative to that of (d phibar) lambdabar)"] = [r_cb.real, r_cb.imag, res_cb]
r, res = ratio(act, pb)
out["g3 lambdabar-channel total / completion of (d phibar) lambdabar"] = [r.real, r.imag, res]
per = {}
for lab in sorted(s3):
    a = kap(GA.actual_O1(s3, R, {lab}))
    rr, rs = ratio(a, pb)
    per[lab] = [round(rr.real, 10), round(rr.imag, 10), rs]
out["per diagram"] = per
# g^2: coefficient b of phibar d lambdabar relative to a of (d phibar) lambdabar, kappa-contracted
g2 = GA.numeric(s2, R, ["A", "B", "C", "D"], [GA.b1, GA.b2, GA.c1, GA.c2] + list(GA.LB))
vals = {m: np.einsum("aacd->cd", T)[0, 0] for m, T in g2.items()}
out["g2 kappa-contracted monomials (b1,b2,c1,c2,lb1,lb2): coefficient of delta_CD"] = {str(k): [v.real, v.imag] for k, v in vals.items() if abs(v) > 1e-12}
print(json.dumps({k: v for k, v in out.items() if k != "per diagram"}, indent=1))
for k, v in per.items():
    print("   ", k, v)
json.dump(out, open(f"out/g3kappa_{variant}.json", "w"), indent=1)
