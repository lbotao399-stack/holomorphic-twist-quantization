"""projected external axes + numeric momenta reproduce the symbolic one-loop result at the numeric point"""
import numpy as np, sympy as sp
import eng2, post2
import model as MD
import run_s1 as RS
import analyze as AN
ext = [("L", 0, "C"), ("V", 1, "D")]
pool = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon()]
h0 = [(sp.Rational(3, 10), sp.Rational(-7, 10)), (sp.Rational(11, 10), sp.Rational(2, 5))]
P0 = [eng2.MH @ np.array([float(x) for x in h]) for h in h0]
TL = eng2.TwoLoop(NE=2, emax=2, maxt=2, P0=P0); TL.project = True
res = {}
eng2.run(TL, RS.operators()["ff"]["E"], pool, ext, loops=1, order=2, results=res, maxv=2)
_, ref = AN.finite_bps("ff", "g2_LV")
t0, t1 = sp.symbols("t0 t1")
ok = True
assert ref and res["L1"]
for ck in set(ref) | set(res["L1"]):
    a = post2.expr(res["L1"][ck], ext, projected=True, numeric=True) if ck in res["L1"] else 0
    b = sp.expand(sp.sympify(ref.get(ck,(0,0))[0]).subs({AN.bp[0]: t0 * h0[0][0], AN.bp[1]: t0 * h0[0][1], AN.cp[0]: t1 * h0[1][0], AN.cp[1]: t1 * h0[1][1]}))
    d = sp.expand(a - b)
    good = all(abs(complex(c)) < 1e-11 for c in sp.Poly(d,t0,t1).coeffs())
    ok &= good
    print(ck, good)
print("PROJECTED NUMERIC CHECK", "PASSED" if ok else "FAILED")
assert ok
