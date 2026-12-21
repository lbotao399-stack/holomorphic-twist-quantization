"""Validation: the general engine at one loop against the Stage 25 ring engine, [E_ff].Gamma^(1) -> lambdabar V."""
import sys, time
import sympy as sp
import eng2, post2
import model as MD
import run_s1 as RS
import analyze as AN

ext = [("L", 0, "C"), ("V", 1, "D")]
TL = eng2.TwoLoop(NE=2, emax=2, maxt=2)
res = {}
pool = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon()]
t = time.time()
n = eng2.run(TL, RS.operators()["ff"]["E"], pool, ext, loops=1, order=2, results=res, maxv=2)
print("contractions", n, "%.1fs" % (time.time() - t))
_, ref = AN.finite_bps("ff", "g2_LV")
mine = res.get("L1", {})
ok = True
for ck in set(mine) | set(ref):
    a = post2.expr(mine.get(ck, {}), ext) if ck in mine else 0
    b = ref.get(ck, (0, 0))[0]
    d = sp.expand(a - b)
    print(ck, "orders present:", post2.orders(mine.get(ck, {})), " finite equal:", d == 0)
    if d != 0:
        ok = False
        print("   engine2:", sp.factor(a)); print("   stage25:", sp.factor(b))
print("ONE-LOOP CHECK", "PASSED" if ok else "FAILED")
assert ref and mine and ok
