"""Validation 2: [Delta_0 (x) f lambdabar].Gamma^(1) and [E].Gamma^(1) -> lambdabar lambdabar against Stage 25 (flb0)."""
import sympy as sp
import eng2, post2
import model as MD
import run_s1 as RS
import analyze as AN

ext = [("L", 0, "C"), ("L", 1, "D")]
pool = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon()]
op = RS.operators()["flb0"]
ok = True
for part, X, pinned, sgn in (("E", op["E"], (), 1), ("Delta0", op["O"], (MD.delta0(),), -1)):
    TL = eng2.TwoLoop(NE=2, emax=1, maxt=2)
    res = {}
    eng2.run(TL, X, pool, ext, loops=1, order=2, results=res, pinned=pinned, maxv=2)
    _, ref = AN.finite_bps("flb0", "g2_LL", parts=[part])
    mine = res.get("L1", {})
    assert ref and mine
    for ck in set(mine) | set(ref):
        a = sgn * post2.expr(mine[ck], ext) if ck in mine else 0
        b = ref.get(ck, (0, 0))[0]
        eq = sp.expand(a - b) == 0
        ok &= eq
        print(part, ck, "equal:", eq)
print("ONE-LOOP DELTA CHECK", "PASSED" if ok else "FAILED")
assert ok
