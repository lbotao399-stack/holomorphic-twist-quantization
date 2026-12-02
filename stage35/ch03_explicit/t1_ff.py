"""g^2 f f -> (lambdabar, V): per-diagram finite parts on the BPS sector (derivative order 0)."""
import itertools, sys, time
import sympy as sp
import pdiag as P
sys.path.insert(0, str(P.ROOT / "stage25"))
import run_s1 as RS
ops = RS.operators()
X = ops["ff"]["E"]
ext = [("L", 0, "C"), ("V", 1, "D")]
tot = {}
t0 = time.time()
for L in range(0, 3):
    for seq in itertools.product(RS.ORD, repeat=L):
        st = P.run_seq(X, list(seq), ext, 2, 2)
        for lab, ent in st.items():
            fp = P.finite_poly(ent, ext)
            if not fp: continue
            key = (tuple(v.name for v in seq), lab)
            for ck, e in fp.items():
                kap, gauge, ok, rest = P.AN.gauge_to_f(e, 1)
                print([v.name for v in seq], lab[0], lab[1], ck, "f-form ok:", ok, "gauge var:", sp.factor(gauge), "kappa:", sp.factor(kap), "rest:", sp.factor(rest))
                tot[ck] = tot.get(ck, 0) + e
print("time", time.time()-t0)
for ck, e in tot.items():
    kap, gauge, ok, rest = P.AN.gauge_to_f(sp.expand(e), 1)
    print("TOTAL", ck, ok, sp.factor(kap), P.AN.planar_per_N(ck))
