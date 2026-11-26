import time, numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS
SO = H.SO
t0 = time.time()
xi1 = SO.xi_generic('P'); xi2 = SO.xi_generic('M', coef=(2, -1, 1, 0, 1, 1, -1, 2))
p = [1, 2, -1, 1]
S = WS.Sym(p)
mm = S.mm
F1 = W.S2xi(mm, xi1); F2 = W.S2xi(mm, xi2)
C1 = S.from_ga(F1); C2_ = S.from_ga(F2)
print('build', round(time.time() - t0, 1))
# Q gate
t = time.time()
QF1 = S.from_ga(mm.Q(F1))
print('Q gate S(xi1):', np.abs(S.Q(C1) - QF1).max(), ' |QF1|', np.abs(QF1).max(), round(time.time() - t, 1))
S2 = W.S2pair(mm, xi1, xi2); CS2 = S.from_ga(S2)
print('Q gate S2:', np.abs(S.Q(CS2) - S.from_ga(mm.Q(S2))).max())
# bracket gate
t = time.time()
g = S.brmaps(F1, 0)
print('brmaps time', round(time.time() - t, 1))
B_ga = S.from_ga(mm.br(F1, F2, 0))
B_m = WS.Sym.br(g, 0, C2_)
print('bracket gate {S(xi1),S(xi2)}:', np.abs(B_m - B_ga).max(), ' |B|', np.abs(B_ga).max())
# odd G: S(P_b)
b = np.array([1, -1, 2, 1])
SPb = W.SP(mm, b, 'all')
gP = S.brmaps(SPb, 1)
BP_ga = S.from_ga(mm.br(SPb, F2, 1))
print('bracket gate {S(P_b),S(xi2)} (odd G):', np.abs(WS.Sym.br(gP, 1, C2_) - BP_ga).max(), '|B|', np.abs(BP_ga).max())
BP2_ga = S.from_ga(mm.br(F2, SPb, 0))
print('bracket gate {S(xi2),S(P_b)} (even G, odd F):', np.abs(WS.Sym.br(S.brmaps(F2, 0), 0, S.from_ga(SPb)) - BP2_ga).max())
# MME with matrices
X = S.Q(CS2) - B_m + S.from_ga(W.SP(mm, W.gam(xi1, xi2)[:4], 'all'))
print('MME matrices max', np.abs(X).max())
# value gate
R = np.random.default_rng(3)
for (t1, t2) in (('lamP', 'AsV'), ('AV', 'lamsP'), ('cb', 'lamM'), ('lamM', 'cb')):
    B1 = H.E.BASIS[t1]; B2 = H.E.BASIS[t2]
    u1 = sum(R.integers(-2, 3) * np.asarray(v) for v in B1).astype(complex)
    u2 = sum(R.integers(-2, 3) * np.asarray(v) for v in B2).astype(complex)
    v_ga = mm.value(F1, [(H.E.SLOT[t1], u1), (H.E.SLOT[t2], u2)])
    v_m = WS.Sym.value(C1, t1, u1, t2, u2)
    print('value gate', t1, t2, complex(float(v_ga.re), float(v_ga.im)), v_m)
print('total', round(time.time() - t0, 1))
