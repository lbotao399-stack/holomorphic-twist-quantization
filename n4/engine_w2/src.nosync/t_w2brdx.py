"""gate for the derivative correction of w2dens2.brd_x: {x^nu G, F} two ways with F translation invariant WITH derivatives (S_2 pieces)"""
import numpy as np, time
import hk2 as H
H.activate('new')
import w2dens as D, w2dens2 as D2, w2dfun as DF, w2_KP as KP, w2_ee_mme as EM, w2_run_eng1 as R1, w2_run_eng2 as R2_
SS = [np.asarray(m) for m in H.S1.SS]
e1, e2 = R2_.ETA['P1'], R2_.ETA['M1']
Gp = DF.S_xi(SS[2] @ np.asarray(e1))          # G (translation invariant, parity 0)
Fp = DF.S_xi(SS[1] @ np.asarray(e2))          # F (translation invariant, parity 0, derivative terms T3, T4)
t0 = time.time()
gG = D.gpoly(lambda mm: EM.pf_to_mm(mm, Gp), 0)
gF = D.gpoly(lambda mm: EM.pf_to_mm(mm, Fp), 0)
print('gpolys %.0f s' % (time.time() - t0), flush=True)
nu = 3
X1 = D2.brd_x(gG, 0, nu, Fp)                          # {x^nu G, F}
X2 = D.brd(gF, 0, Gp.times_x(nu)).scale(KP.sgn(0, 0))  # s {F, x^nu G}
R = np.random.default_rng(3)
def rpol(t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
mx = sc = 0.0
for (t1, t2) in R1.BOS + R1.FER:
    for k in range(2):
        u1, u2 = rpol(t1), rpol(t2); p = R1.MOMS[k]
        a = np.array(D.canon_vec(X1, t1, u1, t2, u2, p)); b = np.array(D.canon_vec(X2, t1, u1, t2, u2, p))
        mx = max(mx, float(np.abs(a - b).max())); sc = max(sc, float(np.abs(a).max()))
print('max |brd_x - s brd| = %.3e, scale %.1f (%.0f s)' % (mx, sc, time.time() - t0))
