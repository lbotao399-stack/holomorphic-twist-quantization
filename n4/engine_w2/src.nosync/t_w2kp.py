import numpy as np, json
import hk2 as H
H.activate('new')
import w2_KP as KP, w2dens as D, w2dfun as DF, w2_xieta as XE, w2fun as W, w2_run_eng1 as R1
print('antisymmetry gate', KP.antisym_gate(), flush=True)
b, bp = KP.R5.BK, KP.R5.BP; print("b, bp", b, bp)
gSP = D.gpoly(lambda mm: W.SP(mm, bp, 'all'), 1)
SK = DF.S_K(b)
X = D.brd(gSP, 1, SK).scale(-KP.sgn(1, 1))
gens = {'Delta': DF.S_Delta()}
for (i, j) in XE.OMB:
    gens['M%d%d' % (i, j)] = DF.S_M(XE.antis(4, i, j))
R = np.random.default_rng(78)
def rpol(t):
    B_ = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B_))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B_)).astype(complex)
cfgs = [(t1, rpol(t1), t2, rpol(t2), R1.MOMS[R.integers(0, 6)]) for (t1, t2) in R1.BOS for _ in range(6)]
coef, res, scale = XE.fit_bracket({'X': X, 'gens': gens}, cfgs)
print('[K,P] fit residual', res, 'scale', scale, {k: str(v) for k, v in coef.items() if abs(v) > 1e-9}, '(b,bp)', np.dot(b, bp))
print('b ^ bp', np.outer(b, bp) - np.outer(bp, b))
