import numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS, w2dens as D, w2dfun as DF
SO = H.SO
xi = SO.xi_generic('P'); xim = SO.xi_generic('M', coef=(2, -1, 1, 0, 1, 1, -1, 2))
S = WS.Sym([1, 2, -1, 1])
R = np.random.default_rng(1)
def rpol(t):
    B = H.E.BASIS[t]
    c = R.integers(-2, 3, size=len(B))
    return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
for part, Fd in (('ll+Ac+cb', DF.S2_pair(xi, xim)),):
    C = S.from_ga(W.S2pair(S.mm, xi, xim))
    for (t1, t2) in (('lamsP', 'lamsM'), ('lamsM', 'lamsP'), ('lamsP', 'lamsP'), ('AV', 'cs'), ('cs', 'AV'), ('cb', 'cb')):
        u1, u2 = rpol(t1), rpol(t2)
        v1 = D.canon(Fd, t1, u1, t2, u2, [1, 2, -1, 1])[0]; v2 = WS.Sym.value(C, t1, u1, t2, u2)
        print(t1, t2, v1, v2, 'ratio', (v1 / v2) if abs(v2) > 1e-9 else None)
