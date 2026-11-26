import time, numpy as np
from fractions import Fraction
import hk2 as H
H.activate('new')
import w2fun as W
SO = H.SO
t0 = time.time()
xi1 = SO.xi_generic('P'); xi2 = SO.xi_generic('M', coef=(2, -1, 1, 0, 1, 1, -1, 2))
xi3 = SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1))
def nz(F):
    return sum(1 for v in F.t.values() if not v.iszero())
for p in ([1, 2, -1, 1], [2, 0, 1, -1]):
    mm = W.mm_of(p)
    for (a, b, nm) in ((xi1, xi2, 'pm'), (xi1, xi3, 'pp')):
        G = W.gam(a, b)
        S2 = W.S2pair(mm, a, b)
        QS2 = mm.Q(S2)
        br = mm.br(W.S2xi(mm, a), W.S2xi(mm, b), 0)
        SPG = W.SP(mm, G[:4], 'all')
        X = QS2 - br if hasattr(QS2, '__sub__') else QS2 + br * (-1)
        for c in (1, -1):
            Y = X + SPG * c
            print(p, nm, 'Gamma_V', np.round(G[:4], 3), 'Gamma_perp nonzero', bool(np.abs(G[4:]).max() > 0),
                  'c=%d: #nonzero %d' % (c, nz(Y)), '(QS2 %d, br %d, SP %d)' % (nz(QS2), nz(br), nz(SPG)))
        # without the cbar cbar vertex (negative control)
        S2n = W.S2pair(mm, a, b, cbcb=False)
        Yn = mm.Q(S2n) + br * (-1) + SPG * (-1)
        Yn2 = mm.Q(S2n) + br * (-1) + SPG * (1)
        print('   NEG no cbar cbar vertex: c=-1 #nonzero', nz(Yn), ' c=+1', nz(Yn2))
print('time', time.time() - t0)
