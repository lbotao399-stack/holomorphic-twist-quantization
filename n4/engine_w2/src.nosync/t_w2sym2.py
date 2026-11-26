import time, numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS
import hk2_tasks as T1
SO = H.SO
xi1 = SO.xi_generic('P'); xi2 = SO.xi_generic('M', coef=(2, -1, 1, 0, 1, 1, -1, 2))
for p in ([1, 2, -1, 1], [0, 1, -2, 1]):
    S = WS.Sym(p); mm = S.mm
    tests = {'T1j': W.T1j(mm, xi1), 'T3': W.T3(mm, xi2), 'AVcs': mm.quad('A', 'cs', lambda i, j, p1, p2: 1 if i == 0 else 0),
             'cbAsV': mm.quad('cb', 'As', lambda i, j, p1, p2: 1 if j == 1 else 0),
             'cbdcb': mm.quad('cb', 'cb', lambda i, j, p1, p2: 1j * p2[2]),
             'lsls': mm.quad('ls', 'ls', lambda i, j, p1, p2: 1 if (i, j) in ((0, 3), (3, 0)) else 0),
             'Nj': T1.F_N(mm, j=True)}
    for nm, F in tests.items():
        C = S.from_ga(F); QG = S.from_ga(mm.Q(F))
        print(p, 'Q gate', nm, 'diff', np.abs(S.Q(C) - QG).max(), '|QF|', np.abs(QG).max())
    # odd G bracket with nonzero result: {N o j, S(xi1)}
    Nj = tests['Nj']; Sx = W.S2xi(mm, xi1)
    BG = S.from_ga(mm.br(Nj, Sx, 1))
    print(p, 'bracket {Noj, S(xi1)} diff', np.abs(WS.Sym.br(S.brmaps(Nj, 1), 1, S.from_ga(Sx)) - BG).max(), '|B|', np.abs(BG).max())
    BG2 = S.from_ga(mm.br(Sx, Nj, 0))
    print(p, 'bracket {S(xi1), Noj} diff', np.abs(WS.Sym.br(S.brmaps(Sx, 0), 0, S.from_ga(Nj)) - BG2).max(), '|B|', np.abs(BG2).max())
    BG3 = S.from_ga(mm.br(tests['T1j'], tests['T3'], 0))
    print(p, 'bracket {T1j(xi1), T3(xi2)} diff', np.abs(WS.Sym.br(S.brmaps(tests['T1j'], 0), 0, S.from_ga(tests['T3'])) - BG3).max(), '|B|', np.abs(BG3).max())
