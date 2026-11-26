import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
import hk2 as H
H.activate('new')
import hk2mode as HM
p = np.array([1, 2, -1, 1]); b = np.array([1, -1, 2, 1])
mm = HM.MM56(p, 'new')
d = lambda q, mu: 1j * q[mu]
# sector parts of S(P_b) in the new frame
SPV = mm.quad('A', 'As', lambda i, j, p1, p2: (1j * (b @ p1)) * (i == j) if i < 4 else 0) + \
      mm.quad('c', 'cs', lambda i, j, p1, p2: -(1j * (b @ p1)))
SPperp = mm.quad('A', 'As', lambda i, j, p1, p2: (1j * (b @ p1)) * (i == j) if i >= 4 else 0)
SPcb = mm.quad('cb', 'cbs', lambda i, j, p1, p2: -(1j * (b @ p1)))
SPl = mm.quad('l', 'ls', lambda i, j, p1, p2: -(1j * (b @ p1)) * (i == j))
for nm, F in (('S(P)_V', SPV), ('S(P)_perp', SPperp), ('S(P)_cbar', SPcb), ('S(P)_lam', SPl), ('S(P)_V+cbar', SPV + SPcb)):
    QF = mm.Q(F)
    print(nm, 'Q-closed:', not QF.t, len(QF.t))
