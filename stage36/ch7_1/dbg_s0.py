import sys
sys.path.insert(0, '.')
from oneloop_bubbles import *
E = MarkedEngine("t")
Pt = vadd(P1VEC, P2VEC)
for Z in ("c", "phib"):
    tot = {}
    for c, t2, (L1, L2) in s0_bilinear(E, Z, Pt, P1VEC, P2VEC):
        k = (t2[0], tuple(t2[1]), L1, L2)
        tot[k] = tot[k] + c if k in tot else c
    print(Z, {k: str(v) for k, v in tot.items() if not v.iszero()})
