"""Negative controls: each check must be able to fail."""
import json, sympy as sp
from models import chiral, vector, matrices, xi1, xi2
from bvlin import Q
from linalg import zero
from split import WV, QSQ, w1
from check_bc import divisible

log = {}
# 1. the master-equation test detects a wrong coefficient
ch = chiral()
k2 = sp.Symbol("k2")
S = {k: sp.expand(c.subs(k2, 1)) for k, c in ch.S.items()}
names = ch.alg.names
key = next(k for k in S if {names[k[0]], names[k[1]]} == {"F", "Fb~"})
bad = dict(S); bad[key] = 2 * bad[key]
log["CME holds for solved chiral action"] = ch.alg.bracket(S, S) == {}
log["CME fails when the F-term is doubled"] = ch.alg.bracket(bad, bad) != {}
# 2. the wrong-chirality gauge function d.V - iD is not closed under Q_s
vw = vector(kappa=-sp.I, bg=0)
Mp, *_ = matrices(vw)
nf = Mp.shape[0] // 2
Hs = (Mp - Mp.subs({xi1: 0, xi2: 0}))[:nf, nf:]
log["gauge function d.V - iD lets the twist into the Hessian"] = not zero(Hs)
# 3. the divisibility test
log["divisibility test accepts q^2 * X"] = divisible(sp.Matrix([[sp.expand(QSQ * (w1 + 3))]]))
log["divisibility test rejects w1^2"] = not divisible(sp.Matrix([[w1**2]]))
for k, v in log.items():
    print(f"   {k:58s} {v}")
assert all(log.values())
json.dump(log, open("controls.json", "w"), indent=1)
