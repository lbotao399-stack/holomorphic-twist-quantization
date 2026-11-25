"""Stage 18: the splitting (iota, p, h') is symplectic: w(iota a at q, ker p at -q) = 0 and w(ker p at q, iota a at -q) = 0,
for the component pairing J[a, a+n] = 1, J[a+n, a] = -1 (field a with antifield a), both multiplets, two momenta.
So the heat kernel splits as K = K_coh + K_ac."""
import sys, os, json
HERE18 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE18, "..", "stage17"))
from fan_original import *
from setup3 import wv
import sympy as sp
OUTDIR = os.path.dirname(os.path.abspath(__file__))
log = {}
for name in ("vector", "chiral"):
    d = split_data(name)
    n2 = d["pip"].shape[1]; half = n2 // 2
    J = sp.zeros(n2, n2)
    for a in range(half):
        J[a, a + half] = 1; J[a + half, a] = -1
    for i, q in enumerate(MOM[:2]):
        mq = neg4(q)
        io_q, pi_q = d["iotap"].subs(wv(q), simultaneous=True), d["pip"].subs(wv(q), simultaneous=True)
        io_m, pi_m = d["iotap"].subs(wv(mq), simultaneous=True), d["pip"].subs(wv(mq), simultaneous=True)
        c1 = sp.simplify(io_q.T * J * sp.Matrix.hstack(*pi_m.nullspace()))
        c2 = sp.simplify(sp.Matrix.hstack(*pi_q.nullspace()).T * J * io_m)
        log[f"{name}, momentum {i}"] = {"w(iota a, ker p) = 0": c1 == sp.zeros(*c1.shape), "w(ker p, iota a) = 0": c2 == sp.zeros(*c2.shape)}
print(log)
json.dump(log, open(os.path.join(OUTDIR, "symplectic_check.json"), "w"), indent=1)
