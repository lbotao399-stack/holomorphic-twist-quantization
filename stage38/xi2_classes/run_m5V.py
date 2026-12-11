#!/usr/bin/env python3
"""The whole lam lam^dd V xi xi channel (omega = 0, zero external momenta), colours (E, A, G) = (1, 2, 0):
  Q1 = Y_Ld + gauge + gauge,  Q2 = Y_Ld + VVV + gauge   (the V part of row (m5))
  and, from out_extra_P4_P1p_P1pp.pkl, P1' (= 0) and P1''.
Prediction of the table row (m5), -1/2 hbar C2 alpha_g (g5 xi lam^dd_A) xibar g5 gammabar^mu (nabla_mu lam)^A:
  R_1(total) = (C2/2) C^A_{GE} S1 = +1 * S1  (su(2)),  S1 = (g5 xi)^a (xibar g5 g^mu lam) V_mu  (basis_LLdV.py)."""
import pickle, time, sys
import engine38 as E
import vertices38 as V
from calib_m5_m6 import sym_xi, show
from basis_LLdV import decompose

t0 = time.time()
ring0 = E.Ring(E.Eng(0, 0))
ext = [("L", None, "E"), ("Ld", None, "A"), ("V", None, "G"), ("xi", None, "x"), ("xi", None, "x")]
cols = {"E": 1, "A": 2, "G": 0}
out = {}
out["Q1"] = ring0.run([V.Y_Ld(), V.gauge(), V.gauge()], ext, cols, multiplicity=2)
print("Q1 (Y_Ld + gauge + gauge):"); show(out["Q1"]); print("  time %.1fs" % (time.time() - t0), flush=True)
out["Q2"] = ring0.run([V.Y_Ld(), V.VVV(), V.gauge()], ext, cols)
print("Q2 (Y_Ld + VVV + gauge):"); show(out["Q2"]); print("  time %.1fs" % (time.time() - t0), flush=True)
pickle.dump(out, open("out_m5V.pkl", "wb"))
prev = pickle.load(open("out_extra_P4_P1p_P1pp.pkl", "rb"))
out["P1p"], out["P1pp"] = prev["P1p"], prev["P1pp"]
tot = {}
for name in ("Q1", "Q2", "P1p", "P1pp"):
    for k, arr in out[name].get((), {}).items():
        c, ok, _ = decompose(arr)
        print(f"{name} n^{k}: R on basis", {kk: str(v) for kk, v in c.items()}, "exact fit:", ok)
        tot[k] = tot[k] + arr if k in tot else arr
for k, arr in sorted(tot.items()):
    c, ok, _ = decompose(arr)
    print(f"TOTAL n^{k}:", {kk: str(v) for kk, v in c.items()}, "exact fit:", ok)
print("prediction of (m5) with nabla: R_0 = 0, R_1 = 1 * S1")
