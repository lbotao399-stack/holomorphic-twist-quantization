#!/usr/bin/env python3
"""Engine evaluation of the further omega >= 0 xi^2 classes found by enumerate_classes.py:
 P4  : Y_Ld (g C V lam part) -> V -> ghost-gluon (external ghost c) -> c' c line -> g C c lam lam^dd -> lam -> Y_Ld;
       externals lam^dd, lam^dd, c, xi xi  (omega = 0)
 P1' : P1 with one external gluon on the ghost line (ghost-gluon vertex)          externals lam, lam^dd, V, xi xi
 P1'': P1 with one external gluon on the gaugino line (gauge vertex)              externals lam, lam^dd, V, xi xi
(all at zero external momenta: omega = 0 => only the log pole)."""
import pickle, time, sys
import numpy as np
import engine38 as E
import vertices38 as V
from calib_m5_m6 import sym_xi, show

which = sys.argv[1:] or ["P4", "P1p", "P1pp"]
eng0 = E.Eng(0, 0)
ring0 = E.Ring(eng0)
out = {}
t0 = time.time()
if "P4" in which:
    ext = [("Ld", None, "A1"), ("Ld", None, "A2"), ("c", None, "G"), ("xi", None, "x"), ("xi", None, "x")]
    r = ring0.run([V.Y_Ld(), V.ghost_gluon(), V.brst_lambda()], ext, {"A1": 1, "A2": 2, "G": 0})
    print("P4 (colours A1,A2,G = 1,2,0):"); show(r)
    rb = ring0.run([V.Y_Ld(), V.ghost_gluon(), V.brst_lambda()], ext, {"A1": 1, "A2": 1, "G": 0})
    print("P4 (colours 1,1,0) zero:", all(E.is_zero(a) for d in rb.values() for a in d.values()))
    out["P4"] = r
    print("  time %.1fs" % (time.time() - t0), flush=True)
if "P1p" in which:
    ext = [("L", None, "E"), ("Ld", None, "A"), ("V", None, "G"), ("xi", None, "x"), ("xi", None, "x")]
    r = ring0.run([V.Y_susy(), V.mixing(), V.ghost_gluon(), V.brst_lambda()], ext, {"E": 1, "A": 2, "G": 0})
    print("P1' :"); show(r)
    out["P1p"] = r
    print("  time %.1fs" % (time.time() - t0), flush=True)
if "P1pp" in which:
    ext = [("L", None, "E"), ("Ld", None, "A"), ("V", None, "G"), ("xi", None, "x"), ("xi", None, "x")]
    r = ring0.run([V.Y_susy(), V.mixing(), V.brst_lambda(), V.gauge()], ext, {"E": 1, "A": 2, "G": 0})
    print("P1'':"); show(r)
    out["P1pp"] = r
    print("  time %.1fs" % (time.time() - t0), flush=True)
pickle.dump(out, open("out_extra_%s.pkl" % "_".join(which), "wb"))
