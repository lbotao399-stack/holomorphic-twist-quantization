#!/usr/bin/env python3
"""Engine evaluation of P1, P2 and P3 (same external channel as P2) with all Wick contractions."""
import itertools, pickle, time, sys
import numpy as np
from fractions import Fraction as Fr
import engine38 as E
import vertices38 as V
from calib_m5_m6 import sym_xi, show

t0 = time.time()
out = {}
# ---------------- P1: Y_susy -> mixing S_{lam c'} -> ghost line -> g C c lam lam^dd ; externals lam (p), lam^dd (-p), xi xi
eng = E.Eng(1, 1)
ring = E.Ring(eng)
ext = [("L", [1], "E"), ("Ld", [-1], "A"), ("xi", None, "x"), ("xi", None, "x")]
r1, g1 = ring.run([V.Y_susy(), V.mixing(), V.brst_lambda()], ext, {"A": 0, "E": 0}, record=True)
print("P1: contractions x branches with nonzero UV part:", len(g1)); show(r1)
out["P1"] = r1
# ---------------- P2: Y_susy -> D^dd vertex (V internal) -> gauge vertex ; externals lam^B, lam^C, D^dd_A, xi xi
eng0 = E.Eng(0, 0)
ring0 = E.Ring(eng0)
ext = [("L", None, "B"), ("L", None, "C"), ("Dd", None, "A"), ("xi", None, "x"), ("xi", None, "x")]
r2, g2 = ring0.run([V.Y_susy(), V.Dd_vertex(), V.gauge()], ext, {"A": 0, "B": 1, "C": 2}, record=True)
print("P2: contractions with nonzero UV part:", len(g2)); show(r2)
out["P2"] = r2
out["P2_graphs"] = g2
# ---------------- P3: Y_Dd -> gauge -> V -> gauge ; same externals
r3, g3 = ring0.run([V.Y_Dd(), V.gauge(), V.gauge()], ext, {"A": 0, "B": 1, "C": 2}, multiplicity=2, record=True)
print("P3: contractions with nonzero UV part:", len(g3)); show(r3)
out["P3"] = r3
out["P3_graphs"] = g3
# colour-structure checks: externals with repeated colours must vanish
r2b = ring0.run([V.Y_susy(), V.Dd_vertex(), V.gauge()], ext, {"A": 0, "B": 1, "C": 1})
r3b = ring0.run([V.Y_Dd(), V.gauge(), V.gauge()], ext, {"A": 0, "B": 1, "C": 1}, multiplicity=2)
print("P2, P3 at colours (0,1,1) vanish:", all(E.is_zero(a) for d in r2b.values() for a in d.values()),
      all(E.is_zero(a) for d in r3b.values() for a in d.values()))
pickle.dump(out, open("out_P.pkl", "wb"))
print("time %.1fs" % (time.time() - t0))
