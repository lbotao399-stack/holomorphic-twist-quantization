#!/usr/bin/env python3
"""Checks of ncell's integration-by-parts canonical form.
(1) For every DR cell density of a family, the canonical pieces (cell densities, edge densities, corner masses)
    integrate to the same value as the original density, at random complex theta and momenta (scipy dblquad / quad).
(2) A density that is not a total derivative (delta.p alone on T1) is not reduced to zero."""
import sys, cmath
from collections import defaultdict
import numpy as np
import sympy as sp
from scipy import integrate
sys.path.insert(0, '..'); sys.path.insert(0, '.'); sys.path.insert(0, '../../stage25')
import ncell as NC, dpost as DP, ntaylor as NT

rng = np.random.default_rng(3)
vals = {s: complex(*rng.normal(size=2)) * 0.6 for s in (*DP.al, *DP.be, *NC.B, *NC.C)}
NZ = 1j * (vals[DP.be[0]] * (vals[NC.B[0]] + vals[NC.C[0]]) + vals[DP.be[1]] * (vals[NC.B[1]] + vals[NC.C[1]]))
def corner_exp(cell, which):
    b = np.array([vals[NC.B[0]], vals[NC.B[1]]]); c = np.array([vals[NC.C[0]], vals[NC.C[1]]])
    t1 = np.array([vals[DP.al[0]], vals[DP.al[1]]]); t2 = np.array([vals[DP.be[0]], vals[DP.be[1]]])
    q0, q1 = {"C1": (b, c), "C2": (c, b), "Z": (0 * b, b + c), "W": (b + c, 0 * b)}[which]
    return 1j * (t1 @ q0 + t2 @ q1)
def cint(f2):
    re = integrate.dblquad(lambda w, c_: f2(c_, w).real, 0, 1, 0, lambda c_: 1 - c_, epsabs=1e-12, epsrel=1e-12)[0]
    im = integrate.dblquad(lambda w, c_: f2(c_, w).imag, 0, 1, 0, lambda c_: 1 - c_, epsabs=1e-12, epsrel=1e-12)[0]
    return re + 1j * im
def lint(f1):
    return integrate.quad(lambda t: f1(t).real, 0, 1, epsabs=1e-13)[0] + 1j * integrate.quad(lambda t: f1(t).imag, 0, 1, epsabs=1e-13)[0]
dvals = {NC.D1: vals[DP.al[0]] - vals[DP.be[0]], NC.D2: vals[DP.al[1]] - vals[DP.be[1]]}
def num(expr, extra=()):
    return complex(expr.subs({**vals, **dvals, **dict(extra)}))
def value_original(rho, cell):
    cc = "C1" if cell == "T1" else "C2"
    E = lambda yc, yw: yc * corner_exp(cell, cc) + (1 - yc - yw) * corner_exp(cell, "Z") + yw * corner_exp(cell, "W")
    f = sp.lambdify((NC.YC, NC.YW), rho.subs(vals), "numpy")
    return cint(lambda yc, yw: f(yc, yw) * cmath.exp(E(yc, yw)))
def value_canon(canon):
    tot = 0
    p_ = {}
    for pc, ex in canon.items():
        ex = sp.expand(ex)
        if ex == 0: continue
        if pc[0] == "2D":
            tot += value_original(ex, pc[1])
        elif pc[0] == "corner":
            tot += num(ex) * cmath.exp(corner_exp(None, pc[1]))
        else:
            name, cell = pc
            if name == "eZW":
                ends = ("W", "Z"); cellv = "T1"
            else:
                cellv = cell; ends = ("C1" if cell == "T1" else "C2", "Z" if name == "eCZ" else "W")
            p = NC.B if cellv == "T1" else NC.C
            dsub = {NC.DP_: (vals[DP.al[0]] - vals[DP.be[0]]) * p[0] + (vals[DP.al[1]] - vals[DP.be[1]]) * p[1],
                    NC.DQ_: sum((vals[DP.al[k]] - vals[DP.be[k]]) * (NC.B[k] + NC.C[k]) for k in range(2)),
                    NC.DB_: sum((vals[DP.al[k]] - vals[DP.be[k]]) * NC.B[k] for k in range(2))}
            h = sp.lambdify(NC.T, ex.subs({k: (v.subs(vals) if hasattr(v, "subs") else v) for k, v in dsub.items()}).subs(vals), "numpy")
            e1, e0 = corner_exp(cellv, ends[0]), corner_exp(cellv, ends[1])
            tot += lint(lambda t: complex(h(t)) * cmath.exp(t * e1 + (1 - t) * e0))
    return tot

X, Y, chans = NT.fams("P")["f Psi:P"]
dr = NC.dr_densities("gen", X, Y, NT.with_ghost_channels(chans))
worst = 0
for (bk, lk, cell), rho in dr.items():
    rho = sp.expand(rho)
    if rho == 0 or cell not in ("T1", "T2"): continue
    canon = defaultdict(int); NC.ibp_cell(rho, cell, canon)
    a, b_ = value_original(rho, cell), value_canon(canon)
    worst = max(worst, abs(a - b_) / max(abs(a), 1e-12))
    print(cell, "original %.10f%+.10fj  canonical %.10f%+.10fj" % (a.real, a.imag, b_.real, b_.imag), "pieces", sorted(str(k) for k, v in canon.items() if sp.expand(v) != 0))
print("(1) worst relative difference:", worst)
canon = defaultdict(int); NC.ibp_cell(sp.expand(DP.al[0] * NC.B[0] + DP.al[1] * NC.B[1] - DP.be[0] * NC.B[0] - DP.be[1] * NC.B[1]), "T1", canon)
print("(2) delta.b on T1 ->", {str(k): str(v) for k, v in canon.items() if sp.expand(v) != 0})

# (3) random densities with delta-degree up to 3: the canonical pieces (cell, edges, corners) reproduce the integral
r = np.random.default_rng(7)
worst3 = 0
for trial in range(6):
    cell = "T1" if trial % 2 == 0 else "T2"
    rho = 0
    for _ in range(4):
        a1, a2, b1, b2 = r.integers(0, 2, size=4)
        yc, yw = r.integers(0, 3, size=2)
        rho += int(r.integers(-3, 4)) * DP.al[0] ** a1 * DP.al[1] ** a2 * DP.be[0] ** b1 * NC.YC ** yc * NC.YW ** yw * (NC.B[0] - 2 * NC.C[1]) ** int(b2)
    rho = sp.expand(rho)
    canon = defaultdict(int); NC.ibp_cell(rho, cell, canon)
    a, b_ = value_original(rho, cell), value_canon(canon)
    worst3 = max(worst3, abs(a - b_) / max(abs(a), 1e-12))
    print(cell, "original %.10f%+.10fj  canonical %.10f%+.10fj" % (a.real, a.imag, b_.real, b_.imag), sorted(str(k) for k, v in canon.items() if sp.expand(v) != 0))
print("(3) worst relative difference:", worst3)
