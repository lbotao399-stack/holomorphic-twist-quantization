#!/usr/bin/env python3
"""Normalization of the integrator: the holomorphic fan numerators N_c of stage24/q2_fan.py, integrated with the
heat-kernel cut measure on the holomorphic plane, per cut line.  Stage 24 claims sum_c I_c = vol R_2 = 1/24
(C = 24 [Q_2]).  Usage: python3 fan_ref.py [n]"""
import sys, time, json
import sympy as sp
import integ as IG
import cutint as CI

n_pts = int(sys.argv[1]) if len(sys.argv) > 1 else 30
lines = [("k0", "O", "v0"), ("k1", "O", "v1"), ("k2", "O", "v2"), ("r1", "v0", "v1"), ("r2", "v1", "v2")]
verts = ["O", "v0", "v1", "v2"]
ext = {"O": [(-1, -1)], "v0": [(1, 0)], "v2": [(0, 1)]}
route = IG.scalar_routing(lines, verts, ext, ["k0", "k1"])
T = {lab: sp.Symbol("t_" + lab, positive=True) for lab, _, _ in lines}
U, mom, _ = IG.saddle(route, T)
print("U =", sp.factor(U))
print("route", route)
P1 = (U, 0)
r = lambda j: (-U, 0) if j == 0 else mom[f"r{j}"]
k = lambda j: mom[f"k{j}"]


def Nc(cut):
    kind, m = cut[0], int(cut[1:])
    skip = {m} if kind == "k" else {m - 1, m}
    val = sp.Integer(1)
    for j in range(3):
        if j not in skip:
            val *= IG.eps_coef(k(j), r(j))
    if kind == "r":
        val *= IG.eps_coef(k(m - 1), k(m))
    return sp.expand(val)           # = N_c(saddle) * U^4


res = {}
tot = 0.0
for cut in ["k0", "k1", "k2", "r1", "r2"]:
    t0 = time.time()
    nexpr = Nc(cut)                 # F = U^-2 * nexpr / U^4
    dF = CI.make_dF(nexpr, U, T, cut)
    v = CI.cut_integral(dF, n=n_pts)
    res[cut] = v
    tot += v
    print(cut, v, f"[{time.time() - t0:.0f}s]", flush=True)
print("sum", tot, " 1/24 =", 1 / 24, " ratio", tot * 24)
