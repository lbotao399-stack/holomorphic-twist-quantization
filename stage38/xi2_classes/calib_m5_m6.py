#!/usr/bin/env python3
"""Calibration: the engine reproduces rows (m5), (m6) of table s05:eq:subgraphs (Paper I), i.e. the conventions
(propagators, vertex signs, Wick signs, hat algebra, Fin) agree with the paper."""
import itertools, time
import numpy as np
from fractions import Fraction as Fr
import engine38 as E
import vertices38 as V

def sym_xi(arr, xi_axes):
    """symmetrize an array over its xi axes (the output is contracted with xi xi ... )"""
    out = E.zeros(arr.shape)
    perms = list(itertools.permutations(xi_axes))
    for p in perms:
        order = list(range(arr.ndim))
        for a, b in zip(xi_axes, p):
            order[a] = b
        out = out + np.transpose(arr, order)
    return out * E.GQ(Fr(1, len(perms)))

def show(res):
    for pe, d in res.items():
        for npow, arr in d.items():
            nz = sum(1 for i in np.ndindex(arr.shape) if arr[i])
            print("   pexp", pe, "n^%d" % npow, "nonzero entries", nz)


if __name__ == "__main__":
    t0 = time.time()
    eng = E.Eng(1, 1)
    ring = E.Ring(eng)
    C2 = ring.C2
    # ---------------- (m5): Y_Ld (V part) + gauge vertex; externals lam^dd_A (mom -p), lam^E (mom p), xi, xi
    ext = [("Ld", [-1], "A"), ("L", [1], "E"), ("xi", None, "x"), ("xi", None, "x")]
    res = ring.run([V.Y_Ld(), V.gauge()], ext, {"A": 0, "E": 0})
    print("(m5) engine output (coefficient of hbar g^2 N_loop):"); show(res)
    # target: Fin = -(1/2) hbar C2 alpha_g (g5 xi)_a lam^dd^a  xibar g5 gamma^mu d_mu lam  = -2 R_1/(16 pi^2) hbar g^2
    #   => R_1 = (C2/2) * S,  S[ld,e,x1,x2,mu-of-p] = g5[ld,x1] (C g5 g^mu)[x2,e] * i p_mu
    for pe, d in res.items():
        mu = pe.index(1)
        S = E.T((4, 4, 4, 4), lambda ld, e, x1, x2: V.G5[ld, x1] * V.CG5G[mu][x2, e] * E.GQ(0, 1)) if hasattr(E, "T") else None
    S_all = {}
    for mu in range(4):
        S = E.zeros((4, 4, 4, 4))
        for ld, e, x1, x2 in np.ndindex(4, 4, 4, 4):
            S[ld, e, x1, x2] = V.G5[ld, x1] * V.CG5G[mu][x2, e] * E.GQ(0, 1)
        pe = tuple(1 if j == mu else 0 for j in range(4))
        S_all[pe] = sym_xi(S, [2, 3])
    ok5 = True
    for pe, S in S_all.items():
        R1 = sym_xi(res.get(pe, {}).get(1, E.zeros((4, 4, 4, 4))), [2, 3])
        R0 = res.get(pe, {}).get(0, None)
        target = S * E.GQ(Fr(C2, 2))
        ok5 &= E.is_zero(R1 - target)
        if R0 is not None:
            ok5 &= E.is_zero(sym_xi(R0, [2, 3]))
    print("(m5) R_1 == (C2/2) S and R_0 == 0 :", ok5)

    # ---------------- (m6): Y_Ld + D^dd vertex; externals lam^dd_A (mom -p), D^dd (mom p), xi xi xi
    ext = [("Ld", [-1], "A"), ("Dd", [1], "D"), ("xi", None, "x"), ("xi", None, "x"), ("xi", None, "x")]
    res6 = ring.run([V.Y_Ld(), V.Dd_vertex()], ext, {"A": 0, "D": 0})
    print("(m6) engine output:"); show(res6)
    # target: -(1/2) hbar C2 alpha_g (g5 xi)_a lam^dd^a (xibar gbar^mu xi) d_mu D^dd   (colour delta)
    ok6 = True
    for mu in range(4):
        S = E.zeros((4, 4, 4, 4))
        for ld, x1, x2, x3 in np.ndindex(4, 4, 4, 4):
            S[ld, x1, x2, x3] = V.G5[ld, x1] * V.CG[mu][x2, x3] * E.GQ(0, 1)
        pe = tuple(1 if j == mu else 0 for j in range(4))
        S = sym_xi(S, [1, 2, 3])
        R1 = sym_xi(res6.get(pe, {}).get(1, E.zeros((4, 4, 4, 4))), [1, 2, 3])
        ok6 &= E.is_zero(R1 - S * E.GQ(Fr(C2, 2)))
        R0 = res6.get(pe, {}).get(0, None)
        if R0 is not None:
            ok6 &= E.is_zero(sym_xi(R0, [1, 2, 3]))
    print("(m6) R_1 == (C2/2) S and R_0 == 0 :", ok6)
    print("time %.1fs" % (time.time() - t0))
