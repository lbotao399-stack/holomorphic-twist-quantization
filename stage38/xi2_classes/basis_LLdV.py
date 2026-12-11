#!/usr/bin/env python3
"""Lorentz structures for the channel lam_e lam^dd^a V_mu xi xi (array axes [e, a, mu, x1, x2], xi-symmetrized):
  S1 = (g5 xi)^a (xibar g5 g^mu lam)     [the (m5) structure]
  S2 = xi^a (xibar g^mu lam)       S3 = (g^mu g^nu xi)^a (xibar g_nu lam)      S4 = (xibar g^mu xi) lam^a
  S5 = (g^mu xi)^a (xibar lam)     S6 = (g^mu g5 xi)^a (xibar g5 lam)          S7 = (g5 g^mu g^nu xi)^a (xibar g5 g_nu lam)
Independent subset found by exact elimination; decompose(arr) returns coefficients and a residual flag."""
import itertools
import numpy as np
import engine38 as E
from calib_m5_m6 import sym_xi

GAM, G5, CUP, ONE4 = E.GAM, E.G5, E.CUP, E.ONE4
CG = [E.mm(CUP, GAM[m]) for m in range(4)]


def st(pairs):
    """pairs: function mu -> list of (M, B) with term M[a, x1] * (CUP B)[x2, e]"""
    a = E.zeros((4, 4, 4, 4, 4))
    for mu in range(4):
        for M, B in pairs(mu):
            CB = E.mm(CUP, B)
            for e, aa, x1, x2 in np.ndindex(4, 4, 4, 4):
                a[e, aa, mu, x1, x2] = a[e, aa, mu, x1, x2] + M[aa, x1] * CB[x2, e]
    return sym_xi(a, [3, 4])


S = {
    "S1": st(lambda mu: [(G5, E.mm(G5, GAM[mu]))]),
    "S2": st(lambda mu: [(ONE4, GAM[mu])]),
    "S3": st(lambda mu: [(E.mm(GAM[mu], GAM[nu]), GAM[nu]) for nu in range(4)]),
    "S5": st(lambda mu: [(GAM[mu], ONE4)]),
    "S6": st(lambda mu: [(E.mm(GAM[mu], G5), G5)]),
    "S7": st(lambda mu: [(E.mm(G5, GAM[mu], GAM[nu]), E.mm(G5, GAM[nu])) for nu in range(4)]),
}
a = E.zeros((4, 4, 4, 4, 4))
for mu in range(4):
    for e, aa, x1, x2 in np.ndindex(4, 4, 4, 4):
        a[e, aa, mu, x1, x2] = CG[mu][x1, x2] * ONE4[aa, e]
S["S4"] = sym_xi(a, [3, 4])


def solve(cols, target):
    idx = list(np.ndindex(target.shape))
    conj = lambda z: E.GQ(z.re, -z.im)
    dot = lambda x, y: sum((x[i] * conj(y[i]) for i in idx if x[i] and y[i]), E.GQ(0))
    keys = list(cols)
    G = [[dot(cols[k1], cols[k2]) for k2 in keys] for k1 in keys]
    b = [dot(target, cols[k]) for k in keys]
    n = len(keys)
    M = [row[:] + [b[i]] for i, row in enumerate(G)]
    piv_cols, r = [], 0
    for c in range(n):
        p = next((q for q in range(r, n) if M[q][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for q in range(n):
            if q != r and M[q][c]:
                f = M[q][c]
                M[q] = [x - f * y for x, y in zip(M[q], M[r])]
        piv_cols.append(c)
        r += 1
    coef = {keys[c]: M[i][n] for i, c in enumerate(piv_cols)}
    resid = target - sum((cols[k] * v for k, v in coef.items()), E.zeros(target.shape))
    return coef, E.is_zero(resid), [keys[c] for c in piv_cols]


def decompose(arr):
    return solve(S, sym_xi(arr, [3, 4]))


if __name__ == "__main__":
    fierz = S["S3"] - S["S2"] + S["S1"] + S["S4"]
    print("4d Fierz combination S3 - S2 + S1 + S4 = 0 :", E.is_zero(fierz))
    c, ok, ind = solve(S, S["S1"])
    print("independent structures:", ind)
