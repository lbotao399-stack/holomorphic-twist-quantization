#!/usr/bin/env python3
"""Read the engine output of P2, P3 (out_P.pkl): xi-symmetrize, check R_0 = 0, and decompose R_1 on the three
Lorentz-invariant structures  F(G1,G2) := int C^A_BC (xibar G1 lam^B)(xibar G2 lam^C) D^dd_A ,
G in {P+, P-} (P+- = (1 +- gamma5)/2):  F_++ , F_-- , F_+- (= F_-+).
Coefficient of the ordered monomial lam^B_al lam^C_be D^dd_A xi xi (colours A,B,C = 0,1,2, eps_012 = 1):
F(G1,G2) -> X^{al be} + X^{be al}  with  X^{al be} = (xi^T C G1)^al (xi^T C G2)^be ."""
import itertools, pickle
import numpy as np
from fractions import Fraction as Fr
import engine38 as E
import vertices38 as V
from calib_m5_m6 import sym_xi

out = pickle.load(open("out_P.pkl", "rb"))
C2 = 2                                   # su(2) used by the engine
PP = (E.ONE4 + E.G5) * E.GQ(Fr(1, 2))
PM = (E.ONE4 - E.G5) * E.GQ(Fr(1, 2))
CP, CM = E.mm(E.CUP, PP), E.mm(E.CUP, PM)


def F_struct(G1c, G2c):
    """array [al, be, x1, x2] (xi-symmetrized) of F(G1, G2) with C G1 = G1c, C G2 = G2c"""
    a = E.zeros((4, 4, 4, 4))
    for al, be, x1, x2 in np.ndindex(4, 4, 4, 4):
        a[al, be, x1, x2] = G1c[x1, al] * G2c[x2, be] + G1c[x1, be] * G2c[x2, al]
    return sym_xi(a, [2, 3])


BASIS = {"F++": F_struct(CP, CP), "F--": F_struct(CM, CM), "F+-": F_struct(CP, CM)}
# the Delta_0 D^dd structure and (lbar gamma^mu lam)(xibar gamma_mu xi) for reference
F_D0 = sum((F_struct(V.CG[mu], V.CG5G[mu]) for mu in range(4)), E.zeros((4, 4, 4, 4)))
a = E.zeros((4, 4, 4, 4))
for al, be, x1, x2 in np.ndindex(4, 4, 4, 4):
    a[al, be, x1, x2] = sum((V.CG[mu][al, be] * V.CG[mu][x1, x2] for mu in range(4)), E.GQ(0)) * 2
F_VV = sym_xi(a, [2, 3])


def decompose(arr):
    """exact least squares on the 3 basis arrays (they are independent); returns coefficients and residual flag"""
    keys = list(BASIS)
    idx = [i for i in np.ndindex(arr.shape)]
    # solve via normal equations with exact Gaussian rationals (3x3)
    def dot(x, y):
        return sum((x[i] * conj(y[i]) for i in idx), E.GQ(0))
    def conj(z):
        return E.GQ(z.re, -z.im)
    G = [[dot(BASIS[k1], BASIS[k2]) for k2 in keys] for k1 in keys]
    b = [dot(arr, BASIS[k]) for k in keys]
    # Gaussian elimination
    n = len(keys)
    M = [row[:] + [b[i]] for i, row in enumerate(G)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c])
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    coef = {k: M[i][n] for i, k in enumerate(keys)}
    resid = arr - sum((BASIS[k] * coef[k] for k in keys), E.zeros(arr.shape))
    return coef, E.is_zero(resid)


print("Delta_0 D^dd structure on the basis (Fierz zero at d=4 expected):", decompose(F_D0))
print("(lbar g^mu lam)(xibar g_mu xi) on the basis:", decompose(F_VV))
res = {}
for P in ("P2", "P3"):
    r = out[P][()]
    R0 = sym_xi(r.get(0, E.zeros((4, 4, 4, 4))), [2, 3])
    R1 = sym_xi(r.get(1, E.zeros((4, 4, 4, 4))), [2, 3])
    print(f"{P}: R_0 (xi-symmetrized) == 0 :", E.is_zero(R0))
    c, ok = decompose(R1)
    # Fin = -2 R_1/(16 pi^2) hbar g^3 = -(R_1/C2) * hbar C2 alpha_g g ;  report coefficient per hbar C2 alpha_g g
    fin = {k: v * E.GQ(Fr(-1, C2)) for k, v in c.items()}
    print(f"{P}: R_1 = ", c, " exact fit:", ok)
    print(f"{P}: Fin = hbar C2 alpha_g g x ", fin)
    res[P] = (c, fin)
tot = {k: res["P2"][1][k] + res["P3"][1][k] for k in BASIS}
print("P2 + P3: Fin = hbar C2 alpha_g g x", tot)
pickle.dump({"res": res, "tot": tot}, open("out_P_analysis.pkl", "wb"))
