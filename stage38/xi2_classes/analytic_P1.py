#!/usr/bin/env python3
"""Second (analytic) route for P1 and its gauge completions P1', P1'' (README, "P1"):
 (i)  collapse: S_{lam c'} vertex + gaugino line:  (p C_low)(C_up p xi) = p^2 xi  in d dimensions
      (bar: pbar pbar = pbar^2; hat: (g5 Gamma.phat)^2 = phat^2; cross terms: {gamma5, gammabar^mu} = 0);
 (ii) Y(lam + Psi1 + Psi2)|_{Psi1 Psi2} with Psi1 = xi c' (collapsed leg), Psi2 = psi c (leg to g C c lam lam^dd):
      -i C_abc c' c [ (xibar g^R psi)(xibar g_R lam^b) - (xibar g^R lam^c)(xibar g_R psi) + (psibar g^R lam^c)(xibar g_R xi) ]
      with the colour weights of the c' -> c line and the BRST vertex; the hat part of g^R vanishes (single Gamma
      between u's in the leg-free bilinear), the bar part is the Fierz identity (Cg^mu)^{(ab}(Cg_mu)^{c)d} = 0.
 This script checks (i) on the 4x4 factor and (ii) with exact random rational spinors and the su(2) weights."""
import itertools, random
from fractions import Fraction as Fr
import numpy as np
import engine38 as E

random.seed(38)
GAM, G5, CUP, CLOW = E.GAM, E.G5, E.CUP, E.CLOW
F, C2 = E.structure_constants("su2")


def rvec():
    return np.array([E.GQ(Fr(random.randint(-9, 9), random.randint(1, 5)), Fr(random.randint(-9, 9), random.randint(1, 5))) for _ in range(4)], dtype=object)


def bil(a, M, b):
    return sum((a[i] * M[i, j] * b[j] for i in range(4) for j in range(4)), E.GQ(0))


# (i) collapse on the four-dimensional factor
p = [Fr(random.randint(-9, 9), random.randint(1, 4)) for _ in range(4)]
ps = sum((GAM[mu] * E.GQ(p[mu]) for mu in range(4)), E.zeros((4, 4)))
lhs = E.mm(ps, CLOW, CUP, ps)
ok_i = E.is_zero(lhs - E.ONE4 * E.GQ(sum(x * x for x in p)))
ok_anti = all(E.is_zero(E.mm(G5, GAM[mu]) + E.mm(GAM[mu], G5)) for mu in range(4))
print("(i) (pslash C_low)(C_up pslash) = p^2 on the 4d factor:", ok_i, "| {gamma5, gammabar^mu} = 0:", ok_anti)

# (ii) Fierz combination with the derived colour weights, external colours e (lambda) and A (lambda^dd)
okF = True
for trial in range(5):
    xi, psi, lam = rvec(), rvec(), rvec()
    for e, Acol in itertools.product(range(3), repeat=2):
        w1 = sum(F[a, e, c] * F[Acol, a, c] for a in range(3) for c in range(3))      # C_abc C^A_ac, b = e
        w2 = sum(F[a, b, e] * F[Acol, a, b] for a in range(3) for b in range(3))      # C_abc C^A_ab, c = e
        w3 = sum(F[a, b, e] * F[Acol, b, a] for a in range(3) for b in range(3))      # C_abc C^A_ba, c = e
        t1 = sum((bil(xi, E.mm(CUP, GAM[m]), psi) * bil(xi, E.mm(CUP, GAM[m]), lam) for m in range(4)), E.GQ(0))
        t2 = sum((bil(xi, E.mm(CUP, GAM[m]), lam) * bil(xi, E.mm(CUP, GAM[m]), psi) for m in range(4)), E.GQ(0))
        t3 = sum((bil(psi, E.mm(CUP, GAM[m]), lam) * bil(xi, E.mm(CUP, GAM[m]), xi) for m in range(4)), E.GQ(0))
        tot = t1 * E.GQ(w1) - t2 * E.GQ(w2) + t3 * E.GQ(w3)
        okF &= (not tot)
    # the identity itself, colour stripped: 2 T(xi,psi;xi,lam) + T(xi,xi;psi,lam) = 0
print("(ii) bar part of P1 (all three Y-leg assignments, su(2) weights) vanishes identically:", okF)
print("     weights (e = A = 0):", [sum(F[a, 0, c] * F[0, a, c] for a in range(3) for c in range(3)),
                                    sum(F[a, b, 0] * F[0, a, b] for a in range(3) for b in range(3)),
                                    sum(F[a, b, 0] * F[0, b, a] for a in range(3) for b in range(3))], " (= -C2, +C2, -C2)")
