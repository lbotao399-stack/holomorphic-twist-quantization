#!/usr/bin/env python3
"""Stage 25: four-component BMHV form of the manuscript's pure N=1 SYM action (Euclidean).

The manuscript action (stage22/homotopy-bridge-manuscript.py, stage23/manuscript_cubic.py) is written with
two-component Euclidean spinors:
    L = tr[ -1/4 F_{mu nu} F_{mu nu} + i (sigbar^mu)^{da a} lambdabar_da (nabla_mu lambda)_a + 1/2 D D ],
    nabla = d + g[V, .],   s V_mu = nabla_mu c - xi^a sig^mu_{a da} eps^{da dc} lambdabar_dc,
    s lambda_a = xi_a D - i (sig^{mu nu} xi)_a F_{mu nu} - g[c, lambda_a],   s lambdabar = -g[c, lambdabar],
with xi = (0, 1) (the twisting supercharge Q_-), xi_a = (eps_down xi)_a = (-1, 0).

Dimensional regularization needs a four-component (Majorana) form,
    Lambda = (lambda_+, lambda_-, lambdabar_+dot, lambdabar_-dot),   1/2 Lambda^T C gamma^M nabla_M Lambda,
so that every Lorentz contraction can be continued to d = 4 + n with the BMHV algebra
    gamma^M = (gammabar^mu, gammahat^m),  gammahat^m = gamma5 (x) Gamma^m,  {Gamma^m, Gamma^n} = 2 s delta^{mn},
    C_d = C (x) C_hat,  C_hat symmetric,  C_hat Gamma^m C_hat^-1 = -Gamma^m^T.
This file finds C, gamma^mu, gamma5 and the constant spinors from the manuscript conventions and checks them.
"""
import itertools
import sympy as sp

I = sp.I
one = sp.eye(2)
s1, s2, s3 = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])
SIG = [-I * one, s1, s2, s3]           # sig^mu_{a da}
SIGB = [-I * one, -s1, -s2, -s3]       # sigbar^mu_{da a} as used in the action: lambdabar[da] sigbar[mu][da, a] lambda[a]
EPS_UP = sp.Matrix([[0, 1], [-1, 0]])
EPS_DOWN = -EPS_UP
XI = sp.Matrix([0, 1])
XI_LOWER = EPS_DOWN * XI               # (-1, 0)
S_CLIFF = -1                           # {gamma^M, gamma^N} = 2 S_CLIFF g^{MN}  (sig sigbar + sig sigbar = -2 delta)

# Lambda index:  0 = lambda_+, 1 = lambda_-, 2 = lambdabar_+dot, 3 = lambdabar_-dot   (manuscript field order 4..7)
L_PLUS, L_MINUS, LB_PLUS, LB_MINUS = 0, 1, 2, 3


def kinetic_matrices():
    """M^mu with  i sigbar^mu_{da a} lambdabar_da d_mu lambda_a = sum_ij M^mu_ij Lambda_i d_mu Lambda_j."""
    Ms = []
    for mu in range(4):
        M = sp.zeros(4, 4)
        for da, a in itertools.product(range(2), repeat=2):
            M[2 + da, a] = I * SIGB[mu][da, a]
        Ms.append(M)
    return Ms


def build():
    Ms = kinetic_matrices()
    # A Grassmann form Lambda_i d Lambda_j depends only on the symmetric part (Lambda_i d Lambda_j = Lambda_j d Lambda_i mod d(.)).
    # So 1/2 Lambda^T (C gamma^mu) d Lambda = Lambda^T M^mu d Lambda requires C gamma^mu = M^mu + M^mu^T =: N^mu.
    Ns = [M + M.T for M in Ms]
    cL, cR = sp.symbols("cL cR")
    C = sp.zeros(4, 4)
    C[0, 1], C[1, 0] = cL, -cL
    C[2, 3], C[3, 2] = cR, -cR
    gam = [C.inv() * N for N in Ns]
    eqs = []
    for mu in range(4):
        for nu in range(4):
            A = gam[mu] * gam[nu] + gam[nu] * gam[mu] - 2 * S_CLIFF * (1 if mu == nu else 0) * sp.eye(4)
            eqs += [sp.simplify(x) for x in A if sp.simplify(x) != 0]
    sol = sp.solve(eqs, [cR], dict=True)
    assert sol, eqs
    sub = {cR: sol[0][cR].subs(cL, 1), cL: 1}
    C = C.subs(sub, simultaneous=True)
    gam = [g.subs(sub, simultaneous=True).applyfunc(sp.simplify) for g in gam]
    return C, gam, Ns


C4, GAMMA, NMAT = build()
G5 = sp.diag(1, 1, -1, -1)               # chirality: +1 on lambda_a, -1 on lambdabar


def checks():
    out = {}
    d = lambda a, b: 1 if a == b else 0
    out["Clifford {g,g} = 2 s delta"] = all(
        (GAMMA[m] * GAMMA[n] + GAMMA[n] * GAMMA[m] - 2 * S_CLIFF * d(m, n) * sp.eye(4)).is_zero_matrix
        for m in range(4) for n in range(4))
    out["gamma5 anticommutes, squares to 1"] = all((G5 * g + g * G5).is_zero_matrix for g in GAMMA) and (G5 * G5 - sp.eye(4)).is_zero_matrix
    out["C antisymmetric"] = (C4 + C4.T).is_zero_matrix
    out["C gamma^mu symmetric"] = all((C4 * g - (C4 * g).T).is_zero_matrix for g in GAMMA)
    out["C gamma5 antisymmetric"] = (C4 * G5 + (C4 * G5).T).is_zero_matrix
    out["C gamma C^-1 = -gamma^T"] = all((C4 * g * C4.inv() + g.T).is_zero_matrix for g in GAMMA)
    out["C gamma5 C^-1 = gamma5^T"] = (C4 * G5 * C4.inv() - G5.T).is_zero_matrix
    # sigma^{mu nu} block: Sigma^{mu nu} = 1/4 [gamma^mu, gamma^nu]; LL block must be the manuscript sig2
    ok = True
    for mu, nu in itertools.product(range(4), repeat=2):
        Sig = (GAMMA[mu] * GAMMA[nu] - GAMMA[nu] * GAMMA[mu]) / 4
        sig2 = (SIG[mu] * SIGB[nu] - SIG[nu] * SIGB[mu]) / 4
        ok = ok and bool((Sig[:2, :2] - sig2).applyfunc(sp.simplify).is_zero_matrix)
    out["Sigma^{mu nu} LL block = manuscript sig2"] = ok
    return out


# constant spinors (commuting; their hat factor is the fixed vector s_0 with s_0^T C_hat s_0 = 1)
XI4 = sp.Matrix([XI_LOWER[0], XI_LOWER[1], 0, 0])       # s Lambda = Xi D - i Sigma^{MN} Xi F_{MN}  (L components = manuscript)


def susy_V_spinor():
    """Find Xi_V, kappa with  kappa * Xi_V^T C gamma^mu Lambda = -xi^a sig^mu_{a da} eps^{da dc} lambdabar_dc  for all mu."""
    target = []
    for mu in range(4):
        row = sp.zeros(1, 4)
        for a, da, dc in itertools.product(range(2), repeat=3):
            row[2 + dc] += -XI[a] * SIG[mu][a, da] * EPS_UP[da, dc]
        target.append(row)
    x = sp.Matrix(sp.symbols("x0:4"))
    eqs = []
    for mu in range(4):
        eqs += list(x.T * C4 * GAMMA[mu] - target[mu])
    sol = sp.solve(eqs, list(x), dict=True)
    assert len(sol) == 1, sol
    return sp.Matrix([sol[0][v] for v in x])


XIV = susy_V_spinor()                                    # s V_M = nabla_M c + XIV^T C_d gamma_M Lambda


def report():
    print("C =", C4.tolist())
    for mu in range(4):
        print(f"gamma^{mu} =", GAMMA[mu].tolist())
    print("checks:", checks())
    print("Xi (s lambda) =", list(XI4), "  Xi_V (s V) =", list(XIV), "  Xi_V / Xi =",
          [sp.simplify(XIV[i] / XI4[i]) if XI4[i] != 0 else None for i in range(4)])


if __name__ == "__main__":
    report()

