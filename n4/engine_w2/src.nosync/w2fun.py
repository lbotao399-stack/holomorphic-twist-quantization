"""Lane W2 (2026-11-06): frame-Psi functionals in the exact mode model (hk2mode.MM56, manuscript bracket, Q_Psi).
All functionals are quadratic (two legs), translation invariant, as GA elements of a two-mode model (p, -p).
Conventions: Gamma(Q1,Q2)^M = Q1^T sb[M] Q2 (qa_s1 / cliff.py), rho(e_M)|_Sigma = sb[M], rho(e_M)|_Sigma^* = s[M].
Frame Psi: j(A^*|_V) = A^*|_V - d cbar, so for every functional X built with A^*|_V the pulled-back X o j carries the
extra (.., -d cbar) leg; S^(1)_Psi(xi) = S^(1)(xi) o j; S^(1)_Psi(P_b) = S(P_b) - int(d_b cbar, cbar^*) (s_{P}Psi = 0);
S^(2)_Psi(Q1,Q2) = S^(2)(Q1,Q2) - int (cbar, iota_u d cbar), u = Gamma(Q1,Q2)|_V."""
import numpy as np
from fractions import Fraction
import hk2 as H
import hk2mode as HM
import sa_mode as MD
SA = H.SA
SB = [np.asarray(m) for m in H.S1.SB]
SS = [np.asarray(m) for m in H.S1.SS]


def gam(Q1, Q2):
    return np.array([np.asarray(Q1) @ SB[M] @ np.asarray(Q2) for M in range(10)])


def gam_star(w1, w2):
    return np.array([w1 @ SS[M].T @ w2 for M in range(10)])


def dcb_part(mm, X):
    """the j-partner of a functional int (X(lam or A), A^*|_V): X_mu -> int (X_mu, -d_mu cbar) with the sign of j
    supplied by the caller; here: int sum_mu (X_mu, d_mu cbar) for X given as (slot, coeff(i, mu))"""
    raise NotImplementedError


def T1j(mm, xi):
    """T1 o j = -int (Gamma(xi,lam)|_V, A^*|_V - d cbar) = T1 + int (Gamma(xi,lam)|_V, d cbar)"""
    G = [np.asarray(xi) @ SB[M] for M in range(10)]
    return MD.F_T1(mm, xi, range(4)) + mm.quad('l', 'cb', lambda i, j, p1, p2: sum(G[mu][i] * 1j * p2[mu] for mu in range(4)))


def T2(mm, xi):
    return MD.F_T1(mm, xi, range(4, 10))


def T3(mm, xi):
    return MD.F_T3(mm, xi, range(4))


def T4(mm, xi):
    return MD.F_T3(mm, xi, range(4, 10))


def S2xi(mm, xi):
    """quadratic part of S^(1)_Psi(xi)"""
    return T1j(mm, xi) + T2(mm, xi) + T3(mm, xi) + T4(mm, xi)


def SV(mm, xi):
    return T1j(mm, xi) + T3(mm, xi)


def Sperp(mm, xi):
    return T2(mm, xi) + T4(mm, xi)


def S2pair(mm, Q1, Q2, cbcb=True, coef_cb=-1):
    """S^(2)_Psi(Q1,Q2) = int {1/4 (Gamma(Q1,Q2), Gamma(lam*,lam*)) - 1/2 (Q1,lam*)(Q2,lam*) - (iota_Gamma A, c*)}
    - int (cbar, iota_u d cbar), u = Gamma(Q1,Q2)|_V"""
    G12 = gam(Q1, Q2)
    E16 = np.eye(16)
    Gs = np.array([[gam_star(E16[i], E16[j]) @ G12 for j in range(16)] for i in range(16)])
    Q1 = np.asarray(Q1); Q2 = np.asarray(Q2)
    F = mm.quad('ls', 'ls', lambda i, j, p1, p2: 0.25 * Gs[i, j] - 0.5 * Q1[i] * Q2[j])
    F = F + mm.quad('A', 'cs', lambda i, j, p1, p2: -G12[i])
    if cbcb:
        u = G12[:4]
        # int (cbar, iota_u d cbar) = int cbar^a u^mu d_mu cbar^a ; second slot derivative -> i p2
        F = F + mm.quad('cb', 'cb', lambda i, j, p1, p2: coef_cb * 1j * complex(np.dot(u, p2[:4])))
    return F


def SP(mm, b, d):
    """sector parts of S^(1)_Psi(P_b): 'perp', 'lam', 'V' (A_V and c), 'cb', 'VPsi' = V + cb, 'all'"""
    b = np.asarray(b)
    bd = lambda p1: 1j * complex(b @ p1[:4])
    if d == 'perp':
        return mm.quad('A', 'As', lambda i, j, p1, p2: bd(p1) * (i == j) if i >= 4 else 0)
    if d == 'lam':
        return mm.quad('l', 'ls', lambda i, j, p1, p2: -bd(p1) * (i == j))
    if d == 'V':
        return mm.quad('A', 'As', lambda i, j, p1, p2: bd(p1) * (i == j) if i < 4 else 0) + \
            mm.quad('c', 'cs', lambda i, j, p1, p2: -bd(p1))
    if d == 'cb':
        return mm.quad('cb', 'cbs', lambda i, j, p1, p2: -bd(p1))
    if d == 'VPsi':
        return SP(mm, b, 'V') + SP(mm, b, 'cb')
    if d == 'all':
        return SP(mm, b, 'perp') + SP(mm, b, 'lam') + SP(mm, b, 'VPsi')
    raise ValueError(d)


def mm_of(p, gf='new'):
    return HM.MM56(np.asarray(p, dtype=int), gf)
