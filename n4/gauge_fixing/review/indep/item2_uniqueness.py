"""
Independent check of claim 2 (uniqueness for each gauge parameter alpha; G^2 ~ (2 alpha+1)^2/(4 alpha)).
Different from the authors' gfsolve.py in three ways:
  * the ansatz includes BOTH Spin(4)xSpin(6)-covariant structures Sigma^* -> Sigma with one derivative
    (rho(p) and chi rho(p), chi = rho(e1e2e3e4)); Hom(V (x) Sigma^*, Sigma) has dimension 2;
  * condition (4) is imposed in Costello's form (generalised Laplacian: scalar principal symbol, lower-order
    terms ALLOWED); the only weight-homogeneous lower-order degree-0 components are cbar^* -> A|_V (d) and
    A^*|_V -> cbar (d^*), given free coefficients n1, n2; third-order components must vanish;
  * the linear system is solved by exact rank/nullspace computations, also at special values of alpha.
"""
import json
import sympy as sp
from mycx import *

al = sp.Symbol('alpha')
g = sp.symbols('g1:11')
n1, n2 = sp.symbols('n1 n2')
c0, cb0, cs0, cbs0 = r('c')[0], r('cb')[0], r('cs')[0], r('cbs')[0]
# chirality on Sigma and Sigma^* in my realisation
G32 = MC.gammas()
chi32 = G32[0] * G32[1] * G32[2] * G32[3]
plus, minus = MC.chiral_bases()
chiS = sp.Matrix(16, 16, lambda a, b: chi32[plus[a], plus[b]])


def ansatz(q):
    G = sp.zeros(N56, N56)
    for m, l in enumerate(r('AV')):
        G[c0, l] = g[0] * (-I * q[m])                 # A_V -> g1 d^*A
    G[c0, cbs0] = g[1]                                # cbar^* -> g2 (slot c)
    for k, l in zip(r('AV'), r('AsV')):
        G[k, l] = g[2]                                # A^*_V -> g3 A
    for m, l in enumerate(r('AsV')):
        G[cbs0, l] = g[3] * (-I * q[m])               # A^*_V -> g4 d^*A^* (slot cbar^*)
    for m, k in enumerate(r('AV')):
        G[k, cb0] = g[4] * (I * q[m])                 # cbar -> g5 d cbar (slot A_V)
    for m, k in enumerate(r('AsV')):
        G[k, cs0] = g[5] * (I * q[m])                 # c^* -> g6 d c^* (slot A^*_V)
    G[cb0, cs0] = g[6]                                # c^* -> g7 (slot cbar)
    for k, l in zip(r('AW'), r('AsW')):
        G[k, l] = g[7]                                # A^*_W -> g8 A_W
    rps = rho_p(q, star=True)
    blk = (g[8] * sp.eye(16) + g[9] * chiS) * (-I) * rps
    for a, k in enumerate(r('lam')):
        for b, l in enumerate(r('lams')):
            G[k, l] = blk[a, b]
    return G


def lower_order(q):
    L = sp.zeros(N56, N56)
    for m, k in enumerate(r('AV')):
        L[k, cbs0] = n1 * (I * q[m])                  # cbar^* -> n1 d cbar^* (slot A_V)
    for m, l in enumerate(r('AsV')):
        L[cb0, l] = n2 * (-I * q[m])                  # A^*_V -> n2 d^* A^* (slot cbar)
    return L


def equations(alpha, adjoint=True, relaxed=True):
    Qa, Qam = QPsi(p, alpha), QPsi(neg(p), alpha)
    G, Gm = ansatz(p), ansatz(neg(p))
    Hdev = (Qa * G + G * Qa).applyfunc(sp.expand) - P2 * sp.eye(N56) - (lower_order(p) if relaxed else sp.zeros(N56, N56))
    eqs = []
    for x in Hdev:
        if sp.expand(x) != 0:
            eqs += sp.Poly(sp.expand(x), *p).coeffs()
    if adjoint:
        for x in (G.T * OM - Pi * OM * Gm).applyfunc(sp.expand):
            if x != 0:
                eqs += sp.Poly(x, *p).coeffs()
    return eqs, G


RES = {}


def rec(k, v):
    RES[k] = str(v)
    print(k, ':', v, flush=True)


unk = list(g) + [n1, n2]
eqs, G = equations(al, adjoint=True, relaxed=True)
sol = sp.solve(eqs, unk, dict=True)
rec('U1 generic alpha, relaxed (4) + adjointness: solutions', sol)
assert len(sol) == 1
Gs = G.subs(sol[0]).applyfunc(sp.simplify)
G2 = (Gs * Gs).applyfunc(sp.factor)
nz = sorted(set(str(x) for x in G2 if x != 0))
rec('U2 entries of G^2 on the solution', nz)
fac = set()
for x in G2:
    if x != 0:
        fac.add(sp.factor(sp.simplify(x / ((2 * al + 1) ** 2 / (4 * al)))))
rec('U3 G^2 / ((2alpha+1)^2/(4alpha)) entries (alpha-independent?)', sorted(map(str, fac)))
rec('U4 lower-order coefficients forced to zero', (sol[0].get(n1), sol[0].get(n2)))
rec('U5 chirality structure coefficient g10 forced to zero', sol[0].get(g[9]))
# without adjointness: dimension of the affine solution space of H = |p|^2 (strict and relaxed)
for relaxed in (False, True):
    eqs2, _ = equations(al, adjoint=False, relaxed=relaxed)
    A, bvec = sp.linear_eq_to_matrix(eqs2, unk if relaxed else list(g))
    rk = A.rank(simplify=True)
    rec('U6 H-condition only (relaxed=%s): number of unknowns, rank -> free parameters' % relaxed, (A.shape[1], rk, A.shape[1] - rk))
# special values of alpha: exact uniqueness (rank) and square
for aval in [sp.Rational(-1, 2), sp.Rational(1, 2), 1, -1, sp.Rational(1, 4), sp.Rational(-3, 2)]:
    e3, G3 = equations(aval, adjoint=True, relaxed=True)
    A, bvec = sp.linear_eq_to_matrix(e3, unk)
    rk = A.rank()
    aug = A.row_join(bvec).rank()
    s3 = sp.solve(e3, unk, dict=True)
    sq = (G3.subs(s3[0]) * G3.subs(s3[0])).applyfunc(sp.expand) if s3 else None
    rec('U7 alpha=%s: rank, rank[A|b], #unknowns, G^2=0' % aval, (rk, aug, len(unk), all(sp.expand(x) == 0 for x in sq) if sq is not None else None))
e0, _ = equations(0, adjoint=True, relaxed=True)
A0, b0 = sp.linear_eq_to_matrix(e0, unk)
rec('U8 alpha=0: consistent? (rank A, rank [A|b])', (A0.rank(), A0.row_join(b0).rank()))
# at alpha=-1/2 the solution is the Q^GF of the Definition
e5, G5 = equations(sp.Rational(-1, 2), adjoint=True, relaxed=True)
s5 = sp.solve(e5, unk, dict=True)[0]
rec('U9 alpha=-1/2 solution equals QGF of the Definition', (G5.subs(s5) - QGF(p)).is_zero_matrix)
json.dump(RES, open('item2_uniqueness.json', 'w'), indent=1)
