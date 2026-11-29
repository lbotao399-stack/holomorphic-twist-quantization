#!/usr/bin/env python3
"""Stage 29: exact checks of the tree-level identities behind the one-loop analysis of s_1, in a zero-dimensional toy.

Fields phi in C^N (bosonic), propagator P (symmetric), contact kernel K0 (symmetric), linear differential Q acting on
functionals by (QF)(phi) = <dF, M phi>, brackets {A,B}_K = <dA, K dB>, BV Laplacian Delta_K A = 1/2 tr(K d^2 A).
The homotopy relation [Q, P] = K0 - KL of the heat-kernel propagator becomes KL := K0 + M P + P M^T here.
Tree field map Phi = phi + P dI(Phi); tree interaction I0 = I(Phi) - 1/2 <dI(Phi), P dI(Phi)>; tree observable O(Phi).
Checked, order by order in the coupling lambda (exact rational arithmetic), for random cubic+quartic I and cubic O:
 (T1) d_phi I0 = (dI)(Phi);
 (T2) the classical defect flows by evaluation:  Q I0 + 1/2 {I0, I0}_KL = D0(Phi),  D0 := Q I + 1/2 {I, I}_K0;
 (T3) Q(O(Phi)) + {I0, O(Phi)}_KL = (Q O + {I, O}_K0)(Phi) + < dO(Phi), P d_phi[D0(Phi)] >;
 (T4) Delta_KL[O(Phi)] = 1/2 tr(KL G^T O''(Phi) G) + < dO(Phi), P d_phi[Delta_KL I0] >,  G = d Phi/d phi;
 (T5) under I -> I + tau dI: d/dtau I0 = dI(Phi) and d/dtau Phi = P d_phi[dI(Phi)].
Usage: python3 stage29/toy_check.py -> stage29/toy_check.json"""
import json, random
from pathlib import Path
import sympy as sp

random.seed(3)
N, ORDER = 2, 5                                   # fields, highest power of lambda kept
lam = sp.Symbol("lam")
x = sp.symbols(f"x0:{N}")


def rnd():
    return sp.Rational(random.randint(-5, 5), random.randint(1, 4))


def rsym():
    A = sp.Matrix(N, N, lambda i, j: 0)
    for i in range(N):
        for j in range(i, N):
            A[i, j] = A[j, i] = rnd()
    return A


def rpoly(deg_lo, deg_hi):
    mons = [m for d in range(deg_lo, deg_hi + 1) for m in sp.itermonomials(x, d) if sp.Poly(m, *x).total_degree() == d]
    return sum(rnd() * m for m in mons)


P, K0 = rsym(), rsym()
M = sp.Matrix(N, N, lambda i, j: rnd())
KL = K0 + M * P + P * M.T
I = lam * rpoly(3, 3) + lam**2 * rpoly(4, 4)
O = rpoly(2, 3)
dI_ = rpoly(3, 3) * lam                            # a deformation direction


def trunc(e):
    e = sp.expand(e)
    return sum(e.coeff(lam, k) * lam**k for k in range(ORDER + 1))


def grad(F):
    return sp.Matrix([sp.diff(F, v) for v in x])


def hess(F):
    return sp.Matrix(N, N, lambda i, j: sp.diff(F, x[i], x[j]))


def subs_phi(F, Phi):
    return trunc(F.subs({v: Phi[i] for i, v in enumerate(x)}, simultaneous=True))


def tree_map(Iint):
    Phi = sp.Matrix(x)
    for _ in range(ORDER + 1):                     # fixed point Phi = phi + P dI(Phi), lambda-adically
        g = grad(Iint)
        Phi = sp.Matrix([trunc(x[i] + (P * sp.Matrix([subs_phi(g[k], Phi) for k in range(N)]))[i]) for i in range(N)])
    return Phi


def Qop(F):
    return trunc((grad(F).T * (M * sp.Matrix(x)))[0])


def br(A, B, K):
    return trunc((grad(A).T * K * grad(B))[0])


def lap(A, K):
    return trunc(sp.Rational(1, 2) * (K * hess(A)).trace())


Phi = tree_map(I)
dIPhi = sp.Matrix([subs_phi(c, Phi) for c in grad(I)])
I0 = trunc(subs_phi(I, Phi) - sp.Rational(1, 2) * (dIPhi.T * P * dIPhi)[0])
OPhi = subs_phi(O, Phi)
res = {}

res["T1 dI0 = dI(Phi)"] = all(sp.expand(a - b) == 0 for a, b in zip(grad(I0), dIPhi))

D0 = trunc(Qop(I) + sp.Rational(1, 2) * br(I, I, K0))
lhs2 = trunc(Qop(I0) + sp.Rational(1, 2) * br(I0, I0, KL))
res["T2 defect flows by evaluation"] = sp.expand(lhs2 - subs_phi(D0, Phi)) == 0

D0Phi = subs_phi(D0, Phi)
dOPhi = sp.Matrix([subs_phi(c, Phi) for c in grad(O)])
lhs3 = trunc(Qop(OPhi) + br(I0, OPhi, KL))
rhs3 = trunc(subs_phi(Qop(O) + br(I, O, K0), Phi) + (dOPhi.T * P * grad(D0Phi))[0])
res["T3 tree intertwining with defect term"] = sp.expand(lhs3 - rhs3) == 0

G = sp.Matrix(N, N, lambda i, j: trunc(sp.diff(Phi[i], x[j])))
O2Phi = sp.Matrix(N, N, lambda i, j: subs_phi(sp.diff(O, x[i], x[j]), Phi))
alpha = trunc(sp.Rational(1, 2) * (KL * G.T * O2Phi * G).trace())
beta = trunc((dOPhi.T * P * grad(lap(I0, KL)))[0])
res["T4 Delta splits into loop-through-O + defect graphs"] = sp.expand(lap(OPhi, KL) - alpha - beta) == 0

tau = sp.Symbol("tau")
Phit = tree_map(I + tau * dI_)
dIt = sp.Matrix([subs_phi(c, Phit) for c in grad(I + tau * dI_)])
I0t = trunc(subs_phi(I + tau * dI_, Phit) - sp.Rational(1, 2) * (dIt.T * P * dIt)[0])
dI0 = sp.expand(sp.diff(I0t, tau).subs(tau, 0))
res["T5a d/dtau I0 = dI(Phi)"] = sp.expand(dI0 - subs_phi(dI_, Phi)) == 0
dPhi = sp.Matrix([sp.expand(sp.diff(Phit[i], tau).subs(tau, 0)) for i in range(N)])
A = subs_phi(dI_, Phi)
res["T5b d/dtau Phi = P d(dI(Phi))"] = all(sp.expand(trunc(a - b)) == 0 for a, b in zip(dPhi, P * grad(A)))

res["setup"] = dict(N=N, lambda_order=ORDER, P=str(P.tolist()), K0=str(K0.tolist()), M=str(M.tolist()))
for k, v in res.items():
    print(k, v)
json.dump({k: (v if isinstance(v, (bool, dict)) else str(v)) for k, v in res.items()},
          open(Path(__file__).resolve().parent / "toy_check.json", "w"), indent=1)
