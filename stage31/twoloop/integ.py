#!/usr/bin/env python3
"""Stage 31, two loops: the heat-kernel cut integral of a holomorphic two-loop numerator.

On the holomorphic plane (external momenta with p_{-a} = 0, so p_i . p_j = 0) every Gaussian exponent at the
saddle vanishes, the saddle (Kirchhoff) momenta are holomorphic, and <q_{+a} q_{+b}> = 0.  If the numerator N has
total momentum degree 4 (checked by scaling in scan.py), the (2,2) part of the loop integral is N evaluated at the
saddle momenta; no contraction survives.  With every momentum written as x b + y c (b, c the external directions,
p1 = lam b, p2 = mu c), N(saddle) = n(t) eps(b,c)^2 lam^2 mu^2 and

    I_{Gamma,c} = (1/16pi^2)^2 int_{[eps,L]^4} prod dt_e [ U^-2 n(t) ]_{t_c = eps}^{t_c = eps} - [ ... ]_{t_c = 0}

(t_c the cut line, U the first Symanzik polynomial).  Rescaled t = eps u:  I(Lam) = int_{[1,Lam]^4} [F(1,u) - F(0,u)],
F homogeneous of degree -4.  Units (1/16pi^2)^2 are dropped below.

Numerics: u_r = Lam^{s_r} on [0,1]^4 (or u_r = 1/w_r on (0,1]^4 when Lam = oo), tensor tanh-sinh (double
exponential) quadrature, vectorized numpy in float64 and in float128 where available; error from step halving.
"""
import itertools, math, sys
from fractions import Fraction as Fr
import numpy as np
import sympy as sp


def scalar_routing(lines, verts, ext, free):
    """lines [(label, from_vertex, to_vertex)], ext {vertex: [(coef_p1, coef_p2)]} momenta entering via external
    modes (the mode momenta at a vertex sum to zero), free = [label_k, label_l] carrying k and l.
    Returns {label: (a_k, a_l, a_p1, a_p2)} with q = a_k k + a_l l + a_p1 p1 + a_p2 p2."""
    K, L_, P1, P2 = sp.symbols("K Lm P1 P2")
    unk = [lab for lab, _, _ in lines if lab not in free]
    X = sp.symbols(f"x0:{len(unk)}")
    val = {lab: x for lab, x in zip(unk, X)}
    val[free[0]], val[free[1]] = K, L_
    eqs = []
    for v in verts:
        e = sum(((a == v) - (b == v)) * val[lab] for lab, a, b in lines)
        e += sum(c1 * P1 + c2 * P2 for c1, c2 in ext.get(v, []))
        eqs.append(e)
    sol = sp.solve(eqs, X, dict=True)[0]
    out = {}
    for lab, _, _ in lines:
        q = sp.expand(sol.get(val[lab], val[lab]))
        out[lab] = tuple(sp.Rational(q.coeff(s)) for s in (K, L_, P1, P2))
    return out


def saddle(route, tsym):
    """saddle loop momenta and U.  route {label: (a_k, a_l, a_p1, a_p2)}, tsym {label: symbol}.
    Returns (U, {label: (coef of p1, coef of p2)} of the saddle line momenta, as rational functions)."""
    A = sp.zeros(2, 2)
    B = sp.zeros(2, 2)            # rows: k, l; columns: p1, p2
    for lab, (ak, al, a1, a2) in route.items():
        t = tsym[lab]
        A[0, 0] += t * ak * ak; A[0, 1] += t * ak * al; A[1, 1] += t * al * al
        B[0, 0] += t * ak * a1; B[0, 1] += t * ak * a2; B[1, 0] += t * al * a1; B[1, 1] += t * al * a2
    A[1, 0] = A[0, 1]
    U = sp.expand(A.det())
    adj = sp.Matrix([[A[1, 1], -A[0, 1]], [-A[1, 0], A[0, 0]]])
    KL = -(adj * B)              # times 1/U: rows k, l; columns p1, p2
    lines = {}
    for lab, (ak, al, a1, a2) in route.items():
        c1 = sp.expand(ak * KL[0, 0] + al * KL[1, 0] + a1 * U)
        c2 = sp.expand(ak * KL[0, 1] + al * KL[1, 1] + a2 * U)
        lines[lab] = (c1, c2)    # momentum = (c1 p1 + c2 p2) / U
    return U, lines, KL


def eps_coef(u, v):
    """eps(u, v) for u = (u1 p1 + u2 p2), v likewise: coefficient of eps(p1, p2)"""
    return u[0] * v[1] - u[1] * v[0]


# ---------------------------------------------------------------- quadrature
def ts_nodes(n, h, dtype=np.float64):
    """tanh-sinh nodes on [0,1]: returns (x, 1-x, w) with k = -n..n"""
    k = np.arange(-n, n + 1, dtype=dtype)
    t = k * dtype(h)
    z = dtype(np.pi) * np.sinh(t)
    x = 1 / (1 + np.exp(-z))
    xm = 1 / (1 + np.exp(z))
    w = dtype(h) * dtype(np.pi) * np.cosh(t) * x * xm
    keep = (x > 0) & (xm > 0) & (w > 0)
    return x[keep], xm[keep], w[keep]


def integrate4(f, n, h, chunk=400000, dtype=np.float64):
    """int over [0,1]^4 of f(x0..x3, xm0..xm3) (vectorized), tensor tanh-sinh"""
    x, xm, w = ts_nodes(n, h, dtype)
    N = len(x)
    total = dtype(0)
    grid = np.array(list(itertools.product(range(N), repeat=3)))
    for i0 in range(N):
        for s in range(0, len(grid), chunk):
            g = grid[s:s + chunk]
            X = [np.full(len(g), x[i0], dtype=dtype)] + [x[g[:, j]] for j in range(3)]
            XM = [np.full(len(g), xm[i0], dtype=dtype)] + [xm[g[:, j]] for j in range(3)]
            W = w[i0] * w[g[:, 0]] * w[g[:, 1]] * w[g[:, 2]]
            total += np.sum(W * f(X, XM))
    return total


if __name__ == "__main__":
    print(ts_nodes(5, 0.5))
