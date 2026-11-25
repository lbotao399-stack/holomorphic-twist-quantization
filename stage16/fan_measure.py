"""Stage 16: the Schwinger-parameter integral of the n-loop fan graph, evaluated exactly.

Graph: operator O, vertices v_0..v_n, edges e_j = (O, v_j) with Schwinger parameter t_j and momentum q_j
(flowing from O to v_j), chain edges f_j = (v_{j-1}, v_j) with parameter u_j and momentum r_j.
External momenta k (out of v_0) and k' (out of v_n);  r_j = q_0 + ... + q_{j-1} - k.

Gaussian integral over the n loop momenta (complex dimension 2 each), N holomorphic in the momenta:
    int prod d^4q/(2 pi)^4  exp(-sum t_j |q_j|^2 - sum u_j |r_j|^2)  N(q)  =  N(mean q) / ((16 pi^2)^n U(t,u)^2),
U the first Symanzik polynomial; the means are the currents of the resistor network, q_j = alpha_j k + beta_j k'.

With  p_j = (a_j, b_j),  a_j = alpha_j + ... + alpha_n,  b_j = beta_0 + ... + beta_{j-1}  (p_0 = (1,0), p_{n+1} = (0,1)),
      nu_j = p_j x p_{j+1},      mu_j = alpha_{j-1} beta_j - alpha_j beta_{j-1} = p_{j-1} x p_{j+1} - nu_{j-1} - nu_j :
 (1) inverse map:  t_j = tau / nu_j,  u_j = tau mu_j / (nu_{j-1} nu_j)  have currents (alpha, beta)   [Kirchhoff];
     positivity of all resistances  <=>  alpha_0/beta_0 >= ... >= alpha_n/beta_n  (the region R_n).
 (2) numerators at the mean:  eps(q_j, r_j) = nu_j eps(k,k'),  eps(q_{j-1}, q_j) = mu_j eps(k,k').
 (3) U = tau^n / prod nu_j          [proved for all n: tridiagonal loop matrix and the Pluecker relation].
 (4) Jacobian  |det d(t,u)/d(tau, alpha, beta)| = tau^(2n) / prod nu_j^3,   so   Jacobian * prod nu_j = U^2.
Consequence: with the heat kernel on the edge c (t_c = L, the other parameters in [0, L]),
     N_c(mean) prod_{e != c} dt_e / U^2  =  eps(k,k')^n d^n alpha d^n beta      on { c has the largest parameter },
and these 2n+1 regions tile R_n.  So the sum over the positions of the heat kernel is the flat measure on R_n.

This script verifies (1)-(4) in exact rational arithmetic at random points of R_n, n = 1..7.
"""
import os, json, random
from fractions import Fraction as Fr

OUT = os.path.dirname(os.path.abspath(__file__))


class D:
    """a rational number with its gradient (forward-mode differentiation over Q)"""
    def __init__(self, v, g):
        self.v, self.g = Fr(v), g
    @staticmethod
    def const(c, m):
        return D(c, [Fr(0)] * m)
    @staticmethod
    def var(v, i, m):
        g = [Fr(0)] * m; g[i] = Fr(1)
        return D(v, g)
    def _c(self, o):
        return o if isinstance(o, D) else D.const(o, len(self.g))
    def __add__(self, o):
        o = self._c(o); return D(self.v + o.v, [x + y for x, y in zip(self.g, o.g)])
    __radd__ = __add__
    def __neg__(self):
        return D(-self.v, [-x for x in self.g])
    def __sub__(self, o):
        return self + (-self._c(o))
    def __rsub__(self, o):
        return self._c(o) - self
    def __mul__(self, o):
        o = self._c(o); return D(self.v * o.v, [x * o.v + self.v * y for x, y in zip(self.g, o.g)])
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = self._c(o); return D(self.v / o.v, [(x * o.v - self.v * y) / (o.v * o.v) for x, y in zip(self.g, o.g)])


def det(M):
    M = [row[:] for row in M]; n = len(M); d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return d


def solve(Mx, rhs):
    n = len(Mx); A = [Mx[i][:] + [rhs[i]] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        A[c] = [x / A[c][c] for x in A[c]]
        for r in range(n):
            if r != c and A[r][c]:
                f = A[r][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] for i in range(n)]


def random_point(n, rnd):
    while True:
        xs = [Fr(rnd.randint(1, 60), 61) for _ in range(n + 1)]
        ys = [Fr(rnd.randint(1, 60), 61) for _ in range(n + 1)]
        al = [x / sum(xs) for x in xs]; be = [y / sum(ys) for y in ys]
        order = sorted(range(n + 1), key=lambda j: al[j] / be[j], reverse=True)
        al = [al[j] for j in order]; be = [be[j] for j in order]
        if len({al[j] / be[j] for j in range(n + 1)}) == n + 1:
            return al, be


def check_point(n, al_v, be_v, tau_v=Fr(3, 2)):
    m = 2 * n + 1
    tau = D.var(tau_v, 0, m)
    al = [D.var(al_v[j], 1 + j, m) for j in range(n)]
    be = [D.var(be_v[j], 1 + n + j, m) for j in range(n)]
    al.append(1 - sum(al, D.const(0, m))); be.append(1 - sum(be, D.const(0, m)))
    a = [sum(al[j:], D.const(0, m)) for j in range(n + 2)]
    b = [sum(be[:j], D.const(0, m)) for j in range(n + 2)]
    nu = [a[j] * b[j + 1] - a[j + 1] * b[j] for j in range(n + 1)]
    mu = [None] + [al[j - 1] * be[j] - al[j] * be[j - 1] for j in range(1, n + 1)]
    t = [tau / nu[j] for j in range(n + 1)]
    u = [None] + [tau * mu[j] / (nu[j - 1] * nu[j]) for j in range(1, n + 1)]
    tv = [x.v for x in t]; uv = [None] + [x.v for x in u[1:]]
    ok = {"positive": all(x > 0 for x in tv + uv[1:])}
    # (1) currents of the network
    L = [[Fr(0)] * (n + 1) for _ in range(n + 1)]
    for j in range(n + 1):
        L[j][j] += 1 / tv[j]
    for j in range(1, n + 1):
        w = 1 / uv[j]
        L[j - 1][j - 1] += w; L[j][j] += w; L[j - 1][j] -= w; L[j][j - 1] -= w
    good = True
    for src, want in ((0, al_v), (n, be_v)):
        rhs = [Fr(0)] * (n + 1); rhs[src] = Fr(-1)        # unit current leaves the network at the source vertex
        phi = solve(L, rhs)
        q = [-phi[j] / tv[j] for j in range(n + 1)]
        good = good and q == list(want)
    ok["(1) currents"] = good
    # (2) numerators at the mean, for k = (1,0), k' = (0,1): eps(k,k') = 1 and q_j = (alpha_j, beta_j)
    q = [(al_v[j], be_v[j]) for j in range(n + 1)]
    r = [(-Fr(1), Fr(0))]
    for j in range(n):
        r.append((r[-1][0] + q[j][0], r[-1][1] + q[j][1]))
    cross = lambda x, y: x[0] * y[1] - x[1] * y[0]
    ok["(2) numerators"] = all(cross(q[j], r[j]) == nu[j].v for j in range(n + 1)) and all(
        cross(q[j - 1], q[j]) == mu[j].v for j in range(1, n + 1))
    # (3) Symanzik polynomial
    prod_res = Fr(1)
    for x in tv + uv[1:]:
        prod_res *= x
    U = det(L) * prod_res
    pn = Fr(1)
    for x in nu:
        pn *= x.v
    ok["(3) U = tau^n / prod nu"] = U == tau_v ** n / pn
    # (4) Jacobian
    J = det([f.g for f in t + u[1:]])
    ok["(4) |Jacobian| prod nu = U^2"] = abs(J) * pn == U * U
    return ok


if __name__ == "__main__":
    rnd = random.Random(2026)
    log = {}
    for n in range(1, 8):
        res = [check_point(n, *random_point(n, rnd)) for _ in range(6)]
        log[f"n = {n}: six random rational points of R_n"] = {k: all(r[k] for r in res) for k in res[0]}
    # volume of R_n and tiling at n = 2 by counting on a grid of exact points is not needed: the regions
    # { g_c = max_e g_e } partition R_n because the edge with the largest parameter is unique generically.
    for k, v in log.items():
        print(k, ":", v)
    json.dump(log, open(os.path.join(OUT, "fan_measure.json"), "w"), indent=1, default=str)
