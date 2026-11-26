"""Lane W2 session 2, item (e): defect cycles for the cutoff profiles varpi_k(u) = exp(-u^k) (k = 1: heat kernel), exact.

A special-edge cycle with E lines, line e carrying k + q_e (q_e = q0_e + t q1_e), numerator N(k, t) (the engine's chain
polynomial, special numerator |k + q_s|^2 KN included) has, for the profile varpi, the scalar line factors
    P lines:  varpi(eps X_e) / X_e,      special line s:  (1 - varpi(eps X_s)) / X_s,      X_e = (k + q_e)^2
(k = 1: int_eps^infty e^{-sigma X} d sigma and int_0^eps e^{-sigma X} d sigma, the engine's Schwinger lines).
eps^0 coefficient (units hbar/16 pi^2): for a monomial k^c of N (|c| = n) only the order o = n + 4 - 2E of the expansion in
the shifts q_e contributes (dimension count; N's coefficients are eps-independent).  With delta_e = 2 lambda k.q_e +
lambda^2 q_e.q_e and u = eps k^2,
    f(k^2 + delta) = k^-2 sum_n (delta / k^2)^n / n!  Psi_n[h](u),   Psi_n[h] = sum_i C(n,i) (-1)^{n-i} (n-i)! u^i h^{(i)}(u),
h = varpi (P lines) or 1 - varpi (special line); the angular average <k^{2r}-monomials> = k^{2r} prod (c_mu - 1)!! / (2^r (r+1)!)
and int d^4k/(2pi)^4 k^-4 Phi(u) = (1/16 pi^2) int_0^infty du/u Phi(u).
Profile integrals (Mellin lemma): theta = u d/du = k v d/dv (v = u^k), u^i h^{(i)} = theta(theta-1)...(theta-i+1) h;
Psi_n[varpi] = P_n(v) e^{-v} (P_n polynomial, coefficients polynomial in k), Psi_n[1 - varpi] = (-1)^n n! - P_n(v) e^{-v};
int du/u = (1/k) int dv/v:
    int du/u prod_{e != s} Psi_{n_e}[varpi] Psi_{n_s}[1 - varpi] = (1/k) [A_0 log(E/(E-1)) + sum_{m>=1} (m-1)! (A_m/(E-1)^m - B_m/E^m)],
A = (-1)^{n_s} n_s! prod_{e != s} P_{n_e},  B = prod_e P_{n_e}  (A_0 = B_0).
Hence the log part is exactly (1/k) x (heat-kernel log part) and the rational part is (1/k) x polynomial in k.
Interface: ProfileSimplex(qs).evaluate(N, 'fin', s) returns what cq_gcore.GSimplex.evaluate returns (rational part, coefficient
of log(E/(E-1))); install(k) monkeypatches cq_gcore.GSimplex (used by sa_core.eval_word and qa_core.pair_value)."""
import math, itertools
from fractions import Fraction
import numpy as np
import hk2 as H
G = H.G                       # cq_gcore
E_ = H.E                      # ea_core
Q2 = H.C.Q2
STATE = {'k': 1, 'orig': None}


def _q2(z):
    z = complex(z)
    r, i = round(z.real), round(z.imag)
    assert abs(z.real - r) < 1e-9 and abs(z.imag - i) < 1e-9, z
    return Q2(r, i)


def _dfact(n):                # (n-1)!! for even n handled by caller: double factorial of odd numbers
    out = 1
    while n > 1:
        out *= n; n -= 2
    return out


_ANG = {}


def ang(c):
    """<prod k_mu^{c_mu}> / k^{|c|} over the 3-sphere"""
    if c in _ANG:
        return _ANG[c]
    if any(x % 2 for x in c):
        v = Fraction(0)
    else:
        r = sum(c) // 2
        num = 1
        for x in c:
            num *= _dfact(x - 1)
        v = Fraction(num, 2 ** r * math.factorial(r + 1))
    _ANG[c] = v
    return v


# ------------------------------------------------------------------------------------------------ profile integrals
def _theta(f, k):
    """theta = k v d/dv on sum_m f[m] v^m e^{-v}"""
    out = {}
    for m, c in f.items():
        if m:
            out[m] = out.get(m, Fraction(0)) + k * m * c
        out[m + 1] = out.get(m + 1, Fraction(0)) - k * c
    return {m: c for m, c in out.items() if c}


_PSI = {}


def psi_poly(n, k):
    """P_n with Psi_n[varpi_k] = P_n(v) e^{-v}"""
    key = (n, k)
    if key in _PSI:
        return _PSI[key]
    out = {}
    for i in range(n + 1):
        f = {0: Fraction(1)}
        for j in range(i):                         # theta (theta - 1) ... (theta - i + 1)
            g = _theta(f, k)
            for m, c in f.items():
                g[m] = g.get(m, Fraction(0)) - j * c
            f = {m: c for m, c in g.items() if c}
        coef = math.comb(n, i) * (-1) ** (n - i) * math.factorial(n - i)
        for m, c in f.items():
            out[m] = out.get(m, Fraction(0)) + coef * c
    out = {m: c for m, c in out.items() if c}
    _PSI[key] = out
    return out


def _pmul(a, b):
    out = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            out[m1 + m2] = out.get(m1 + m2, Fraction(0)) + c1 * c2
    return out


_J = {}


def profile_J(ns, s, k):
    """(rational, log(E/(E-1)) coefficient) of int du/u prod_{e != s} Psi_{n_e}[varpi_k] Psi_{n_s}[1 - varpi_k]"""
    key = (ns, s, k)
    if key in _J:
        return _J[key]
    E = len(ns)
    rest = {0: Fraction(1)}
    for e, n in enumerate(ns):
        if e != s:
            rest = _pmul(rest, psi_poly(n, k))
    A = {m: (-1) ** ns[s] * math.factorial(ns[s]) * c for m, c in rest.items()}
    B = _pmul(rest, psi_poly(ns[s], k))
    a0, b0 = A.get(0, Fraction(0)), B.get(0, Fraction(0))
    assert a0 == b0, ('profile integral divergent', ns, s)
    rat = Fraction(0)
    for m, c in A.items():
        if m:
            rat += c * math.factorial(m - 1) / Fraction(E - 1) ** m
    for m, c in B.items():
        if m:
            rat -= c * math.factorial(m - 1) / Fraction(E) ** m
    out = (rat / k, a0 / k)
    _J[key] = out
    return out


# ------------------------------------------------------------------------------------------------ k-polynomials
def _kpoly_dot(q0, q1):
    """k.q with q = q0 + t q1 -> {(c0..c3, t): Q2}"""
    P = {}
    for mu in range(4):
        e = [0, 0, 0, 0]; e[mu] = 1
        if q0[mu] != 0:
            P[tuple(e) + (0,)] = _q2(q0[mu])
        if q1[mu] != 0:
            P[tuple(e) + (1,)] = _q2(q1[mu])
    return P


def _mul(A, B):
    out = {}
    for e1, a in A.items():
        for e2, b in B.items():
            t = e1[4] + e2[4]
            if t > 1:
                continue
            e = (e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2], e1[3] + e2[3], t)
            v = a * b
            out[e] = out[e] + v if e in out else v
    return {e: v for e, v in out.items() if not v.iszero()}


def _pow(A, n):
    out = {(0, 0, 0, 0, 0): Q2(1)}
    for _ in range(n):
        out = _mul(out, A)
    return out


class ProfileSimplex:
    def __init__(self, qs):
        q0, q1 = qs
        self.E = len(q0)
        self.k = STATE['k']
        self.dots = [_kpoly_dot(q0[e], q1[e]) for e in range(self.E)]
        self.qq = []
        for e in range(self.E):
            v0 = complex(np.dot(q0[e], q0[e])); v1 = complex(2 * np.dot(q0[e], q1[e]))
            P = {}
            if v0 != 0:
                P[(0, 0, 0, 0, 0)] = _q2(v0)
            if v1 != 0:
                P[(0, 0, 0, 0, 1)] = _q2(v1)
            self.qq.append(P)
        self._edge = {}
        self._w = {}

    def edge_terms(self, e, o):
        """{(a, b): k-polynomial C(n,a) 2^a (k.q_e)^a (q_e.q_e)^b / n!} with a + 2b <= o"""
        key = (e, o)
        if key not in self._edge:
            out = {}
            for b in range(o // 2 + 1):
                for a in range(o - 2 * b + 1):
                    n = a + b
                    c = Fraction(math.comb(n, a) * 2 ** a, math.factorial(n))
                    P = _mul(_pow(self.dots[e], a), _pow(self.qq[e], b))
                    if P:
                        out[(a, b)] = {kk: v * Q2(c) for kk, v in P.items()}
            self._edge[key] = out
        return self._edge[key]

    def weights(self, c, o, s):
        """{t-order: [rational Q2, log Q2]} for the numerator monomial k^c (t-degree 0 part; the caller shifts)"""
        key = (c, o, s)
        if key in self._w:
            return self._w[key]
        E = self.E
        res = {0: [Q2(0), Q2(0)], 1: [Q2(0), Q2(0)]}
        edges = [self.edge_terms(e, o) for e in range(E)]
        def rec(e, left, poly, ns):
            if e == E:
                if left:
                    return
                # angular average of k^c * poly
                tot = {0: Q2(0), 1: Q2(0)}
                for ex, v in poly.items():
                    cc = (c[0] + ex[0], c[1] + ex[1], c[2] + ex[2], c[3] + ex[3])
                    a = ang(cc)
                    if a:
                        tot[ex[4]] = tot[ex[4]] + v * Q2(a)
                if tot[0].iszero() and tot[1].iszero():
                    return
                rj, lj = profile_J(tuple(ns), s, self.k)
                for tt in (0, 1):
                    if not tot[tt].iszero():
                        res[tt][0] = res[tt][0] + tot[tt] * Q2(rj)
                        res[tt][1] = res[tt][1] + tot[tt] * Q2(lj)
                return
            for (a, b), P in edges[e].items():
                d = a + 2 * b
                if d > left:
                    continue
                rec(e + 1, left - d, _mul(poly, P), ns + [a + b])
        rec(0, o, {(0, 0, 0, 0, 0): Q2(1)}, [])
        self._w[key] = res
        return res

    def evaluate(self, N, kind, s=None, m=0):
        assert kind == 'fin', 'profile evaluator: finite parts only'
        E = self.E
        acc = {0: [None, None], 1: [None, None]}
        for e, coef in N.items():
            c = tuple(e[:4]); tdeg = e[4]
            o = sum(c) + 4 - 2 * E
            if o < 0:
                continue
            w = self.weights(c, o, s)
            for tt in (0, 1):
                tout = tt + tdeg
                if tout > 1:
                    continue
                for bidx in (0, 1):
                    z = w[tt][bidx]
                    if z.iszero():
                        continue
                    if z.re:
                        acc[tout][bidx] = E_._acc(acc[tout][bidx], coef, z.re)
                    if z.im:
                        acc[tout][bidx] = E_._acc(acc[tout][bidx], 1j * coef, z.im)
        return {tt: [E_._finish(acc[tt][0]), E_._finish(acc[tt][1])] for tt in (0, 1)}


class _Dispatch:
    """cq_gcore.GSimplex replacement: 'fin' through ProfileSimplex (profile STATE['k']), every other kind through the
    original simplex (poles and logs are profile independent in the uses here: checked by the callers' gates)"""

    def __init__(self, qs):
        self.qs = qs
        self.orig = STATE['orig'](qs)
        self.prof = ProfileSimplex(qs)

    def evaluate(self, N, kind, s=None, m=0):
        if kind == 'fin':
            return self.prof.evaluate(N, kind, s=s, m=m)
        return self.orig.evaluate(N, kind, s=s, m=m)


def install(k):
    if STATE['orig'] is None:
        STATE['orig'] = G.GSimplex
    STATE['k'] = k
    _J.clear(); _PSI.clear()
    G.GSimplex = _Dispatch


def uninstall():
    if STATE['orig'] is not None:
        G.GSimplex = STATE['orig']
