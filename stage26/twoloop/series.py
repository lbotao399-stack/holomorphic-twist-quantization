#!/usr/bin/env python3
"""Laurent series in eps with coefficients in Q[zeta2, L], L = log m^2 (MS-bar scale mu = 1), and the closed-form
vacuum integrals used by the two-loop engine.

Normalization: every loop carries  e^{gamma_E eps} d^dk / pi^{d/2},  d = 4 - 2 eps  (units 1/(16 pi^2) per loop,
(4 pi)^eps absorbed).  gamma_E cancels exactly in F1 and F2 (net Gamma weight equals the number of loops), so the
Gamma expansions below omit it consistently.

F1(D; na, nb)       = int d^Dk/pi^{D/2}  1/((k^2+m^2)^na (k^2)^nb)
                    = Gamma(D/2-nb) Gamma(na+nb-D/2) / (Gamma(na) Gamma(D/2)) (m^2)^{D/2-na-nb}
F2(D; na, nb, nc)   = int d^Dk d^Dl/pi^D  1/((k^2+m^2)^na ((k-l)^2)^nb (l^2+m^2)^nc)
                    = (m^2)^{D-S} Gamma(na+nb-D/2) Gamma(nc+nb-D/2) Gamma(D/2-nb) Gamma(S-D)
                      / (Gamma(na) Gamma(nc) Gamma(D/2) Gamma(na+nc+2nb-D)),   S = na+nb+nc
(checked numerically at D = 3).  D = d + 2P for P Wick pairs (Schwinger-parameter tensor reduction).
Each returns (integer power of m^2, Ser).
"""
from fractions import Fraction as Fr
from functools import lru_cache

REL = 3          # relative order kept in every Gamma expansion


def cadd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if v != 0}


def cmul(a, b):
    r = {}
    for (z1, l1), v1 in a.items():
        for (z2, l2), v2 in b.items():
            k = (z1 + z2, l1 + l2)
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


ONE = {(0, 0): Fr(1)}


class Ser:
    """sum_{lo <= k <= top} eps^k c_k ;  terms above top are unknown"""
    __slots__ = ("c", "lo", "top")

    def __init__(self, c, lo, top):
        self.c = {k: v for k, v in c.items() if v and lo <= k <= top}
        self.lo, self.top = lo, top

    @staticmethod
    def const(x, top=REL):
        return Ser({0: {(0, 0): Fr(x)}}, 0, top)

    def __mul__(self, o):
        if isinstance(o, (int, Fr)):
            return Ser({k: {m: v * o for m, v in c.items()} for k, c in self.c.items()}, self.lo, self.top)
        top = min(self.top + o.lo, o.top + self.lo)
        c = {}
        for k1, a in self.c.items():
            for k2, b in o.c.items():
                k = k1 + k2
                if k > top:
                    continue
                c[k] = cadd(c.get(k, {}), cmul(a, b))
        return Ser(c, self.lo + o.lo, top)

    def __add__(self, o):
        top = min(self.top, o.top)
        c = dict(self.c)
        for k, v in o.c.items():
            c[k] = cadd(c.get(k, {}), v)
        return Ser(c, min(self.lo, o.lo), top)

    def shift(self, j):
        """multiply by eps^j"""
        return Ser({k + j: v for k, v in self.c.items()}, self.lo + j, self.top + j)

    def coef(self, k):
        assert k <= self.top, ("series not known to order", k, self.top)
        return self.c.get(k, {})


def H(r, N):
    return sum((Fr(1, j ** r) for j in range(1, N)), Fr(0))


def psi_terms(N):
    """psi^{(j)}(N) without gamma_E, as coefficient dicts, j = 0, 1, 2  (N >= 1);  zeta3 is not kept (REL <= 3 only
    needs it at order 3, which never reaches eps^0 in this project; asserted by the top bookkeeping)"""
    return [{(0, 0): H(1, N)}, cadd({(1, 0): Fr(1)}, {(0, 0): H(2, N)}, -1)]


def exp_ser(lin, top):
    """exp(sum_{j>=1} lin[j] eps^j), lin: dict j -> coefficient dict"""
    res = Ser({0: dict(ONE)}, 0, top)
    term = Ser({0: dict(ONE)}, 0, top)
    X = Ser(lin, 1, top)
    for n in range(1, top + 1):
        term = term * X * Fr(1, n)
        res = res + term
    return Ser(res.c, 0, top)


@lru_cache(maxsize=None)
def gamma_ser(N, a, top=REL):
    """Gamma(N + a eps) as Ser (gamma_E omitted)"""
    a = Fr(a)
    if N >= 1:
        g0 = Fr(1)
        for j in range(1, N):
            g0 *= j
        p = psi_terms(N)
        lin = {1: {k: v * a for k, v in p[0].items()}, 2: {k: v * a * a / 2 for k, v in p[1].items()}}
        if top >= 3:
            lin[3] = {}                          # zeta3 dropped: order-3 terms are marked unknown below
        e = exp_ser({k: v for k, v in lin.items() if k <= 2}, min(top, 2))
        return e * g0
    # N <= 0: Gamma(1 + x) / prod_{j=N}^{0} (j + x),  x = a eps
    g1 = gamma_ser(1, a, top)
    s = Ser({-1: {(0, 0): 1 / a}}, -1, top)              # 1/x
    for j in range(N, 0):
        # 1/(j + x) = (1/j) sum (-x/j)^i
        c = {i: {(0, 0): Fr(1, j) * (-a / j) ** i} for i in range(0, top + 2)}
        s = s * Ser(c, 0, top + 1)
    return g1 * s


@lru_cache(maxsize=None)
def rgamma_ser(N, a, top=REL):
    """1/Gamma(N + a eps)"""
    a = Fr(a)
    if N >= 1:
        g = gamma_ser(N, a, top)
        # invert a series with nonzero constant term
        c0 = g.coef(0)
        assert set(c0) == {(0, 0)}
        inv0 = 1 / c0[(0, 0)]
        rest = Ser({k: v for k, v in g.c.items() if k > 0}, 1, g.top) * inv0
        res = Ser({0: dict(ONE)}, 0, g.top)
        term = Ser({0: dict(ONE)}, 0, g.top)
        for n in range(1, g.top + 1):
            term = term * rest * (-1)
            res = res + term
        return Ser(res.c, 0, g.top) * inv0
    # 1/Gamma(N + x) = x prod_{j=N}^{-1} (j + x) / Gamma(1 + x)
    s = rgamma_ser(1, a, top)
    s = s * Ser({1: {(0, 0): a}}, 1, top + 1)
    for j in range(N, 0):
        s = s * Ser({0: {(0, 0): Fr(j)}, 1: {(0, 0): a}}, 0, top + 5)
    return s


def mpow_ser(c, top):
    """(m^2)^{c eps} = exp(c eps L)"""
    return exp_ser({1: {(0, 1): Fr(c)}}, top)


@lru_cache(maxsize=None)
def F1(P, na, nb):
    """one loop, D = 4 - 2 eps + 2P;  returns (integer m^2 power, Ser) or None if zero"""
    if na <= 0:
        return None                                    # scaleless
    # D/2 = 2 + P - eps
    s = gamma_ser(2 + P - nb, -1) * gamma_ser(na + nb - 2 - P, 1) * rgamma_ser(na, 0) * rgamma_ser(2 + P, -1)
    s = s * mpow_ser(-1, REL)                         # (m^2)^{-eps}
    return 2 + P - na - nb, s


@lru_cache(maxsize=None)
def F2(P, na, nb, nc):
    if na <= 0 or nc <= 0:
        return None
    S = na + nb + nc
    s = (gamma_ser(na + nb - 2 - P, 1) * gamma_ser(nc + nb - 2 - P, 1) * gamma_ser(2 + P - nb, -1)
         * gamma_ser(S - 4 - 2 * P, 2) * rgamma_ser(na, 0) * rgamma_ser(nc, 0) * rgamma_ser(2 + P, -1)
         * rgamma_ser(na + nc + 2 * nb - 4 - 2 * P, 2))
    s = s * mpow_ser(-2, REL)                         # (m^2)^{-2 eps}
    return 4 + 2 * P - S, s
