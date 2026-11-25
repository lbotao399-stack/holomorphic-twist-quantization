"""Stage 12: the local part of a triangle with one marked edge, for any numerator.

Triangle with edge momenta k_e = q - s_e, s_1 = 0, s_2 = p1, s_3 = p1 + p2.  The marked edge e_c
carries exp(-eps k_c^2) - 1, the other two C(k) = int_eps^L exp(-tau k^2) dtau.  With Schwinger
parameters tau_e, T = sum tau_e, u = 1/T, beta = sum tau_e s_e, gamma = sum tau_e s_e^2:

    int d^4q/(2pi)^4 q^alpha exp(-sum tau_e k_e^2)
        = u^2/(16 pi^2) * < (q + u beta)^alpha > * exp(u beta^2 - gamma),     <q_mu q_nu> = delta u/2 .

The scale-invariant part (independent of L, finite as eps -> 0) pairs 2n contracted q's with the
n-th order of the exponential.  Its monomials tau_2^i2 tau_3^i3 u^m have i2 + i3 = m - 2, and in
units of eps the parameter integrals are, for the placement c of the marked edge (a, b the others):

    no power of tau_c :  J(ia, ib) = int_1^oo int_1^oo t^ia s^ib [ (1+t+s)^-m - (t+s)^-m ]
    a power of tau_c  :  H(ia, ib, m) = int_1^oo int_1^oo t^ia s^ib (1+t+s)^-m          (only the eps term)

Both converge, so the local part has NO logarithm of eps/L.  Closed forms, l = log(3/2):

    J(i,j)   = i! j!/(m-1)! [ -l + sum_{(k,l')!=(0,0)} (k+l'-1)!/(k! l'!) (3^-(k+l') - 2^-(k+l')) ],   m = i+j+2
    H(i,j,m) = 1/(m-1)! sum_{k<=i, l'<=j} i! j!/(k! l'!) N!/3^(N+1),   N = m-3-i-j+k+l'.
"""
import math
from fractions import Fraction as Fr
from math import factorial as fac
import sympy as sp

QS = sp.symbols("q0:4"); BS = sp.symbols("b0:4"); CS = sp.symbols("c0:4")
T2, T3, U_ = sp.symbols("tau2 tau3 u")
ELL = sp.Symbol("l")


def J(i, j):
    """(rational part, coefficient of l)"""
    m = i + j + 2
    pref = Fr(fac(i) * fac(j), fac(m - 1))
    acc = Fr(0)
    for k in range(i + 1):
        for l_ in range(j + 1):
            if k + l_:
                acc += Fr(fac(k + l_ - 1), fac(k) * fac(l_)) * (Fr(1, 3 ** (k + l_)) - Fr(1, 2 ** (k + l_)))
    return pref * acc, -pref


def H(i, j, m):
    assert i + j <= m - 3
    acc = Fr(0)
    for k in range(i + 1):
        for l_ in range(j + 1):
            N = m - 3 - i - j + k + l_
            acc += Fr(fac(i) * fac(j), fac(k) * fac(l_)) * Fr(fac(N), 3 ** (N + 1))
    return acc / fac(m - 1)


def Hb(i, j, m, base):
    """int_1^oo int_1^oo t^i s^j (x + t + s)^-m dt ds,  base = x + 2  (i + j <= m - 3)"""
    assert i + j <= m - 3
    acc = Fr(0)
    for k in range(i + 1):
        for l_ in range(j + 1):
            N = m - 3 - i - j + k + l_
            acc += Fr(fac(i) * fac(j), fac(k) * fac(l_)) * Fr(fac(N), base ** (N + 1))
    return acc / fac(m - 1)


def J1(i):
    """bubble: int_1^oo [ t^i (1+t)^-(i+1) - 1/t ] dt = -log 2 + sum_{k=1}^i (2^-k - 1)/k ; (rational, coefficient of log 2)"""
    return sum((Fr(1, k) * (Fr(1, 2 ** k) - 1) for k in range(1, i + 1)), Fr(0)), Fr(-1)


def H1(i, m):
    """bubble: int_1^oo t^i (1+t)^-m dt,  i <= m - 2"""
    assert i <= m - 2
    return sum((Fr(fac(i), fac(k)) * Fr(fac(m - 2 - i + k), 2 ** (m - 1 - i + k)) for k in range(i + 1)), Fr(0)) / fac(m - 1)


def check_closed_forms(n=700):
    """midpoint rule in a = 1/t, b = 1/s on the unit square"""
    h = 1.0 / n
    pts = [(k + 0.5) * h for k in range(n)]
    worst = 0.0
    for (i, j) in [(0, 0), (1, 0), (2, 0), (1, 1), (3, 0), (2, 1)]:
        m = i + j + 2
        acc = 0.0
        for a_ in pts:
            t = 1.0 / a_
            for b_ in pts:
                s = 1.0 / b_
                acc += t**i * s**j * ((1 + t + s) ** -m - (t + s) ** -m) * t * t * s * s
        r, e = J(i, j)
        worst = max(worst, abs(acc * h * h - (float(r) + float(e) * math.log(1.5))))
    for (i, j, m) in [(0, 0, 3), (1, 0, 4), (0, 0, 4), (1, 1, 5), (2, 0, 5), (0, 1, 5)]:
        acc = 0.0
        for a_ in pts:
            t = 1.0 / a_
            for b_ in pts:
                s = 1.0 / b_
                acc += t**i * s**j * (1 + t + s) ** -m * t * t * s * s
        worst = max(worst, abs(acc * h * h - float(H(i, j, m))))
        assert H(i, j, m) == Hb(i, j, m, 3)
    for (i, j, m) in [(0, 0, 3), (1, 0, 4), (0, 1, 5)]:
        acc = 0.0
        for a_ in pts:
            t = 1.0 / a_
            for b_ in pts:
                s = 1.0 / b_
                acc += t**i * s**j * (t + s) ** -m * t * t * s * s
        worst = max(worst, abs(acc * h * h - float(Hb(i, j, m, 2))))
    fine = [(k + 0.5) / 200000 for k in range(200000)]
    for i in (0, 1, 2):
        acc = sum(((1 / a_) ** i * (1 + 1 / a_) ** -(i + 1) - a_) / (a_ * a_) for a_ in fine) / 200000
        r, e = J1(i)
        worst = max(worst, abs(acc - (float(r) + float(e) * math.log(2))))
    for (i, m) in [(0, 2), (1, 3), (0, 4), (2, 5)]:
        acc = sum((1 / a_) ** i * (1 + 1 / a_) ** -m / (a_ * a_) for a_ in fine) / 200000
        worst = max(worst, abs(acc - float(H1(i, m))))
    return worst


TAU = {1: sp.Symbol("tau1"), 2: T2, 3: T3}


def integrand(alpha, shift=0, edges=(1, 2, 3)):
    """the integrand of q^alpha in which 2n contracted q's meet the order n + shift of the exponential:
    shift = 0 is the scale-invariant part of a triangle, shift = -1 its part of order 1/eps,
    shift = +1 (with two edges) the scale-invariant part of a bubble"""
    S_ = {1: [0, 0, 0, 0], 2: list(BS), 3: [x + y for x, y in zip(BS, CS)]}
    beta = [sum(TAU[e] * S_[e][mu] for e in edges) for mu in range(4)]
    gamma = sum(TAU[e] * sum(x**2 for x in S_[e]) for e in edges)
    beta2 = sp.expand(sum(x**2 for x in beta))
    expr = sp.expand(sp.prod([(QS[mu] + U_ * beta[mu]) ** alpha[mu] for mu in range(4)]))
    total = 0
    for mon, cf in sp.Poly(expr, *QS).terms():
        if any(e % 2 for e in mon):
            continue
        n = sum(mon) // 2
        if n + shift < 0:
            continue
        wick = sp.prod([sp.factorial2(e - 1) for e in mon if e > 0]) * (U_ / 2) ** n
        total += cf * wick * (beta2 * U_ - gamma) ** (n + shift) / sp.factorial(n + shift)
    return sp.expand(total * U_**2)


def _rat(x):
    return sp.Rational(x.numerator, x.denominator)


def divergent_parts(alpha, ext_subs=None):
    """for q^alpha: {placement c: coefficient of 1/eps} of a triangle, sympy polynomials, units 1/(16 pi^2)"""
    expr = integrand(alpha, shift=-1)
    out = {1: 0, 2: 0, 3: 0}
    if expr != 0:
        for (i2, i3, m), cf in sp.Poly(expr, T2, T3, U_).terms():
            assert i2 + i3 == m - 3
            out[1] += cf * _rat(Hb(i2, i3, m, 3) - Hb(i2, i3, m, 2))
            out[2] += cf * _rat(Hb(i3, 0, m, 3) - (Hb(i3, 0, m, 2) if i2 == 0 else 0))
            out[3] += cf * _rat(Hb(0, i2, m, 3) - (Hb(0, i2, m, 2) if i3 == 0 else 0))
    res = {}
    for c_, a in out.items():
        a = sp.expand(a)
        res[c_] = sp.expand(sp.sympify(a).subs(ext_subs, simultaneous=True)) if ext_subs else a
    return res


def bubble_parts(alpha, pair, ext_subs=None):
    """for q^alpha in a loop with the two edges of `pair` only: {marked edge c: (rational part,
    coefficient of log 2)} of the scale-invariant part, units 1/(16 pi^2)"""
    expr = integrand(alpha, shift=1, edges=pair)
    a_, b_ = pair
    out = {a_: [0, 0], b_: [0, 0]}
    if expr != 0:
        for (ia, ib, m), cf in sp.Poly(expr, TAU[a_], TAU[b_], U_).terms():
            assert ia + ib == m - 1, "not scale invariant"
            for c_, (k, i) in ((a_, (ia, ib)), (b_, (ib, ia))):
                if k == 0:
                    r, e = J1(i)
                else:
                    r, e = H1(i, m), Fr(0)
                out[c_][0] += cf * _rat(r); out[c_][1] += cf * _rat(e)
    res = {}
    for c_, (x, y) in out.items():
        x, y = sp.expand(x), sp.expand(y)
        if ext_subs:
            x, y = sp.expand(sp.sympify(x).subs(ext_subs, simultaneous=True)), sp.expand(sp.sympify(y).subs(ext_subs, simultaneous=True))
        res[c_] = (x, y)
    return res


def local_parts(alpha, ext_subs=None):
    """for q^alpha: {placement c: (rational part, coefficient of l)} as sympy polynomials in the
    external variables, units 1/(16 pi^2)"""
    expr = integrand(alpha)
    out = {1: [0, 0], 2: [0, 0], 3: [0, 0]}
    if expr != 0:
        for (i2, i3, m), cf in sp.Poly(expr, T2, T3, U_).terms():
            assert i2 + i3 == m - 2, "not scale invariant"
            # placement 1: marked e1, (a, b) = (2, 3)
            r, e = J(i2, i3)
            out[1][0] += cf * sp.Rational(r.numerator, r.denominator); out[1][1] += cf * sp.Rational(e.numerator, e.denominator)
            # placement 2: marked e2, (a, b) = (3, 1); tau_1 never appears
            if i2 == 0:
                r, e = J(i3, 0)
            else:
                r, e = H(i3, 0, m), Fr(0)
            out[2][0] += cf * sp.Rational(r.numerator, r.denominator); out[2][1] += cf * sp.Rational(e.numerator, e.denominator)
            # placement 3: marked e3, (a, b) = (1, 2)
            if i3 == 0:
                r, e = J(0, i2)
            else:
                r, e = H(0, i2, m), Fr(0)
            out[3][0] += cf * sp.Rational(r.numerator, r.denominator); out[3][1] += cf * sp.Rational(e.numerator, e.denominator)
    res = {}
    for c_, (a, b) in out.items():
        a, b = sp.expand(a), sp.expand(b)
        if ext_subs:
            a, b = sp.expand(sp.sympify(a).subs(ext_subs, simultaneous=True)), sp.expand(sp.sympify(b).subs(ext_subs, simultaneous=True))
        res[c_] = (a, b)
    return res
