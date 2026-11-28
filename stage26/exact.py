#!/usr/bin/env python3
"""Stage 26: exact simplex integrals  int_{Delta_{n-1}} P(x) exp(sum_i x_i L_i) dx  (plain Lebesgue measure on
x_1..x_{n-1}, x_n = 1 - sum), for polynomial P and symbolic linear forms L_i, by iterated one-variable integration
    int_0^U x^m e^{c x} dx = e^{cU} sum_{j=0}^m (-1)^j m!/(m-j)! U^{m-j}/c^{j+1} - (-1)^m m!/c^{m+1}   (c != 0),
                           = U^{m+1}/(m+1)                                                          (c == 0).
The result is returned as {exponent: coefficient}, exponent a canonical (expanded) linear form, coefficient a
rational function; distinct exponents are linearly independent functions, so two generating functions are equal
iff their coefficients agree exponent by exponent.
"""
from math import factorial
import sympy as sp


def _is_zero(c):
    return sp.expand(c) == 0


def integrate_simplex(P, xs, Ls):
    n = len(xs)
    if n == 1:
        return {sp.expand(Ls[0]): sp.expand(P.subs(xs[0], 1))}
    # eliminate x_n
    rest = list(xs[:-1])
    P = sp.expand(P.subs(xs[-1], 1 - sum(rest)))
    expo = sp.expand(Ls[-1] + sum(x * (L - Ls[-1]) for x, L in zip(rest, Ls[:-1])))
    terms = [(P, expo)]
    remaining = list(rest)
    while remaining:
        xk = remaining.pop(0)
        U = 1 - sum(remaining)
        new = []
        for poly, ex in terms:
            c = sp.expand(ex.coeff(xk))
            ex0 = sp.expand(ex - c * xk)
            pp = sp.Poly(poly, xk)
            for (m,), pm in pp.terms():
                if _is_zero(c):
                    new.append((sp.expand(pm * U ** (m + 1) / (m + 1)), ex0))
                else:
                    acc = 0
                    for j in range(m + 1):
                        acc += (-1) ** j * sp.Rational(factorial(m), factorial(m - j)) * U ** (m - j) / c ** (j + 1)
                    new.append((sp.expand(pm * acc), sp.expand(ex0 + c * U)))
                    new.append((sp.expand(-pm * (-1) ** m * factorial(m) / c ** (m + 1)), ex0))
        # merge equal exponents
        merged = {}
        for poly, ex in new:
            merged[ex] = merged.get(ex, 0) + poly
        terms = [(sp.expand(p), e) for e, p in merged.items()]
    out = {}
    for poly, ex in terms:
        e = sp.expand(ex)
        out[e] = out.get(e, 0) + poly
    return {e: v for e, v in out.items()}


def add_into(acc, d, scale=1):
    for e, v in d.items():
        e = sp.expand(e)
        acc[e] = acc.get(e, 0) + scale * v
    return acc


def simplify_map(d):
    out = {}
    for e, v in d.items():
        vv = sp.factor(sp.cancel(sp.together(v)))
        if vv != 0:
            out[e] = vv
    return out
