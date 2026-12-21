"""Compute both outer residues from the lower subgraphs at fixed momentum.

Order of operations: contract the short triangle with an external four-vector
r, then perform the second Wick contraction. This calculation uses neither
the covariance matrix of the full graph nor its inverse-time parametrization.
"""

from collections import defaultdict
from functools import cache
from math import factorial, comb

from sympy import QQ
from sympy.polys.rings import ring
from cone import SYMBOLS, P, sources, line_numbers
from period import K, L2, L3

B, k0, k1, k2, k3, r0, r1, r2, r3, t0, t1, t2, inv = ring(
    "k0 k1 k2 k3 r0 r1 r2 r3 t0 t1 t2 inv", QQ
)
k = k0, k1, k2, k3
r = r0, r1, r2, r3
t = t0, t1, t2
p = ((B.one, B.zero, B.zero, B.zero), (B.zero, B.one, B.zero, B.zero))
both = tuple(x + y for x, y in zip(*p))
zero = (B.zero,) * 4


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def norm(q):
    return q[1] * q[2] - q[0] * q[3]


def pairing(poly, slots):
    return poly.diff(slots[1]).diff(slots[2]) - poly.diff(slots[0]).diff(slots[3])


def at(poly, values):
    out = B.zero
    for key, a in poly.items():
        term = a * B.one
        for exponent, v in zip(key, values, strict=True):
            if exponent:
                term *= v**exponent
        out += term
    return out


@cache
def triangle_integral(m, i, j, subtract_zero):
    # The times on both uncut edges range from one to infinity.
    # Shift each by one before using the Dirichlet integral.
    result = K.zero
    for a in range(i + 1):
        for b in range(j + 1):
            deg = m - a - b - 2
            cf = QQ(
                comb(i, a) * comb(j, b) * factorial(a) * factorial(b), factorial(m - 1)
            )
            if deg > 0:
                fac = QQ(1, 3**deg) - (QQ(1, 2**deg) if subtract_zero else QQ.zero)
                result += fac * factorial(deg - 1) * cf
            else:
                assert deg == 0 and subtract_zero
                result -= (L3 - L2) * cf
    return result


def lower(label, f, outer):
    # The two long lines have momenta r and p_i-r up to sign.
    c, prime = line_numbers(label)
    m = c if prime is None else prime
    if c in outer:
        return {}
    if outer == (2, 4):
        q, b = k, subtract(subtract(both, k), r)
        ids = (0, 1, 3)
        centers = (zero, subtract(both, r), p[0])
        component = 1
    else:
        assert outer == (0, 3)
        q, b = r, k
        ids = (1, 2, 4)
        centers = (zero, subtract(both, r), subtract(p[0], r))
        component = 0
    args = (*q[:2], *b[:2])
    numerator = sum(
        (at(a, args) * d for a, d in zip(sources(label), (*q[2:], *b[2:]))), B.zero
    ) * at(f, args)
    beta = tuple(sum((s * d[j] for s, d in zip(t, centers)), B.zero) for j in range(4))
    saddle = (*(inv * z for z in beta), *r, *t, inv)
    h = inv * at(pairing(numerator, k), saddle)
    if m in outer:
        eta = inv * norm(beta) - sum((s * norm(d) for s, d in zip(t, centers)), B.zero)
        # One ordinary cut, then the marked rail on the outer pair.
        contribution = pairing(inv**2 * (at(numerator, saddle) + h * eta), r)
    else:
        contribution = inv**2 * h * (t[ids.index(m)] if prime is not None else 1)
    # Outer mean r=(1-z) p_i. On a marked outer rail the same factor
    # 1-z occurs once more from its proper time.
    by_power = defaultdict(lambda: K.zero)
    for key, cf in contribution.items():
        assert not any(key[:4])
        if any(v for j, v in enumerate(key[4:8]) if j != component):
            continue
        times = dict(zip(ids, key[8:11]))
        folded = times.pop(c)
        weight = triangle_integral(
            key[-1], *times.values(), folded == 0 and prime is not None
        )
        power = key[4 + component] + int(m in outer)
        by_power[power] += cf * weight
    out = defaultdict(lambda: K.zero)
    for n, coeff in by_power.items():
        for j in range(n + 1):
            out[j] += coeff * comb(n, j) * (-1) ** j
    return {j: v for j, v in out.items() if v}


def check(f):
    from period import integrate

    for label in SYMBOLS:
        for (face, *_), outer in zip(
            integrate(label, f), ((2, 4), (0, 3)), strict=True
        ):
            prediction = lower(label, f, outer)
            assert prediction == face, (label, outer, f, prediction, face)


if __name__ == "__main__":
    for f in (P.one, *P.gens, P.gens[1] * P.gens[2]):
        check(f)
        print(f, "both triangles agree on every placement", flush=True)
