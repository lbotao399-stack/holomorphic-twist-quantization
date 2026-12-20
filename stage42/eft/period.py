"""Rational BMHV integrals for a potential vertex with arms of arbitrary length.

Order of output momentum slots: unpaired legs at the potential, then arm tips.
An input jet (i, j) means i plus-dot-plus and j plus-dot-minus derivatives,
without factorials. A tip is a single leg. Jets and powers are nonnegative.
No momentum samples, fits, nilpotence equations, or symbolic packages.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, prod


@lru_cache(maxsize=16384)
def ordered_numerator(pq):
    """Integral over ordered ratios, with exponential radial factors."""
    values = {0: F(1)}
    for p, q in reversed(pq):
        nxt = defaultdict(F)
        for degree, value in values.items():
            for j in range(q+1):
                power = degree+p+j+1
                nxt[power] += value * F((-1)**j * comb(q, j) * factorial(p+q+1), power)
        values = nxt
    return sum(values.values())


def fan_moment(pq):
    n = len(pq)-1
    p, q = map(sum, zip(*pq))
    return ordered_numerator(tuple(pq)) / (factorial(n+p)*factorial(n+q))


def moment(center, arms):
    """Integral including alpha_0. arms contain (power of beta_0, ((p,q),...))."""
    n = sum(len(pq) for h, pq in arms)
    a = center + sum(p for h, pq in arms for p, q in pq)
    result = F(factorial(center+1), factorial(n+1+a))
    for h, pq in arms:
        assert pq
        b = sum(q for p, q in pq)
        result *= F(factorial(h), factorial(len(pq)+b+h)) * ordered_numerator(tuple(pq))
    return result


def zero(j):
    return ((0, 0),)*j


def bump(jets, idx, spin, power=1):
    new = list(jets[idx])
    new[spin] += power
    return jets[:idx]+(tuple(new),)+jets[idx+1:]


@lru_cache(maxsize=8192)
def kernel(center, arms, free, integrate=moment):
    """Return (output jets, rational weight) pairs before colour and statistics.

    Parameters are the central input jet, tuple of nonempty arms of input jets
    ordered outwards, and number of free central legs. Works also for n=0.
    The prefactor (32 pi^2)^(-n) and the ordered interaction tensors are external.
    """
    assert free >= 0 and all(arms)
    n = sum(map(len, arms))
    size = free + len(arms)
    if not size:
        return (((), F(1)),) if not n and center == (0, 0) else ()
    # Each branch determinant supplies one P and one tip momentum.
    # Expand P powers together after the shifts and determinant signs.
    zero_arms = tuple(zero(len(arm)) for arm in arms)
    shifted = {(zero(size), center, zero_arms): 1}
    for i, arm in enumerate(arms):
        for j, jet in enumerate(arm):
            for spin, degree in enumerate(jet):
                if not degree:
                    continue
                nxt = defaultdict(int)
                for (jets, power, pq), coeff in shifted.items():
                    for a in range(degree+1):
                        out = bump(jets, free+i, spin, degree-a)
                        y = list(power)
                        y[spin] += a
                        row = bump(bump(pq[i], j, 0, a), j, 1, degree-a)
                        nxt[out, tuple(y), pq[:i]+(row,)+pq[i+1:]] += coeff * comb(degree,a)
                shifted = nxt
        m = len(arm)
        nxt = defaultdict(int)
        for (jets, power, pq), coeff in shifted.items():
            for j in range(m+1):
                out = bump(bump(jets, free+i, 0, j), free+i, 1, m-j)
                y = (power[0]+m-j, power[1]+j)
                nxt[out, y, pq] += coeff * (-1)**j * comb(m,j)
        shifted = {key:v for key,v in nxt.items() if v}

    # P = sum of central momenta + sum of beta_0 times the corresponding tip.
    # Sum over allocations of P derivatives. h counts beta_0 powers on each arm.
    out = defaultdict(F)
    for (jets, power, pq), coeff in shifted.items():
        terms = {(jets, (0,)*len(arms)): coeff}
        for spin, degree in enumerate(power):
            for _ in range(degree):
                nxt = defaultdict(int)
                for (word, exps), value in terms.items():
                    for k in range(size):
                        h = list(exps)
                        if k >= free:
                            h[k-free] += 1
                        nxt[bump(word,k,spin),tuple(h)] += value
                terms = nxt
        for (word, h), value in terms.items():
            out[word] += value * integrate(sum(center), tuple(zip(h,pq)))
    return tuple(sorted((key,v) for key,v in out.items() if v))


def evaluate(poly, momenta):
    return sum(c * prod(p[0]**u * p[1]**v for (u, v), p in zip(jets, momenta))
               for jets, c in poly)


def det(p, q):
    return p[0]*q[1]-p[1]*q[0]
