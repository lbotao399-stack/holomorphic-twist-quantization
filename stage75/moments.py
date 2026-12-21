"""Integrate the normalized Gaussian with the short boundary and both lower graphs."""

from functools import cache
from itertools import product
from math import factorial, comb

from channel import QQ, gaussian, canonical, P, cone
from rectangle import K, zero, one, log, box, face

rho, u, z, w = cone.rho, cone.u, cone.z, cone.w

A = {0: (0, 3), 1: (0, 3, 4), 3: (0, 3)}
B = {0: (2, 4), 1: (2,), 3: (2,)}
PREF = {0: (-1, -1, 0), 1: (-2, 0, 0), 3: (-1, 0, 1)}


@cache
def simplex(powers, cut, time):
    """Fraction monomial on a translated simplex. A fixed fraction is time*x."""
    fixed = powers[cut] if cut is not None else 0
    if fixed and not time:
        return ()
    free = tuple(e for k, e in enumerate(powers) if k != cut)
    assert len(free) >= 1
    width = len(free) + int(cut is not None) * time
    out = [zero] * (sum(powers) + len(free))
    for pattern in product(*(range(e + 1) for e in free)):
        m = sum(pattern) + len(free) - 1
        a = sum(powers) - sum(pattern)
        coef = QQ(1, factorial(m))
        for i, e in zip(pattern, free):
            coef *= comb(e, i) * factorial(i)
        for j in range(m + 1):
            out[a + j] += coef * comb(m, j) * (-width) ** j
    return tuple((i, v) for i, v in enumerate(out) if v)


@cache
def fractions(h, c, t, k, degree):
    a, b = A[h], B[h]
    ac = a.index(c) if c in a else None
    bc = b.index(c) if c in b else None
    if h == 1:
        vals = {}
        for j in range(degree + 1):
            for i, v in simplex((k, 0, j), ac, t):
                vals[i] = vals.get(i, zero) + v * (-1) ** j * comb(degree, j)
        return tuple((i, v) for i, v in vals.items() if v), ((0, one),)
    if h == 3:
        assert not degree
        return simplex((k, 0), ac, t), ((0, one),)
    return simplex((k, 0), ac, t), simplex((degree, 0), bc, t)


def insert(g, h, c, m):
    """Measure x^a y^b / H^e after removing the marked time and endpoint factors."""
    a, b, e = PREF[h]
    if c in A[h]:
        a += 1
    if c in B[h]:
        b += 1
    if m in A[h]:
        a -= 1
        g *= {0: z, 3: w - z if h == 1 else 1 - z, 4: 1 - w}[m]
    elif m in B[h]:
        b -= 1
        if h == 0:
            g *= w if m == 2 else 1 - w
    elif m == 1:
        e += 1
        g, r = g.div(u)
        assert not r
        g *= 1 - u
    else:
        assert m is None
    # Extract the factors that prevent a double pole before integrating.
    for factor in (rho, 1 - rho):
        if (factor == rho and a < -1) or (factor != rho and b < -1):
            g, r = g.div(factor)
            assert not r, (h, c, m)
            if factor == rho:
                a += 1
            else:
                b += 1
            e += 1
    assert a >= -1 and b >= -1
    return g, a, b, e


@cache
def middle(c, m, j):
    """Tuples of (numerator power of H, denominator power of 1+H, scalar)."""
    if c != 1:
        return ((0, j + 1, QQ(1, j + 1)),)
    if m is None:
        return ((1, j + 2, one),)
    return tuple((2, i, -one) for i in range(1, j + 3))


def scales(g, h, c, m):
    g, a, b, e = insert(g, h, c, m)
    for t in (1, 0) if m is not None and c != 1 else (1,):
        X = QQ(1, len(A[h]) - int(not t and c in A[h]))
        Y = QQ(1, len(B[h]) - int(not t and c in B[h]))
        table = {}
        for (i, j, k, degree), v in g.items():
            first, second = fractions(h, c, t, k, degree)
            for (p, q, r), (n, s), (o, d) in product(middle(c, m, j), first, second):
                key = a + i, b, e + i - p, q, n, o
                table[key] = table.get(key, zero) + (1 if t else -1) * v * r * s * d
        yield X, Y, {k: v for k, v in table.items() if v}


@cache
def correction(n, h):
    """Moment with log of the smallest fraction of a free branch."""
    return h**n / n if n else log(h)


def evaluate(g, h, c, m):
    bare = K.zero
    residues = [K.zero, K.zero]
    lower = [K.zero, K.zero]
    pieces = {}
    for X, Y, table in scales(g, h, c, m):
        for (a, b, e, d, n, o), v in table.items():
            bare += v * box(a + n, b + o, e, d, X, Y)
            key = (a + n, b + o, e, d)
            pieces[key] = pieces.get(key, zero) + v
            if a == -1 and c not in A[h]:
                # The finite parts at a cut and at its contact add before taking the face.
                f = v * face(b + o - e, d, Y)
                if not n:
                    residues[0] += f
                lower[0] += f * correction(n, X)
            if b == -1 and c not in B[h]:
                # Contact terms are integrated with the same finite part.
                f = v * face(a + n - e, d, X)
                if not o:
                    residues[1] += f
                lower[1] += f * correction(o, Y)
    for (a, b, e, d), v in pieces.items():
        if v:
            assert a + b - e >= -1, (h, c, m, a, b, e, d)
    return tuple(residues), tuple(lower), bare, bare - sum(lower)


def inputs(jet, idx, c, m):
    p0, p1, r0, r1 = P.gens
    if idx in (2, 4):
        jet = jet.compose(dict(zip(P.gens, (1 - p1 - r1, 1 - p0 - r0, r1, r0))))
        flip = {0: 2, 2: 0}
        c, m = flip.get(c, c), flip.get(m, m)
    if idx and (c == 2 or (c != 1 and m == 1)):
        jet = jet.compose({r0: 1 - p0 - r0, r1: 1 - p1 - r1})
    return jet


def integrate(idx, c, m, num, jet=P.one):
    jet = inputs(jet, idx, c, m)
    h, c, m, f = canonical(idx, c, m, num)
    return evaluate(gaussian(f, h, jet), h, c, m)
