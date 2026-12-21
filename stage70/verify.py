"""Check the full post-forest Laurent pair by a second set of beta integrals."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial

from kernel import kernel, const_bar


@lru_cache(None)
def g(k, r):
    """Power, first coefficient, relative derivative of Gamma(k+r eps).

    Take Euler's constant equal to 5 to test its exact cancellation.
    """
    z, d, shift = F(1), F(-5 * r), 0
    if k > 1:
        for j in range(1, k):
            z *= j
            d += F(r, j)
    else:
        for j in range(k, 1):
            if j:
                z /= j
                d -= F(r, j)
            else:
                z /= r
                shift -= 1
    return shift, z, d


@lru_cache(None)
def ratio(top, bottom):
    e, c, d = 0, F(1), F(0)
    for args in top:
        p, w, h = g(*args)
        e += p
        c *= w
        d += h
    for args in bottom:
        p, w, h = g(*args)
        e -= p
        c /= w
        d -= h
    return e, c, d


def scalar_block(order, slope):
    return ratio(
        tuple((1 + x, -slope) for x in order),
        ((sum(order) + len(order), -len(order) * slope),),
    )


def radial(degrees, h, u, v, w, remove, scale):
    """Differentiate in the three invariants, then take P2=0 and Q2=S2=1.

    The factor Delta**(-t) becomes (u*(1-u))**(-t). Integration variables
    are u and v/(1-u). A counterterm freezes one bundle at its own residue.
    """
    m = len(degrees)
    a, b = 2 - m + w, 2 - h + v
    if (remove == "m" and a > 0) or (remove == "h" and b > 0):
        return F(0), F(0)
    assert a + b >= 2
    x = 0 if remove == "m" else m - 1
    y = 0 if remove == "h" else h - 1
    t = 1 + x + y
    order, c, d = ratio(
        ((0, t), (a + b, x + y - t), (u + 1, -t)),
        ((a + b, x + y), (a + b + u + 1, x + y - 2 * t)),
    )
    order += 1
    d += t * scale
    for name, j, k, arg in [("m", m, a, degrees), ("h", h, b, (0,) * h)]:
        p, z, r = g(k, j - 1)
        f, cz, rz = scalar_block(arg, int(remove != name))
        order += p + f
        c *= z * cz
        if name != remove:
            d += r + rz
    if remove:
        c *= -1
    assert order in (0, -1)
    return (c, c * d) if order == -1 else (F(0), c)


def expand(scalars, fermion, p, q):
    """Use (v,w) alone for L=S-K and K, with no use of the u identity."""
    y = {(0, 0): 1}
    for slot, powers in enumerate((*scalars, fermion)):
        for t, j in enumerate(powers):
            sign = -1 if slot < len(scalars) else 1
            s = p[t] + q[t]
            for _ in range(j):
                z = defaultdict(int)
                for (v, w), c in y.items():
                    if sign == -1:
                        z[v, w] += s * c
                    z[v + 1, w] += q[t] * sign * c
                    z[v, w + 1] += s * sign * c
                y = z
    return y


def compare(scalars, fermion, h, p, q, scale):
    deg = tuple(map(sum, scalars))
    N = len(scalars) + h - 2
    z = expand(scalars, fermion, p, q)
    read = [defaultdict(F), defaultdict(F)]
    for order in (0, 1):
        for (i, j, k, r, s, t, l), c in kernel(
            scalars, fermion, h, pole=(order == 0)
        ).items():
            assert i + j + k == N and r + s + t + l == sum(deg) + sum(fermion)
            read[order][i, j, k] += c * p[0] ** r * p[1] ** s * q[0] ** t * q[1] ** l
    checks = 0
    for i in range(N + 1):
        for j in range(N - i + 1):
            k = N - i - j
            pole = value = F(0)
            for (v, w), c in z.items():
                for remove in ("", "h", "m"):
                    a, b = radial(deg, h, j + k, v + i + j, w + i + k, remove, scale)
                    pole += a * c
                    value += b * c
            factor = F((-1) ** N, factorial(i) * factorial(j) * factorial(k))
            assert read[0][i, j, k] == factor * pole, (deg, h, i, j, k, pole, read[0])
            assert read[1][i, j, k] == factor * value, (deg, h, i, j, k, value, read[1])
            checks += 1
    return checks


def ordered(scalar, fermion):
    """Direct integration of x1=t1*alpha+(1-t1)*beta and x2 analogously."""
    z = defaultdict(F)
    for r, s, t, l in product(*(range(k + 1) for k in scalar + fermion)):
        # Pick P, instead of Q, from each component. Then expand (1-t1),(1-t2).
        coeff = 1
        for a, b in zip(scalar + fermion, (r, s, t, l)):
            coeff *= comb(a, b)
        M = sum(scalar) - r - s
        L = sum(fermion) - t - l
        key = (
            0,
            0,
            0,
            r + t,
            s + l,
            scalar[0] + fermion[0] - r - t,
            scalar[1] + fermion[1] - s - l,
        )
        for x in range(t + l + 1):
            for y in range(L + 1):
                z[key] += F(
                    coeff * (-1) ** (x + y) * comb(t + l, x) * comb(L, y),
                    (M + y + 1) * (sum(scalar) + x + y + 2),
                )
    return dict(z)


if __name__ == "__main__":
    count = 0
    for d in range(9):
        for x in range(d + 1):
            for y in range(d - x + 1):
                for t in range(d - x - y + 1):
                    s, f = (x, y), (t, d - x - y - t)
                    assert ordered(s, f) == kernel([s], f, 1)
                    count += 1
    print("Stage 59 ordered one-loop jet polynomials through degree 8:", count)
    count = 0
    for m in range(1, 11):
        for x, y, z in product(range(3), repeat=3):
            s = [(x, 1)] + [(0, 0)] * (m - 1)
            f = (y, z)
            for pole in (True, False):
                terms = kernel(s, f, 1, pole=pole)
                total = sum(
                    c for (i, j, k, r, t, l, o), c in terms.items() if j + l + o == 0
                )
                assert total == (0 if pole else const_bar(s, f))
            count += 1
    print("Quadratic barred potential, pole and finite values through 10 loops:", count)
    for n in range(1, 9):
        count = 0
        for m in range(1, n + 1):
            h = n + 1 - m
            for s, f, p, q, scale in [
                ([(0, 0)] * m, (0, 0), (2, 1), (-1, 2), 7),
                ([(1, 1)] + [(0, 0)] * (m - 1), (1, 0), (3, -2), (1, -1), -9),
                (
                    [(0, 1)] * (m > 1) + [(1, 0)] + [(0, 0)] * max(0, m - 2),
                    (0, 1),
                    (2, 3),
                    (-1, 3),
                    0,
                ),
            ]:
                count += compare(s, f, h, p, q, scale)
        print(n, "loops, independent double beta integrals, pole and finite:", count)
