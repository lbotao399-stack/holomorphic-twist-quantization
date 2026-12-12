"""Exact checks for the BMHV Ward calculation, no integration approximation.
Run with Python 3 and SymPy. The chamber computations are rational.
These verify component and integral identities, not an enumeration of DR amplitudes.
"""

from itertools import product, combinations, permutations, combinations_with_replacement
from collections import defaultdict
from sympy import Rational
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, prod, comb
from sympy import I, eye, diag, zeros, Matrix, sqrt, LeviCivita, expand
from sympy.physics.matrices import msigma


def spinors():
    sigma = [I * eye(2)] + [msigma(j) for j in (1, 2, 3)]
    gamma = [
        -I * zeros(2).row_join(u).col_join((u if j == 0 else -u).row_join(zeros(2)))
        for j, u in enumerate(sigma)
    ]
    C = diag(I * msigma(2), -I * msigma(2))
    pl = diag(1, 1, 0, 0)
    pr = eye(4) - pl
    xi = Matrix([-1, 0, 0, 0])
    zeta = Matrix([0, -1, 0, 0])
    xb = xi.T * C
    assert xb == Matrix([[0, -1, 0, 0]]) and zeta.T * C == Matrix([[1, 0, 0, 0]])
    assert -I * sqrt(2) * (pl * xi)[0] == I * sqrt(2)
    assert -2 * xb[1] == 2
    for a, b, c in product(range(4), repeat=3):
        first = (
            -sum((xb * g)[a] * ((C * g * pl)[c, b] + (C * g * pr)[b, c]) for g in gamma)
            / 2
        )
        second = -2 * (xb * pl)[b] * (C * pr)[a, c]
        assert first + second == 0
    print(
        "4d spinor projections and 64 ordered coefficients of the Konishi contact: PASS"
    )


def colour():
    # SU(2) triplet plus neutral component. t_A=-i epsilon_Aij, y^(ij3)=delta^ij.
    t = [
        Matrix(4, 4, lambda i, j: -I * LeviCivita(a, i, j) if i < 3 and j < 3 else 0)
        for a in range(3)
    ]

    def y(i, j, k):
        return int(sorted([i, j, k])[0] == sorted([i, j, k])[1] and 3 in (i, j, k))

    # y(3,3,3) allowed. Symmetric invariant. Species slots b=bar phi, w=completed psi.
    c = range(3)
    f = range(3, 6)
    b = range(6, 10)
    w = range(10, 14)
    ar = range(14)
    par = [int(i in c or i in w) for i in ar]
    S = [zeros(14) for _ in ar]
    M = zeros(14)

    def setpair(x, left, r, v):
        S[x][left, r] = v
        S[x][r, left] = (-1) ** (par[left] * par[r]) * v

    for a in c:
        M[c[a], f[a]] = 4
        M[f[a], c[a]] = -4
        for i, j in product(c, repeat=2):
            setpair(c[a], c[i], c[j], LeviCivita(a, i, j))
            setpair(f[a], c[i], f[j], LeviCivita(j, a, i))
        for i, j in product(range(4), repeat=2):
            setpair(f[a], b[i], w[j], -2 * sqrt(2) * t[a][i, j])
            setpair(b[i], c[a], b[j], I * t[a][j, i])
            setpair(w[i], c[a], w[j], -I * t[a][i, j])
    for i in range(4):
        M[b[i], w[i]] = -I * sqrt(2)
        M[w[i], b[i]] = I * sqrt(2)
        for j, k in product(range(4), repeat=2):
            setpair(w[i], b[j], b[k], -I * sqrt(2) * y(i, j, k))
    for x, z in product(ar, repeat=2):
        sign = (-1) ** (par[x] * par[z])
        coeff = (M * S[z])[x, :]
        assert coeff == (-1) ** par[x] * (S[x] * M)[:, z].T
        assert coeff == -sign * (M * S[x])[z, :]
        assert (
            sum((coeff[o] * S[o] for o in ar if coeff[o]), zeros(14))
            == S[x] * M * S[z] - sign * S[z] * M * S[x]
        )

    # Explicitly test all sixteen ordered rows in the component table, g=1.
    def pair(x, z):
        return S[x] * M * S[z]

    for m, n in product(range(4), repeat=2):
        for a, d in product(c, repeat=2):
            assert pair(b[m], w[n])[a, d] == I * sqrt(2) * (t[d] * t[a])[n, m]
            assert pair(w[m], b[n])[a, d] == I * sqrt(2) * (t[a] * t[d])[m, n]
            assert pair(b[m], f[a])[d, b[n]] == -4 * (t[a] * t[d])[n, m]
            assert pair(f[a], b[m])[b[n], d] == 4 * (t[a] * t[d])[n, m]
            assert pair(w[m], f[a])[d, w[n]] == -4 * (t[d] * t[a])[m, n]
            assert pair(f[a], w[m])[w[n], d] == -4 * (t[d] * t[a])[m, n]
            assert (
                pair(f[a], f[d])[w[m], b[n]] == -8 * I * sqrt(2) * (t[d] * t[a])[n, m]
            )
            assert pair(f[a], f[d])[b[m], w[n]] == 8 * I * sqrt(2) * (t[a] * t[d])[m, n]
        for j in range(4):
            for a in c:
                assert pair(w[m], w[n])[a, b[j]] == -2 * I * sum(
                    t[a][m, k] * y(k, n, j) for k in range(4)
                )
                assert pair(w[m], f[a])[b[n], b[j]] == 4 * sqrt(2) * sum(
                    y(m, n, k) * t[a][j, k] for k in range(4)
                )
                assert pair(f[a], w[m])[b[n], b[j]] == -4 * sqrt(2) * sum(
                    t[a][n, k] * y(k, m, j) for k in range(4)
                )
    for a, d, e, left in product(c, repeat=4):
        assert pair(c[a], f[d])[e, left] == -4 * sum(
            LeviCivita(a, z, e) * LeviCivita(z, d, left) for z in c
        )
        assert pair(f[a], c[d])[e, left] == -4 * sum(
            LeviCivita(z, a, e) * LeviCivita(d, z, left) for z in c
        )
    for k, left in product(range(4), repeat=2):
        nonzero = any(
            pair(x, z) != zeros(14) for x in [c, b, w, f][k] for z in [c, b, w, f][left]
        )
        assert nonzero == (
            (k, left) not in [(0, 0), (0, 1), (1, 0), (2, 0), (0, 2), (1, 1)]
        )
    print(
        "SU(2) triplet + singlet: 196 ordered colour commutators, 16 pair supports, selected entries, invariant Yukawa: PASS"
    )

    return S, M, par


def check_ward_compositions(S, M, p):
    """Directly sum (12.4) in a free graded jet algebra using (12.19).
    A jet is (species, number of plus-dotted derivatives, number of minus-dotted
    derivatives), with the undotted index fixed to plus throughout. Colour slots
    0..2 are ghosts, 3..5 curvatures, 6..9 scalars and 10..13 fermions.
    """

    def sign(word, perm):
        return (-1) ** sum(
            p[word[i][0]] * p[word[j][0]]
            for u, i in enumerate(perm)
            for j in perm[u + 1 :]
            if j < i
        )

    @lru_cache(maxsize=4096)
    def path(w):
        s = S[w[0]]
        for z in w[1:]:
            s = s * M * S[z]
        return tuple((a, b, c) for (a, b), c in s.todok().items())

    @lru_cache(maxsize=4096)
    def derivatives(jets):
        # Expand the two Taylor series on the product of simplices. Distribute
        # each input derivative between the endpoints with binomial multiplicity.
        # The n-th power of the determinant supplies the remaining n derivatives on each end.
        n = len(jets) - 1
        ab = tuple(i for a, b in jets for i in (a, b))
        d = defaultdict(F)
        for sub in product(*(range(j + 1) for j in ab)):
            rev = tuple(j - h for j, h in zip(ab, sub))
            c = prod(comb(j, h) for j, h in zip(ab, sub)) * mom(
                tuple(i + j for i, j in zip(sub[::2], sub[1::2])),
                tuple(i + j for i, j in zip(rev[::2], rev[1::2])),
            )
            for h in range(n + 1):
                d[
                    sum(sub[::2]) + n - h,
                    sum(sub[1::2]) + h,
                    sum(rev[::2]) + h,
                    sum(rev[1::2]) + n - h,
                ] += (-1) ** h * comb(n, h) * c
        return tuple(
            (a, b, c, e, Rational(v.numerator, 2 * v.denominator))
            for (a, b, c, e), v in d.items()
            if v
        )

    @lru_cache(maxsize=4096)
    def operation(w):
        # For arity one the same expression gives S_X/2 with both output orders.
        # Overall (32*pi**2)**(-n) is common to every splitting and cancels.
        out = defaultdict(int)
        for perm in permutations(range(len(w))):
            s = sign(w, perm)
            for a, b, r in path(tuple(w[i][0] for i in perm)):
                for j, k, left, m, c in derivatives(tuple(w[i][1:] for i in perm)):
                    out[((a, j, k), (b, left, m))] += s * r * c
        return tuple((t, v) for t, v in out.items() if v)

    def apply(w, r, outer):
        # On the second application, the first two slots contain the inner outputs.
        # Consume exactly one, then sort the three remaining jets with graded signs.
        out = defaultdict(int)
        for picked in combinations(range(len(w)), r):
            if outer and sum(i < 2 for i in picked) != 1:
                continue
            rest = tuple(i for i in range(len(w)) if i not in picked)
            si = sign(w, picked + rest)
            for pair, v in operation(tuple(w[i] for i in picked)):
                word = pair + tuple(w[i] for i in rest)
                if outer:
                    # The free two-component Ward symbol on three outputs.
                    ord3 = tuple(sorted(range(3), key=word.__getitem__))
                    sg = si * sign(word, ord3)
                    word = tuple(word[i] for i in ord3)
                    if any(word[i] == word[i + 1] and p[word[i][0]] for i in (0, 1)):
                        continue
                    out[word] += v * sg
                else:
                    out[word] += v * si
        return tuple((t, v) for t, v in out.items() if v)

    def square(w):
        n = len(w) - 1
        out = defaultdict(int)
        terms = []
        marked = set()
        for i in range(n + 1):
            split = defaultdict(int)
            for u, a in apply(w, i + 1, False):
                for t, b in apply(u, n - i + 1, True):
                    split[t] += a * b
            split = {k: expand(v) for k, v in split.items() if expand(v) != 0}
            for t, v in split.items():
                if any(a < 3 and j + k == 1 for a, j, k in t):
                    marked.add(t)
                out[t] += v
            terms.append(len(split))
        bad = {t: expand(v) for t, v in out.items() if expand(v) != 0}
        print(
            "inputs",
            tuple(q[0] for q in w),
            "derivatives",
            sum(a + b for _, a, b in w),
            "support",
            terms,
            "linear marks",
            len(marked),
            "residual",
            len(bad),
            flush=True,
        )
        assert not bad, list(bad.items())[:3]
        return len(out), len(marked)

    samples = [
        (3, 4, 3),
        (3, 4, 5),
        (3, 10, 11),
        (3, 10, 13),
        (3, 4, 10),
        (3, 6, 10),
        (3, 4, 0),
        (3, 3, 4, 4),
        (3, 5, 10, 13),
        (3, 4, 6, 10),
    ]
    total = []
    for ws in samples:
        for der in (0, 1):
            total.append(
                square(
                    tuple(
                        (a, int(i == 0) * der, int(i == 1) * der)
                        for i, a in enumerate(ws)
                    )
                )
            )
    total.append(square(tuple((a, 0, 0) for a in (3, 4, 6, 10, 5))))
    total.append(square(tuple((a, 0, 0) for a in (3, 4, 3, 4, 3))))
    print(
        "Exact Ward cancellations across the samples:",
        sum(t[0] for t in total),
        "output coefficients including",
        sum(t[1] for t in total),
        "with a linear ghost",
    )
    assert (
        sum(t[0] for t in total[:20]) == 5899 and sum(t[1] for t in total[:20]) == 1760
    )


@lru_cache(None)
def mom(a, b):
    n = len(a) - 1
    f = F(
        prod(factorial(i + j + 1) for i, j in zip(a, b)),
        factorial(n + sum(a)) * factorial(n + sum(b)),
    )
    return f * sum(
        F(
            (-1) ** sum(h) * prod(comb(i, j) for i, j in zip(b, h)),
            prod(sum(a[i:]) + sum(h[i:]) + n + 1 - i for i in range(n + 1)),
        )
        for h in product(*(range(j + 1) for j in b))
    )


def powerwords(n, d):
    for p in combinations_with_replacement(range(2 * n + 2), d):
        yield tuple(p.count(j) for j in range(2 * n + 2))


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def up(k):
    return k[1], -k[0]


def mul(c, k):
    return tuple(c * z for z in k)


def add(k, v):
    return tuple(a + b for a, b in zip(k, v))


def amp(x, p, q, d, extra=None):
    if d < 0:
        return F(0)
    n = len(x) - 1
    y = tuple(dot(k, v) for k in (p, q) for v in x)

    def term(w):
        a = w[: n + 1]
        b = w[n + 1 :]
        integ = mom(a, b)
        if extra is not None:
            i, j = extra

            def inc(a):
                return a[:i] + (a[i] + 1,) + a[i + 1 :]

            integ = mom(inc(a), b) * up(p)[j] + mom(a, inc(b)) * up(q)[j]
        return integ * prod(c**i / F(factorial(i)) for c, i in zip(y, w))

    return dot(p, up(q)) ** n * sum(term(w) for w in powerwords(n, d))


# Exact interpolatory derivative at zero or integral from zero to one.
@lru_cache(None)
def quad(m, deriv):
    result = []
    for i in range(m + 1):
        a = [F(1)]
        for j in range(m + 1):
            if i == j:
                continue
            a = [
                F(-j, i - j) * left + F(m, i - j) * r
                for left, r in zip(a + [0], [0] + a)
            ]
        result.append(
            (F(i, m), a[1] if deriv else sum(v / F(j + 1) for j, v in enumerate(a)))
        )
    return result


def flux(n, d, j):
    p, q = (F(3), F(-1)), (F(2), F(5))
    x = tuple((F(i * i - 1, 5), F(2 * i + 3, 7)) for i in range(n + 1))
    e = (int(j == 0), int(j == 1))

    # Coefficient basis L,J_1,...,J_n,R. G_i = J_{i+1}-J_i with end terms.
    def G(i):
        return (
            [int(i == 0)]
            + [int(v == i + 1) - int(v == i) for v in range(1, n + 1)]
            + [int(i == n)]
        )

    left = [F(0)] * (n + 2)
    right = left.copy()
    for h, t in quad(n + d + 1, True):
        left[0] += t * amp(x, add(p, mul(h, e)), q, d)
        left[-1] += t * amp(x, p, add(q, mul(h, e)), d)
    old = amp(x, p, q, d - 1)
    for i in range(n + 1):
        left = add(left, mul(-x[i][j] * old, G(i)))
    for h, t in quad(n + d + 1, False):

        def end(y, z, p1, q1):
            return sum(
                dot(y, z) ** r
                / F(factorial(r))
                * amp(x[1:] if y == x[0] else x[:-1], p1, q1, d - r)
                for r in range(d + 1)
            )

        a = -up(p)[j] * t * end(x[0], mul(h, p), mul(1 - h, p), q)
        b = up(q)[j] * t * end(x[-1], mul(h, q), p, mul(1 - h, q))
        right = list(right)
        right[0] += (1 - h) * a
        right[1] += a
        right[-1] += (1 - h) * b
        right[-2] -= b
        for i in range(n):
            y = x[:i] + (add(mul(h, x[i]), mul(1 - h, x[i + 1])),) + x[i + 2 :]
            right = add(
                right,
                mul(
                    t * amp(y, p, q, d, (i, j)),
                    add(mul(1 - h, G(i)), mul(-h, G(i + 1))),
                ),
            )
    assert left == right, (n, d, j, left, right)
    return len(left)


if __name__ == "__main__":
    spinors()
    check_ward_compositions(*colour())
    print(
        "Exact boundary coefficients checked:",
        sum(flux(n, d, j) for n in range(2, 6) for d in range(3) for j in range(2)),
    )
    for n in range(1, 11):
        zero = (0,) * (n + 1)
        vol = F(1, factorial(n) ** 2 * factorial(n + 1))
        assert mom(zero, zero) == vol
        for i in range(n + 1):
            assert mom(tuple(int(j == i) for j in range(n + 1)), zero) == vol * F(
                2 * (n + 1 - i), (n + 1) * (n + 2)
            )
    print("Volumes and all first alpha moments through n=10: PASS")
