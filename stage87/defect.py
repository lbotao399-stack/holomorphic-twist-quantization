"""Check the sourced BV conjugation and the lower-insertion Bianchi identity.

Free polynomial coordinates x even, theta odd. Their duals are alpha odd,
v even. All odd derivatives act from the left; the final odd test is external.
Keep the BV Laplacian, unlike the scaleless local term in the application.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import factorial
from itertools import product

one = (0, 0, 0, 0, 0, 0)
odd = (2, 3, 4)


class Poly(dict):
    def __add__(self, b):
        out = defaultdict(int, self)
        for m, c in b.items():
            out[m] += c
        return Poly({k: v for k, v in out.items() if v})

    def __neg__(self):
        return Poly({m: -c for m, c in self.items()})

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        if not isinstance(b, Poly):
            return Poly({m: c * b for m, c in self.items() if c * b})
        out = defaultdict(int)
        for m, c in self.items():
            for n, d in b.items():
                if any(m[i] and n[i] for i in odd):
                    continue
                sign = (-1) ** sum(m[i] * n[j] for i in odd for j in odd if i > j)
                out[tuple(a + v for a, v in zip(m, n))] += c * d * sign
        return Poly({k: v for k, v in out.items() if v})

    __rmul__ = __mul__

    def __pow__(self, n):
        value = Poly({one: 1})
        for _ in range(n):
            value = value * self
        return value

    def diff(self, i):
        out = Poly()
        for m, c in self.items():
            if m[i]:
                k = list(m)
                k[i] -= 1
                sign = (-1) ** sum(m[j] for j in odd if j < i) if i in odd else 1
                out[tuple(k)] = c * m[i] * sign
        return out

    def coeff(self, i, j):
        return Poly(
            {m[:i] + (0,) + m[i + 1 :]: c for m, c in self.items() if m[i] == j}
        )


def slot(i):
    return Poly({one[:i] + (1,) + one[i + 1 :]: 1})


x, v, alpha, theta, test, hbar = [slot(i) for i in range(6)]


def lap(f):
    return f.diff(1).diff(3) - f.diff(2).diff(0)


def bracket(a, b):
    # a even. The signs convert the first odd derivatives to right derivatives.
    return (
        -a.diff(2) * b.diff(0)
        - a.diff(0) * b.diff(2)
        + a.diff(1) * b.diff(3)
        + a.diff(3) * b.diff(1)
    )


def master(a):
    return Q(1, 2) * bracket(a, a) - hbar * lap(a)


def linear(a, f):
    return bracket(a, f) - hbar * lap(f)


def check():
    assert bracket(x, alpha) == -(x**0) and bracket(v, theta) == x**0
    # Nonzero antifield, transformation and measure terms.
    E = x**2 * v + alpha * theta * v + alpha * test * x
    S = x**3 + v**2 + theta * alpha * x + test * theta * v
    assert master(E) and lap(E) and bracket(E, E)
    count = 0
    for i, j, k, r in product(range(2), repeat=4):
        f = x**i * v**j * alpha**k * theta**r
        assert lap(E * f) == lap(E) * f + E * lap(f) + bracket(E, f)
        for n in range(6):
            # Extract the nth coefficient of the exponential conjugation;
            # multiply by hbar^n, retaining the two powers outside Delta.
            lhs = Poly()
            for a in range(n + 1):
                lhs += (
                    Q((-1) ** a, factorial(a) * factorial(n - a))
                    * hbar**2
                    * (E ** (n - a))
                    * lap((E**a) * f)
                )
            rhs = {
                0: hbar**2 * lap(f),
                1: -(hbar**2) * (bracket(E, f) + lap(E) * f),
                2: hbar**2 * Q(1, 2) * bracket(E, E) * f,
            }.get(n, Poly())
            assert lhs == rhs, (n, i, j, k, r)
            count += 1
    assert master(S + E) == master(S) + master(E) + bracket(E, S)
    assert not linear(S + E, master(S + E))
    print("conjugation coefficients", count, "and full sourced master identity: exact")

    A = S.coeff(4, 0)
    insertion = S.coeff(4, 1)
    E0 = E.coeff(4, 0)
    E1 = E.coeff(4, 1)
    assert master(S + E).coeff(4, 1) == linear(A, insertion) + bracket(
        E0, insertion
    ) + linear(A + E0, E1)
    assert bracket(E0, insertion) and linear(A + E0, E1)
    print("linear test with independent odd regulator and source directions: exact")

    def bare(a):
        return a + E0 + hbar * (a**2 + x * a.diff(0) ** 2)

    def tangent(a, b):
        return b + 2 * hbar * (a * b + x * a.diff(0) * b.diff(0))

    def lower(a):
        # Deliberately nonvanishing remainder in the partial square.
        return master(a) + hbar * x**2 * theta * a.diff(0)

    def residual(a):
        return master(bare(a)) - tangent(a, lower(a))

    def vary(operation, direction):
        return operation(A + direction * test).coeff(4, 1)

    D = lower(A)
    first = linear(bare(A), residual(A))
    second = vary(residual, D)
    rhs = -tangent(A, vary(lower, D))
    assert first + second == rhs and rhs
    # A second derivative of the bare map enters on a generic test.
    direction = alpha + x * theta
    hessian = 2 * hbar * (direction * D + x * direction.diff(0) * D.diff(0))
    # Output parameter moves across D on the right, giving a minus.
    naive = linear(bare(A), tangent(A, direction)) - tangent(A, vary(lower, direction))
    assert hessian and vary(residual, direction) == naive + hessian
    print("Bianchi monomials on LHS", len(first), len(second), "RHS", len(rhs))
    print("nonzero second bare derivative control", len(hessian))


if __name__ == "__main__":
    check()
