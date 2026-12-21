"""Test the two radial identities on independent polynomial gauge fields."""

from fractions import Fraction as F
from math import comb
from random import Random

ZERO = (0, 0, 0)


def scale(n, u):
    return tuple(n * v for v in u)


def sum3(*entries):
    return tuple(map(sum, zip(*entries))) if entries else ZERO


def bracket(v, w):
    # SU(2) in the orthonormal adjoint frame.
    return tuple(v[i - 2] * w[i - 1] - v[i - 1] * w[i - 2] for i in range(3))


def combine(*terms):
    keys = set().union(*(q for n, q in terms))
    return {k: sum3(*(scale(n, q[k]) for n, q in terms if k in q)) for k in keys}


def run(order):
    rng = Random(76)

    def field():
        return {
            (i, j): tuple(rng.randrange(-2, 3) for _ in range(3))
            for i in range(3)
            for j in range(3 - i)
        }

    V = field(), field()
    L = field(), field()
    X = field()

    def value(f):
        return f.get((0, 0), ZERO)

    def D(f, i):
        out = {}
        for a, v in f.items():
            if a[i]:
                key = (a[0] - int(i == 0), a[1] - int(i == 1))
                out[key] = sum3(out.get(key, ZERO), scale(a[i], v))
            for b, w in V[i].items():
                key = (a[0] + b[0], a[1] + b[1])
                if sum(key) <= order + 2:
                    out[key] = sum3(out.get(key, ZERO), bracket(w, v))
        return out

    # The derivative difference includes the commutator twice. Remove one copy.
    product = {}
    for (a, b), v in V[0].items():
        for (p, q), w in V[1].items():
            k = (a + p, b + q)
            product[k] = sum3(product.get(k, ZERO), bracket(v, w))
    curvature = combine((1, D(V[1], 0)), (-1, D(V[0], 1)), (-1, product))
    curl = combine((1, D(L[1], 0)), (-1, D(L[0], 1)))
    checks = 0
    for slope in range(order + 2):
        z = (1, slope)

        def along(f):
            return combine((z[0], D(f, 0)), (z[1], D(f, 1)))

        def powers(f):
            fields = [f]
            for _ in range(order + 1):
                fields.append(along(fields[-1]))
            return fields

        x = powers(X)
        f = powers(curvature)
        e = powers(curl)
        c = [{}] + powers(combine((z[0], L[0]), (z[1], L[1])))
        for i in (0, 1):
            weight = slope if i == 0 else -1
            # Differentiate the noncommutative powers in the polarization.
            d_x = {}
            d_c = L[i]
            for m in range(1, order + 1):
                if m == 1:
                    d_x = D(x[0], i)
                d_x = combine((1, along(d_x)), (1, D(x[m], i)))
                d_c = combine((1, along(d_c)), (1, D(c[m], i)))
                for y, d_y, ghost in ((x, d_x, False), (c, d_c, True)):
                    lhs = sum3(value(D(y[m], i)), scale(-F(1, m + 1), value(d_y)))
                    rhs = scale(F(weight, m + 1), value(e[m - 1])) if ghost else ZERO
                    for r in range(1, m + 1):
                        coefficient = F(1, r + 1) - (F(r, m * (m + 1)) if ghost else 0)
                        rhs = sum3(
                            rhs,
                            scale(
                                weight * comb(m, r) * coefficient,
                                bracket(value(f[r - 1]), value(y[m - r])),
                            ),
                        )
                    assert lhs == rhs, (m, i, ghost, slope, lhs, rhs)
                    checks += 3
    print(
        "independent polynomial SU(2) connection, through order",
        order,
        "component equalities",
        checks,
    )


if __name__ == "__main__":
    run(8)
