"""Check the physical projection, including all three gauge correction terms.

A free polynomial resolution has even variables x,y,v and exterior variables
theta,eta,u in that order. d y=eta, d u=v, q=theta ((x+v) d_x + d_y).
Conjugate d and q by exp(h T), T=(x+2 y) d_x^2 + d_v d_x.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import factorial


# Each key contains three powers followed by a bit mask.
def mix(*terms):
    out = defaultdict(F)
    for a, w in terms:
        for j, c in w.items():
            out[j] += a * c
    return {k: v for k, v in out.items() if v}


def product(a, b):
    out = defaultdict(F)
    for (i, j, k, p), z in a.items():
        for (l0, m, n, q), v in b.items():
            if p & q:
                continue
            sign = (-1) ** sum(
                (p >> r & 1) * (q & ((1 << r) - 1)).bit_count() for r in range(3)
            )
            out[i + l0, j + m, k + n, p | q] += sign * z * v
    return mix((1, out))


def der(a, i):
    out = {}
    for (j, k, m, p), v in a.items():
        w = [j, k, m]
        if i < 3 and w[i]:
            v *= w[i]
            w[i] -= 1
            out[*w, p] = v
        if i >= 3 and p & (1 << (i - 3)):
            b = 1 << (i - 3)
            out[*w, p - b] = v * (-1) ** ((p & (b - 1)).bit_count())
    return out


x, y, v, th, eta, u = [
    {(int(i == 0), int(i == 1), int(i == 2), 1 << (i - 3) if i >= 3 else 0): F(1)}
    for i in range(6)
]


def d(a):
    return mix((1, product(eta, der(a, 1))), (1, product(v, der(a, 5))))


def q(a):
    return product(
        th, mix((1, product(mix((1, x), (1, v)), der(a, 0))), (1, der(a, 1)))
    )


def h(a):
    a = mix((1, product(y, der(a, 4))), (1, product(u, der(a, 2))))
    return {k: t / (k[1] + k[2] + (k[3] >> 1).bit_count()) for k, t in a.items()}


def pi(a):
    return {k: t for k, t in a.items() if k[1] == k[2] == 0 and k[3] <= 1}


def T(a):
    return mix(
        (1, product(mix((1, x), (2, y)), der(der(a, 0), 0))), (1, der(der(a, 2), 0))
    )


def conj(L, z):
    return mix((1, L(T(z))), (-1, T(L(z))))


def gauge(z):
    return conj(d, z)


def susy(z):
    return conj(q, z)


def pair(L, z, w):
    return mix((1, L(product(z, w))), (-1, product(L(z), w)), (-1, product(z, L(w))))


def iterate(op, z, n):
    for _ in range(n):
        z = op(z)
    return z


def many(L, z, n):
    return mix(
        *(
            (
                F((-1) ** i, factorial(i) * factorial(n - i)),
                iterate(T, L(iterate(T, z, n - i)), i),
            )
            for i in range(n + 1)
        )
    )


def check():
    rows = [
        pi(a)
        for a in (
            pair(susy, x, x),
            pair(gauge, h(q(x)), x),
            pair(gauge, x, h(q(x))),
            q(h(pair(gauge, x, x))),
        )
    ]
    assert rows == [
        mix((2, th), (-2, product(x, th))),
        mix((-1, th)),
        mix((-1, th)),
        mix((4, th)),
    ]
    assert mix(*zip((1, -1, -1, -1), rows)) == mix((-2, product(x, th)))
    print(
        "physical pair constant / x terms",
        [[int(a.get(k, 0)) for k in ((0, 0, 0, 1), (1, 0, 0, 1))] for a in rows],
    )
    limit = 7
    # Compare the normalized lift with exp((p x - 2 y p^2/(1-p))/hbar).
    from math import comb

    for r in range(1, limit + 1):
        f = {(r, 0, 0, 0): F(1)}
        inc = [f]
        for n in range(1, r + 1):
            inc.append(h(mix(*((-1, many(d, inc[n - j], j)) for j in range(1, n + 1)))))
            expected = {}
            for j in range(1, min(n, r - n) + 1):
                expected[r - n - j, j, 0, 0] = F(
                    factorial(r) * (-2) ** j * comb(n - 1, j - 1),
                    factorial(j) * factorial(r - n - j),
                )
            assert inc[-1] == expected
        reduced = []
        for n in range(r + 1):
            value = mix(*((1, many(q, inc[n - j], j)) for j in range(n + 1)))
            # Apply pi (1 + delta h)^(-1). The raw result still contains boundaries.
            reduced.append(
                mix(
                    (1, value),
                    *((-1, many(d, h(reduced[n - j]), j)) for j in range(1, n + 1)),
                )
            )
            want = mix((r, product(th, f))) if n == 0 else {}
            if n == 1:
                want = mix((1 - r, product(th, der(f, 0))))
            assert pi(reduced[n]) == want, (r, n, pi(reduced[n]))
    print("gauge lift vs exponential, physical q on powers through", limit)


if __name__ == "__main__":
    check()
