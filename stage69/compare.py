"""Compare with the independent ordered Hessian implementation and test spectators."""

from ordinary import Ordinary, sp, I, pi
from itertools import permutations, product
from charge import Charge, physical_scale
from check_charge import beta, gamma, c, b


def compare(T, H, n, word):
    x = T.act(n, word)
    y = H.act(n, word)
    assert x.keys() == y.keys(), (word, n, len(x), len(y), list(set(x) ^ set(y))[:2])
    for w, v in x.items():
        z = sp.expand(
            v * (32 * pi**2) ** n * physical_scale(w) - y[w] * physical_scale(word)
        )
        assert z == 0, (n, word, w, v, y[w], z)
        assert (
            sum(p + q for _, _, p, q in w) - sum(p + q for _, _, p, q in word) == 2 * n
        )
    return len(x)


def theories(C, t, Wbar, g=1):
    return Ordinary(C, t, Wbar, g), Charge(
        {key: g * x for key, x in C.items()},
        {key: I * g * x for key, x in t.items()},
        Wbar,
    )


def adjoint():
    C = {(i, j, k): sp.LeviCivita(i, j, k).doit() for i, j, k in permutations(range(3))}
    t = {(i, j, k): I * C[j, i, k] for i, j, k in C}
    for i, j in product(range(3), repeat=2):
        T = sp.Matrix(3, 3, lambda a, b: t.get((i, a, b), 0))
        U = sp.Matrix(3, 3, lambda a, b: t.get((j, a, b), 0))
        assert T * U - U * T == sp.Matrix(
            3,
            3,
            lambda a, b: I
            * sum(C.get((k, i, j), 0) * t.get((k, a, b), 0) for k in range(3)),
        )
    G, H = theories(C, t, {})
    for n in range(1, 4):
        count = rows = nonzero = 0
        for names in product(("b", "beta", "gamma", "c"), repeat=n + 1):
            for shift in range(2):
                word = tuple(
                    (x, (i + shift * (i % 2)) % 3, int(i == shift), int(i == 1 - shift))
                    for i, x in enumerate(names)
                )
                length = compare(G, H, n, word)
                rows += 1
                nonzero += int(bool(length))
                count += length
        print(
            "Adjoint",
            n,
            "loops, words / nonzero / coefficients",
            rows,
            nonzero,
            count,
            flush=True,
        )
    for n in (4, 5):
        word = (b(2),) * (n - 1) + (beta(0), gamma(1, 1))
        print(
            "Higher Konishi derivative",
            n,
            "loops",
            compare(G, H, n, word),
            "coefficients",
            flush=True,
        )


def doublets():
    C = {(i, j, k): sp.LeviCivita(i, j, k).doit() for i, j, k in permutations(range(3))}
    t = {}
    for offset, q in ((0, 1), (2, -1)):
        for i in (0, 1):
            t[3, offset + i, offset + i] = q
            t[2, offset + i, offset + i] = sp.Rational((-1) ** i, 2)
            t[0, offset + i, offset + 1 - i] = sp.Rational(1, 2)
            t[1, offset + i, offset + 1 - i] = -I * (-1) ** i / 2
    y, z, g = sp.symbols("y z g")
    W = {
        (0, 3, 4): y,
        (1, 2, 4): -y,
        (0, 0, 3, 3): z,
        (0, 1, 2, 3): -2 * z,
        (1, 1, 2, 2): z,
    }
    return theories(C, t, W, g)


def examples():
    G, H = doublets()
    tests = [
        (c(0, 1), beta(4), b(3), beta(0, 0, 1), gamma(3)),
        (beta(0, 1), gamma(2), b(1), beta(3)),
        (b(2), c(1), b(0, 0, 1), c(0, 1)),
        (beta(2, 1), beta(1, 0, 1), beta(3), beta(0)),
        (beta(3, 1), b(0), beta(1), b(1)),
        (beta(3), c(0, 1), b(2), c(0, 1)),
    ]
    for i, word in enumerate(tests):
        sizes = [compare(G, H, n, word) for n in range(1, min(4, len(word) + 1))]
        print("Mixed doublet word", i + 1, "coefficients by loop", sizes, flush=True)
        if i + 1 == len(tests):
            assert not any(sizes)


if __name__ == "__main__":
    adjoint()
    examples()
