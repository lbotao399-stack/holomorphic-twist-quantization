"""Run the derivative comparison, basis change and the independent charge checks."""

from collections import Counter
from pathlib import Path
from evaluate import output
from itertools import permutations
import radial

from split import Covariant, H
from translation import Jets, add, apply, derivative, replace, sp, su2, times, word
from compare import b, beta, c, gamma, doublets, theories
from charge import physical_row

pi = sp.pi
g = sp.Symbol("g")


def paired(x, y):
    return add(*(word(x(i), y(i)) for i in range(3)))


def deriv(i, x):
    return apply(lambda w: derivative(i, w), x)


def bracket(x, y, z):
    return add(
        *(
            times(sp.LeviCivita(i, j, k).doit(), word(x(i), y(j), z(k)))
            for i, j, k in permutations(range(3))
        )
    )


def spin(data, direction):
    def act(w):
        return add(
            *(
                times(
                    q if direction == 1 else p,
                    replace(w, k, (x, i, p + direction, q - direction)),
                )
                for k, (x, i, p, q) in enumerate(w)
                if (q and direction == 1) or (p and direction == -1)
            )
        )

    return apply(act, data)


def check_U(G, data):
    x = G.U(data)
    assert G.inverse(x) == data
    assert G.U(G.inverse(data)) == data
    assert G.s(0, x) == G.U(G.s(0, data))
    for i in (0, 1):
        assert G.T(i, x) == G.U(deriv(i, data))
        assert G.s(0, G.T(i, data)) == G.T(i, G.s(0, data))
    for i in (-1, 1):
        assert spin(x, i) == G.U(spin(data, i))
    assert G.T(0, G.T(1, data)) == G.T(1, G.T(0, data))
    return len(add(x, times(-1, data)))


def test_generator(G):
    x = paired(lambda i: c(i, 2), b)
    assert G.U(x) == x
    a, b1, d = [
        paired(lambda i: c(i, p, q), lambda i: c(i, u, v))
        for p, q, u, v in ((0, 1, 3, 0), (1, 0, 2, 1), (1, 1, 2, 0))
    ]
    two = G.s(1, x)
    assert two == times(
        g**2 / (24 * pi**2), add(times(-2, a), times(2, b1), times(-3, d))
    )
    z = bracket(b, lambda i: c(i, 1), lambda i: c(i, 1))
    for y, q in zip((a, b1, d), (-3, 1, 3)):
        assert add(G.U(y), times(-1, y)) == times(q * g / 6, z)
    assert G.Q(1, x) == add(two, times(-(g**3) / (144 * pi**2), z))
    print("symmetric covariant correction", G.Q(1, x)[b(0), c(1, 1), c(2, 1)])
    left = paired(b, lambda i: b(i, 2))
    right = paired(lambda i: b(i, 1), lambda i: b(i, 1))
    assert H(0, G.s(1, H(1, x))) == times(
        g**2 / (144 * pi**2), add(times(3, left), right)
    )
    assert H(0, H(1, two)) == times(-(g**2) / (144 * pi**2), add(times(2, left), right))
    k = G.homotopy(1, x)
    assert k == times(g**2 / (144 * pi**2), paired(b, lambda i: b(i, 2)))
    assert not G.homotopy(0, x)
    res = add(
        *(
            add(
                G.translate(i, 0, G.translate(1 - i, 1, x)),
                times(-1, G.translate(i, 1, G.translate(1 - i, 0, x))),
            )
            for i in range(2)
        )
    )
    assert res == add(G.s(0, k), G.homotopy(1, G.s(0, x)))
    assert res == times(
        -(g**3) / (36 * pi**2), bracket(b, lambda i: b(i, 1), lambda i: c(i, 1))
    )
    print("unadjusted translation commutator", len(res), res[b(0), b(1, 1), c(2, 1)])
    for i in (0, 1):
        assert G.T(i, G.Q(1, x)) == G.Q(1, G.T(i, x))
        assert G.T(i, G.s(1, x)) != G.s(1, G.T(i, x))
    print("after conjugation both charge commutators zero")
    return x


def check_unit(G):
    # The contraction of all the coloured terms is essential in the next tests.
    n = changed = 0
    for X, Y in ((b, b), (c, b), (c, c)):
        for p, q, m, j in ((1, 0, 0, 1), (1, 1, 1, 0), (1, 0, 1, 2), (2, 1, 1, 0)):
            x = paired(lambda i: X(i, p, q), lambda i: Y(i, m, j))
            if x:
                changed += check_U(G, x)
                n += 1
    x = paired(lambda i: c(i, 2, 1), lambda i: c(i, 2))
    assert any(spin(apply(G.raw, x), t) != apply(G.raw, spin(x, t)) for t in (-1, 1))
    changed += check_U(G, x)
    print(
        "rotation and translation checks",
        n + 1,
        "invariant inputs with",
        changed,
        "changed terms",
    )


def test_konishi():
    D = doublets()[0]
    G = Covariant(theories(D.C, D.t, {}, g)[0])
    x = add(*(word(gamma(i), beta(i)) for i in range(4)))
    assert not G.s(0, x)
    assert G.inverse(x) == x
    y = G.s(1, x)
    assert G.Q(1, x) == y and len(y) == 4
    # The jet sorter places 01 before 10. Reordering the odd pair gives -1.
    for i in range(4):
        assert -4 * y[c(i, 0, 1), c(i, 1)] == (
            sp.I * sp.sqrt(2) * g**2 / (8 * pi**2) * (4 if i == 3 else 1)
        )
    print("Konishi evaluation, trace factors 1,1,1,4", -4 * y[c(3, 0, 1), c(3, 1)])


def test_abelian(long):
    G = Jets(doublets()[0])
    t = G.translate
    # A central U(1) generator at index 3. Its field equation couples to matter.
    x = word(c(3, 0, 1))
    y = word(c(3, 1))
    assert deriv(0, x) == deriv(1, y)
    assert not G.s(0, x) and not G.s(0, y)
    curv = add(H(0, x), times(-1, H(1, y)))
    assert curv == word(b(3))
    curl = add(t(0, 0, x), times(-1, t(0, 1, y)))
    assert curl == G.s(0, curv)
    assert curl == add(
        *(
            times(-2 * sp.sqrt(2) * g * (1 if i < 2 else -1), word(gamma(i), beta(i)))
            for i in range(4)
        )
    )
    print("central curl", len(curl), "matter terms", curl[beta(0), gamma(0)])
    # Use the independent quartic coupling z as well as the cubic and gauge couplings.
    if not long:
        return
    C = Covariant(G.ordinary)
    x = add(*(word(gamma(i, 0, 1), beta(i, 2, 1)) for i in range(4)))
    assert any(v.has(sp.Symbol("z")) for v in C.s(0, x).values())
    print("oppositely charged doublets, quartic coupling, tree changes", check_U(C, x))


def check_two(G):
    x = paired(lambda i: c(i, 3), lambda i: b(i, 0, 2))
    a = G.inverse(x)
    assert Counter(map(len, a)) == {2: 3, 3: 30}
    assert not G.s(2, x)
    highest = G.s(2, a)
    hol = theories(G.ordinary.C, {}, {}, g)[1]
    assert highest == apply(lambda w: physical_row(hol, 2, w), a)
    row = c(1, 0, 3), c(1, 4)
    terms = []
    for p, q, r, m, j in [
        ((0, 0), (0, 1), (2, 0), -16, -1),
        ((0, 0), (1, 0), (1, 1), -2, -1),
        ((0, 0), (1, 1), (1, 0), 3, 1),
        ((0, 0), (2, 0), (0, 1), -1, 1),
        ((0, 1), (1, 0), (1, 0), 10, 0),
    ]:
        z = bracket(lambda i: b(i, *p), lambda i: b(i, *q), lambda i: c(i, *r))
        terms.append(times(g * m / 10, z))
        assert G.s(2, z).get(row, 0) == j * g**3 / (69120 * pi**4)
    assert a == add(x, *terms)
    assert highest[row] == g**4 / (34560 * pi**4)
    print(
        "two loops on two input letters",
        len(highest),
        "coefficients in both engines",
        highest[row],
        flush=True,
    )
    assert not G.Q(3, x)
    return highest


def main(long=False):
    if not __debug__:
        raise SystemExit("Enable assertions")
    G = Covariant(su2(g))
    x = test_generator(G)
    check_unit(Covariant(su2()))
    radial.run(8)
    test_konishi()
    test_abelian(long)
    highest = check_two(G)
    if long:
        u = G.U(highest)
        assert Counter(map(len, u)) == {2: 18, 3: 111, 4: 42}
        assert G.inverse(u) == highest
        assert output(u) == Path(__file__).with_name("two.json").read_text()
        print(
            "all two-loop terms by number of outputs",
            sorted(Counter(map(len, u)).items()),
        )
        print("all degrees of the two-loop charge on the lower jet", len(G.Q(2, x)))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    main(parser.parse_args().full)
