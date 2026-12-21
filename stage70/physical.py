"""Independent species, divided powers, Ward signs and null wave tests."""

from fractions import Fraction as F
from itertools import product
from math import factorial as fac

from source import act, tensors


def scalar(i, x=0, y=0):
    return ("gamma", i, x, y)


def psi(i, x=0, y=0):
    return ("beta", i, x, y)


def det(m):
    return m[0] * m[3] - m[1] * m[2]


def mass_pair():
    assert det((1, 0, 0, 0)) == det((0, 0, 0, -1)) == 0
    P2 = -det((1, 0, 0, -1))
    # Weyl waves use the first and second column directions, respectively.
    assert P2 == det((1, 0, 0, 1)) == 1
    bar = {(0, 0): F(1, 2)}
    for n in range(1, 13):
        y = {(0,) * (n + 3): F(1, fac(n + 3))}
        word = (scalar(0),) * n + (psi(0),)
        val = F((-1) ** (n - 1) * n * P2 ** (n - 1), fac(n) * fac(n + 1))
        powers = (n - 1, 0, 0, 0, 0, 0, 0)
        for op in (True, False):
            active = ((), 0, 0) if op else ((0,), 0, None)
            assert act(n, word, y, bar, charge=op) == {
                ((), *active, (), 0, powers): val
            }
        # Shorter W has a lone plus fermion. Its differentiated coefficient is zero.
        y = {(0,) * (n + 2): F(1, fac(n + 2))}
        assert not act(n, word, y, bar, charge=True)
        print(n, "loops: two-wave T, Q/(-i sqrt(2)) in loop units", val)


def brute(W, Wbar, I, J, h, charge):
    z = {}
    for K in range(3):
        for L in range(3) if charge else [None]:
            for line in product(range(3), repeat=h):
                for w, c in W.items():
                    for b, t in Wbar.items():
                        parts = []
                        value = c * t * F(1, fac(h))
                        for fields, take in [
                            (w, I + line + (K,) + ((L,) if charge else ())),
                            (b, (J,) + line),
                        ]:
                            left = list(fields)
                            for x in take:
                                if x not in left:
                                    value = 0
                                    break
                                value *= left.count(x)
                                left.remove(x)
                            parts.append(tuple(left))
                        if value:
                            key = (parts[0], K, L, parts[1])
                            z[key] = z.get(key, 0) + value
    return {k: v for k, v in z.items() if v}


def flavours():
    W = {
        (0, 0, 1, 1, 2, 2): F(-1, 4),
        (1, 1, 1, 2, 2, 2, 2): F(2, 3),
        (0, 0, 0, 1, 2): 1,
        (0, 0, 1, 1, 1, 2, 2, 2): F(1, 12),
    }
    B = {(0, 0, 1, 2, 2): F(1, 4), (0, 1, 1, 1, 2): F(-1, 6), (1, 2, 2): 7}
    count = hits = 0
    for m, h, J, op in product(range(1, 4), range(1, 5), range(3), (True, False)):
        for I in product(range(3), repeat=m):
            expected = brute(W, B, I, J, h, op)
            actual = {}
            for a, K, L, b, c in tensors(W, B, I, J, h, op):
                key = (a, K, L, b)
                actual[key] = actual.get(key, 0) + c
            assert expected == {k: v for k, v in actual.items() if v}
            count += 1
            hits += len(expected)
    print(
        "Ordered flavour wires vs multiplicities, cases / nonzero coefficients:",
        count,
        hits,
    )
    word = (psi(0), scalar(1, 1), psi(2, 0, 1), scalar(0), scalar(1))
    count = 0
    for n, op in product(range(1, 6), (False, True)):
        out = act(n, word, W, B, charge=op)
        assert out
        # The even scalar can move through an odd spectator at no cost.
        assert act(n, (word[1], word[0], *word[2:]), W, B, charge=op) != {}
        flipped = act(n, (word[2], word[1], word[0], *word[3:]), W, B, charge=op)

        def canon(table):
            result = {}
            for (tail, *key), v in table.items():
                assert len([x for x in tail if x[0] == "beta"]) == 1
                k = (tuple(sorted(tail)), *key)
                result[k] = result.get(k, 0) + v
            return result

        assert canon(out) == {k: -v for k, v in canon(flipped).items()}
        assert canon(out) == canon(
            act(n, (word[1], word[0], *word[2:]), W, B, charge=op)
        )
        count += len(out)
        if not op:
            # On a field-only word Q_free acts only on the unbarred scalar factors.
            varied = {}
            for (tail, fields, K, L, bar, d, poly), v in out.items():
                for i, l in enumerate(fields):
                    key = (tail, fields[:i] + fields[i + 1 :], K, l, bar, d, poly)
                    varied[key] = varied.get(key, 0) + v
            assert {k: v for k, v in varied.items() if v} == act(
                n, word, W, B, charge=True
            )
    print("T and charge, odd exchange and spectator entries through five loops:", count)


if __name__ == "__main__":
    mass_pair()
    flavours()
