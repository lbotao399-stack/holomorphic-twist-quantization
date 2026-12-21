"""Assemble the ordinary BMHV rule in physical letters without Hessian chains."""

from collections import defaultdict
from itertools import product, permutations, combinations
from pathlib import Path
from math import prod
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage42/eft"))
from charge import Charge, physical_scale
from check_charge import b, beta, c
from period import kernel

I = sp.I
sqrt2 = sp.sqrt(2)


def fill(sites, boxes):
    # Each remaining occurrence of gamma is one distinguishable box.
    # Process the input labels once, inserting each label at every location.
    if not sites:
        yield boxes
        return
    i = sites[0]
    for j, seq in enumerate(boxes):
        for k in range(len(seq) + 1):
            yield from fill(
                sites[1:], boxes[:j] + (seq[:k] + (i,) + seq[k:],) + boxes[j + 1 :]
            )


def transport(leg, seq, word, C, t):
    if not seq:
        yield leg, 1
        return
    kind, i = leg
    field, j = word[seq[0]][:2]
    if kind == "gamma":
        for (a, l, m), v in t.items():
            if i != m:
                continue
            if field == "b" and a == j:
                for tip, x in transport(("gamma", l), seq[1:], word, C, t):
                    yield tip, -2 * I * v * x
            if field == "beta" and l == j:
                for tip, x in transport(("c", a), seq[1:], word, C, t):
                    yield tip, -v * x / sqrt2
    elif field == "b":
        for (u, a, v), val in C.items():
            if a == j and u == i:
                for tip, x in transport(("c", v), seq[1:], word, C, t):
                    yield tip, -2 * val * x


def sign(w):
    return (-1) ** sum(i > j for i, j in combinations(w, 2))


def ordinary(word, C, t, W):
    out = defaultdict(int)
    for z, (field, index, *jet) in enumerate(word):
        if field != "beta":
            continue
        rest = tuple(i for i in range(len(word)) if i != z)
        for fields, y in W.items():
            for v, species in enumerate(fields):
                if species != index:
                    continue
                legs = fields[:v] + fields[v + 1 :]
                for seqs in fill(rest, ((),) * len(legs)):
                    active = [i for i, row in enumerate(seqs) if row]
                    free = [("gamma", legs[i]) for i, row in enumerate(seqs) if not row]
                    odd = [z] + [i for row in seqs for i in row if word[i][0] == "beta"]
                    weight = -I * sqrt2 * y * sign(odd)
                    jets = tuple(tuple(word[j][2:] for j in seqs[i]) for i in active)
                    rows = [
                        list(transport(("gamma", legs[i]), seqs[i], word, C, t))
                        for i in active
                    ]
                    for tips in product(*rows):
                        q = weight * prod(x for _, x in tips)
                        letters = free + [x for x, _ in tips]
                        for powers, m in kernel(tuple(jet), jets, len(free)):
                            final = [
                                x + p for x, p in zip(letters, powers, strict=True)
                            ]
                            ghosts = [x for x in final if x[0] == "c"]
                            if len(set(ghosts)) == len(ghosts):
                                out[tuple(sorted(final))] += sign(ghosts) * q * m
    return {w: sp.expand(x) for w, x in out.items() if sp.expand(x)}


def verify(word, C, t, W, tag):
    n = len(word) - 1
    got = ordinary(word, C, t, W)
    y = {(a, i, j): I * v for (a, i, j), v in t.items()}
    full = Charge(C, y, W).act(n, word)
    gauge = Charge(C, y, {}).act(n, word)
    # Two Fourier derivatives per loop multiply the jet coefficients by -1.
    expected = {}
    for w in set(full) | set(gauge):
        val = sp.expand(
            (full.get(w, 0) - gauge.get(w, 0))
            * physical_scale(word)
            / physical_scale(w)
            * (-sp.Rational(1, 2)) ** n
        )
        if val:
            expected[w] = val
    assert got == expected and got, (tag, len(got), len(expected))
    print(tag, n, "loops", len(got), "output monomials")
    return got


if __name__ == "__main__":
    C = {
        (i, j, k): (j - i) * (k - i) * (k - j) // 2
        for i, j, k in permutations(range(3))
    }
    t = {(i, j, k): I * C[j, i, k] for i, j, k in C}
    W = {(i, i, j, j): 1 for i, j in product(range(3), repeat=2)}
    for word in (
        (beta(0), b(2)),
        (beta(0, 1), beta(2), b(0)),
        (beta(0, 1), beta(0), beta(2), b(0)),
    ):
        verify(word, C, t, W, "Adjoint quartic")
    T = {(0, i, i): v for i, v in enumerate((1, 2, -1, -2, 0)) if v}
    for n in (3, 4):
        word = (beta(0, 1), beta(1, 0, 1), beta(2, 2 if n == 4 else 0), beta(3))
        if n == 4:
            word += (beta(4),)
        vals = verify(word, {}, T, {tuple(range(n + 1)): 1}, "Abelian")
        if n == 3:
            print(
                "Quartic Fourier coefficient", vals[(c(0, 0, 1), c(0, 0, 3), c(0, 4))]
            )
        else:
            print(
                "Quintic Fourier coefficient",
                vals[(c(0, 0, 1), c(0, 0, 2), c(0, 1, 2), c(0, 6))],
            )
