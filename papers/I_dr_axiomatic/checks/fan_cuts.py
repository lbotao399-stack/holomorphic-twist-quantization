"""Finite independent checks of the fixed-prescription calculation in Section 12.
No new propagator or change of insertion is used. Run with Python 3.
"""

from fractions import Fraction
from math import comb, factorial, prod
from collections import defaultdict
from pathlib import Path
from itertools import permutations
import json


def jets():
    # Twice the canonical dimension, twice the left spin weight, twice right spin, field ghost number.
    raw = {
        "V+": (2, 1, 1, 0),
        "V-": (2, -1, 1, 0),
        "lambda+": (3, 1, 0, 0),
        "lambda-": (3, -1, 0, 0),
        "blambda": (3, 0, 1, 0),
        "D": (4, 0, 0, 0),
        "c": (0, 0, 0, 1),
        "cp": (4, 0, 0, -1),
        "phi": (2, 0, 0, 0),
        "bphi": (2, 0, 0, 0),
        "psi+": (3, 1, 0, 0),
        "psi-": (3, -1, 0, 0),
        "bpsi": (3, 0, 1, 0),
        "F": (4, 0, 0, 0),
        "bF": (4, 0, 0, 0),
    }
    for name, (dim, left, right, ghost) in list(raw.items()):
        raw[name + "*"] = (8 - dim, -left, right, -1 - ghost)
    by_weight = defaultdict(dict)
    possible = []
    for name, (dim, left, right, ghost) in raw.items():
        gap2 = dim - left + 2 * ghost - right
        w = dim - 2 * left + 3 * ghost
        assert gap2 >= 0 and w >= 0
        if gap2 == 0:
            possible.append(name)
        by_weight[w][name] = left + right - ghost
    assert possible == ["V+"]
    assert all(
        dim - left + 2 * gh - right >= 2
        for name, (dim, left, right, gh) in raw.items()
        if name != "V+"
    )
    assert [max(by_weight[w].values()) for w in range(4)] == [2, 3, 2, 1]
    allowed = {
        w: sorted(name for name, v in by_weight[w].items() if v >= 4 - w)
        for w in range(4)
    }
    assert allowed == {
        0: [],
        1: ["V-*"],
        2: ["blambda*", "bpsi*", "c*"],
        3: ["blambda", "bphi*", "bpsi", "phi*"],
    }
    assert all(max(by_weight[w].values()) < 6 - w for w in range(4))
    print(
        "Fields and antifields:",
        len(raw),
        "zero gap:",
        possible,
        "two-input primitives:",
        allowed,
    )


def bubble():
    # The external hat derivative in the cubic Yukawa term contracts with the hat propagator.
    # l = shifted loop variable, T = (l-xp)_+^a (l+(1-x)p)_+^b.
    # All terms containing a loop plus index vanish by tensor reduction.
    tests = 0
    for a in range(11):
        for b in range(11 - a):
            # Coefficient of hat p^2 times the test monomial / ((4 pi)^2 eps).
            coeff = -((-1) ** a) * sum(
                (-1) ** j * comb(b, j) * Fraction(1, a + j + 2) for j in range(b + 1)
            )
            assert coeff == (-1) ** (a + 1) * Fraction(
                factorial(a + 1) * factorial(b), factorial(a + b + 2)
            )
            tests += 1
    print("Yukawa bubble pole coefficients carrying external hat p^2:", tests)


def trees():
    # Unordered trivalent trees from FeynArts CreateTopologies[0,(n+1)->2].
    # A canonical tree is rooted at the first labelled output. A vertex is on
    # the output path exactly when its descendants contain the other output.
    for n in range(1, 4):
        source = Path(__file__).with_name("fan_trees") / f"trees{n}.json"
        found = set()
        paths = set()
        hist = defaultdict(int)
        for edges in json.loads(source.read_text()):
            neighbors = defaultdict(set)
            for i, j in edges:
                neighbors[i].add(j)
                neighbors[j].add(i)
            assert len(edges) == 2 * n + 3 and len(neighbors) == len(edges) + 1
            assert all(len(neighbors[i]) == (1 if i <= n + 3 else 3) for i in neighbors)

            def encode(vertex, parent):
                children = neighbors[vertex] - {parent}
                if not children:
                    return str(vertex), ([] if vertex == n + 3 else None)
                (a, left), (b, right) = sorted(encode(i, vertex) for i in children)
                assert left is None or right is None
                word = (
                    None
                    if left is None and right is None
                    else [b] + left
                    if left is not None
                    else [a] + right
                )
                return f"({a},{b})", word

            tree, word = encode(next(iter(neighbors[n + 2])), n + 2)
            assert tree not in found
            found.add(tree)
            hist[len(word)] += 1
            if len(word) == n + 1:
                paths.add(tuple(map(int, word)))
        assert len(found) == prod(range(1, 2 * n + 2, 2))
        assert paths == set(permutations(range(1, n + 2)))
        print(
            f"Loop {n}: {len(found)} labelled trees, {len(paths)} output paths, counts by length {dict(hist)}"
        )


if __name__ == "__main__":
    jets()
    bubble()
    trees()
