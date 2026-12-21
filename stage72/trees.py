"""Exact colour reductions for the connected two-site trees of Stage 38."""

from collections import Counter, defaultdict
from itertools import permutations
from functools import cache


def commutator(left, right):
    out = Counter()
    for u, a in left.items():
        for v, b in right.items():
            out[u + v] += a * b
            out[v + u] -= a * b
    return {w: a for w, a in out.items() if a}


@cache
def expand(colour):
    """Root at A and expand in the free tensor algebra, with no matrix size."""
    vertices = list(colour[0] + colour[1])
    assert all(len(t) == len(set(t)) for t in vertices)
    counts = Counter(x for t in vertices for x in t)
    leaves = {x for x, n in counts.items() if n == 1}
    assert leaves in (set("ABCD"), set("ABCDE"), set("ABCDEG"), set("ABCDEGH"))
    assert all(n <= 2 for n in counts.values())

    def visit(x):
        adjacent = [t for t in vertices if x in t]
        if not adjacent:
            assert x in leaves and x != "A"
            return {x: 1}
        (t,) = adjacent
        vertices.remove(t)
        pos = t.index(x)
        children = t[pos + 1 :] + t[:pos]
        if len(children) == 1:
            return visit(children[0])
        assert len(children) == 2
        return commutator(visit(children[0]), visit(children[1]))

    result = visit("A")
    assert not vertices
    assert all(set(w) == leaves - {"A"} and len(w) == len(leaves) - 1 for w in result)
    return result


def reduce_colours(rows):
    """Retain *every* word, including those with B internal, in all equalities."""
    out = defaultdict(int)
    for colour, polynomial in rows.items():
        for word, coefficient in expand(colour).items():
            out[word] += coefficient * polynomial
    return dict(out)


def chain(p, q, m):
    return ((("A", p, "u"), ("B", q, "v"), (m, "u", "v")), ())


def restriction():
    """Restriction to a root su(2), after extracting the common F_012 cubed."""
    from sympy import Matrix, LeviCivita

    rows = []
    for row in ("00012", "00102", "00120", "01002", "01020", "01200"):
        a, b, x, y, z = map(int, row)
        rows.append(
            [
                sum(
                    LeviCivita(a, p, j) * LeviCivita(b, q, k) * LeviCivita(m, j, k)
                    for j in range(3)
                    for k in range(3)
                )
                for p, q, m in permutations((x, y, z))
            ]
        )
    assert Matrix(rows).det() == 2


def check():
    restriction()
    for p, q, m in permutations("CDE"):
        expansion = expand(chain(p, q, m))
        assert {w: k for w, k in expansion.items() if w.endswith("B")} == {
            p + m + q + "B": 1
        }
    for x, y in permutations("CD"):
        expansion = expand(((("A", x, "u"), ("u", "B", y)), ()))
        assert {w: k for w, k in expansion.items() if w.endswith("B")} == {
            x + y + "B": -1
        }


if __name__ == "__main__":
    check()
    print("Six colour chains and both four-leg tensors verified.")
