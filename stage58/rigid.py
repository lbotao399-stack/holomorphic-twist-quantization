"""Test the rigid Ward term using only the unmarked finite source difference."""

from collections import Counter, defaultdict
from itertools import permutations
import sympy as sp
from wilson import X, Y, A, I as actions, V, simple, tensor_rows, rows
from chain import get, predicted, difference, dot, wedge, d, I, rt, L, R


def rigid_change(n):
    # The old gaugino is slot C or D. It precedes all the even vector slots.
    result = defaultdict(int)
    for (fs, s, region, word), value in difference(predicted(n)).items():
        assert fs == "L" + "V" * (n - 1) and not s
        for old, new in [("C", "D"), ("D", "C")]:
            # Assign each external vector label in order AFTER the transformation.
            mapping = "CDEF"[:n]
            name = old + new + mapping[2:]
            # Unmarked rows are already polarized in every order.
            translate = str.maketrans(mapping + mapping.lower(), name + name.lower())
            fields = dict(zip("CDEF", (L, R, *A)))
            subst = {
                v: w for c, pair in zip(name, (L, *A)) for v, w in zip(pair, fields[c])
            }
            # Odd derivation on L V, delta V=-2 L. Put output C before D.
            sign = 1 if old == "C" else -1
            result[region.translate(translate), word.translate(translate)] += (
                2 * sign * value.xreplace(subst)
            )
    return simple(result)


def reference(n):
    out = {}
    for seq in permutations("CDEF"[:n]):
        # Moving the two odd slots into order cancels the sign of the spin tensor.
        out["".join(seq), "".join(seq[::-1])] = (
            -2 * I * rt * wedge(L, R) * sp.prod(dot(d, a) for a in A[: n - 2])
        )
    return simple(out)


def test(data, n):
    graph = simple(
        {
            (region, word): v
            for (fs, s, region, word), v in data.items()
            if fs[:2] == "LL" and not s
        }
    )
    shift = rigid_change(n)
    ref = reference(n)
    actual = simple(
        {k: graph.get(k, 0) - shift.get(k, 0) for k in graph.keys() | shift.keys()}
    )
    assert actual == ref, (
        n,
        next(
            (
                (k, actual.get(k), ref.get(k))
                for k in actual.keys() | ref.keys()
                if actual.get(k) != ref.get(k)
            ),
            None,
        ),
    )
    assert shift and graph != ref and any(w != w.upper() for _, w in graph)
    print(
        "degree",
        n,
        "LL rows",
        len(graph),
        "change",
        len(shift),
        "covariant",
        len(ref),
        "residual",
        0,
        flush=True,
    )


def fourth(n, stats):
    assert n == 4
    # s=(supersymmetry) cubic with two spinors and a gaugino, plus Y2.
    # Scalar seagulls vanish for two plus polarisations.
    root = V.source("phib:P", "Psi:P")["O"]
    v = actions.blocks()
    for i in range(3):
        for j in range(3 - i):
            seq = (
                [v["sg_P"]] * i
                + [v["Y2_P"]]
                + [v["Pg_P"]] * j
                + [v["DeltaS3"]]
                + [v["Pg_P"]] * (2 - i - j)
            )
            for ordered in (seq, seq[::-1]):
                stats["sequences"] += 1
                fields = ("L", "L", "V", "V")
                for (src, ck, sig, h), value in tensor_rows(
                    root, fields, ordered, stats
                ).items():
                    assert "D[" not in src
                    yield fields, tuple(t.name for t in ordered), src, ck, sig, h, value


def ends(n):
    # One connection in a source exponential. Varying this spectator is also
    # present on the classical varied input, with opposite sign in the map.
    low = get("marked", n - 1)
    expected = {}
    for (fs, _, reg, w), v in low.items():
        expected[fs + "V", "X", reg, w + "E"] = -dot(X, A[0]) * v
        expected[fs + "V", "Y", reg, "E" + w] = dot(Y, A[0]) * v
    out = {k: v for k, v in get("marked", n).items() if k[1]}
    assert out == simple(expected)
    print("source segments, both orders and all external fields", len(out))


if __name__ == "__main__":
    for n in (2, 3):
        test(get("marked", n), n)
    ends(3)
    counts = Counter()
    test(rows(4, counts, method=fourth), 4)
    print("four-field restricted skeletons", dict(sorted(counts.items())))
