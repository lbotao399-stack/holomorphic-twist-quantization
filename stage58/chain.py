"""Independent open Majorana chain, evaluated without the cycle code."""

from itertools import permutations
from math import prod
from collections import defaultdict
import json
from pathlib import Path
import sympy as sp
from wilson import V, X, Y, lb, A, p, times, simple

d = tuple(x - y for x, y in zip(X, Y))
eps = V.CV.EPS_UP
C = V.CV.C4
L, R = lb
M, N, _ = A
I = sp.I
rt = sp.sqrt(2)


def wedge(x, y):
    return x[0] * y[1] - x[1] * y[0]


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1]


def get(part, n):
    records = json.loads(Path(__file__).with_name("rings.json").read_text())
    variables = {str(x): x for a in (*p, *lb, *A, times, X, Y) for x in a}
    return {
        tuple(k): sp.sympify(val, locals=variables)
        for *k, val in records[part][str(n)]["combined"]
    }


def slash(y):
    return sum(
        (g * q for g, q in zip(V.CV.GAMMA, V.INVERSE * sp.Matrix(y))), sp.zeros(4)
    )


def gauge(v):
    m = sp.zeros(4)
    m[2:, :2] = (C * slash((*v, 0, 0)))[2:, :2]
    return m


k = (0, 0, -I * d[1], I * d[0])
P = -I * slash(k) * C.inv()
H = -I * V.CV.G5 * C.inv()
insert = sp.Matrix([0, 0, -L[1], L[0]])
row = sp.Matrix([[1, 0, 0, 0]])


def test_blocks():
    sel = sp.diag(0, 1, 0, 0)
    assert row * P == sp.zeros(1, 4)
    assert (
        sp.expand(
            2
            * I
            * ((V.INVERSE * sp.Matrix(k)).T * (V.INVERSE * sp.Matrix([*M, 0, 0])))[0]
            - dot(d, M)
        )
        == 0
    )
    assert (-gauge(M).T * P + dot(d, M) * sel).applyfunc(sp.expand) == sp.zeros(4)
    assert (P * gauge(M) - dot(d, M) * sel).applyfunc(sp.expand) == sp.zeros(4)
    end = row * H * (-gauge(M).T) * H
    assert sp.expand((end * insert)[0] + I * wedge(M, L)) == 0
    assert (
        sp.expand((end * gauge(N) * P * insert)[0] - I * wedge(N, M) * dot(d, L)) == 0
    )
    assert row * H * gauge(M) == sp.zeros(1, 4)
    assert (end * gauge(N) * P * gauge(M).T).applyfunc(sp.expand) == sp.zeros(1, 4)
    print("scalar, ordinary, transposed and both transition contractions ok")


def coef(labels, fields, j, a):
    """j=Yukawa index, a=first transposed vertex in the scalar-to-spinor direction."""
    r = len(labels) - a
    assert 0 <= j < a < len(labels)
    before = prod(dot(d, fields[i]) for i in range(j))
    after = prod(dot(d, fields[i]) for i in range(a + 1, len(labels)))
    if a == j + 1:
        middle = wedge(fields[a], fields[j])
    else:
        middle = (
            -wedge(fields[a - 1], fields[a])
            * dot(d, fields[j])
            * prod(dot(d, fields[i]) for i in range(j + 1, a - 1))
        )
    return I * rt * (-1) ** r * before * middle * after


def predicted(n):
    table = dict(zip("CDEF", (L, *A)))
    data = {}
    for order in permutations("CDEF"[:n]):
        j = order.index("C")
        fs = [table[x] for x in order]
        for a in range(j + 1, n):
            tag = "".join(order[:a]) + "".join(order[a:]).lower()
            z = coef(order, fs, j, a)
            state = row * H
            for t in range(n - 1, j, -1):
                u = gauge(fs[t])
                state = state * (-u.T if t >= a else u) * (H if t == a else P)
            m = (state * insert)[0] * rt * prod(dot(d, v) for v in fs[:j])
            assert sp.expand(m - z) == 0, (order, a, m, z)
            data["L" + "V" * (n - 1), "", "".join(order), tag[::-1]] = sp.expand(z)
    return data


def difference(data):
    """Local difference between the chiral and covariantly paired unmarked graphs."""
    result = defaultdict(int)
    for (fs, s, region, word), v in data.items():
        result[fs, s, region, word] += v
        result[fs, s, region, word.upper()] -= (-1) ** sum(
            ch.islower() for ch in word
        ) * v
    return simple(result)


if __name__ == "__main__":
    test_blocks()
    for n in range(2, 5):
        z = predicted(n)
        got = get("unmarked", n)
        assert z == got, (
            n,
            next(
                (
                    (k, z.get(k), got.get(k))
                    for k in z.keys() | got.keys()
                    if z.get(k) != got.get(k)
                ),
                None,
            ),
        )
        diff = difference(got)
        assert diff and difference(diff) == diff
        print(
            "degree",
            n,
            "matrix products",
            len(z),
            "finite difference",
            len(diff),
            "independent momenta and polarisations",
        )
