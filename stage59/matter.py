"""All placements on the mixed pure-matter cells and the curvature pair."""

from collections import Counter, defaultdict
from itertools import permutations
import sympy as sp
from identity import dP, dK, K, P, p, z, simplex
from curvature import rings
from wz import X, Y


def sign(v):
    return (-1) ** sum(i > j for n, i in enumerate(v) for j in v[n + 1 :])


def canonical(data):
    out = defaultdict(int)
    seen = Counter()
    for (part, ck, sig, h), v in data.items():
        n, lines, slots = sig
        assert h == 1 and n in (3, 4)
        zero = (0,) * (n - 1)
        full = (1,) * (n - 1)
        forward = slots[0][2] == -1
        roots = (("X", "1", -1, zero), ("Y", "1", 1, full))
        assert slots == (
            roots if forward else (("X", "1", 1, full), ("Y", "1", -1, zero))
        )
        nodes = [tuple(sk * j for j in a) for sk, a in lines]
        assert nodes[0] == zero and nodes[-1] == full
        path = []
        for a, b in zip(nodes, nodes[1:]):
            inc = tuple(d - c for c, d in zip(a, b))
            assert set(inc) <= {0, 1} and sum(inc) == 1
            path.append(inc.index(1))
        if not forward:
            path.reverse()
            v = v.xreplace(dict(zip(K, [a - b for a, b in zip(P, K)])))
        key = part, tuple(path), ck
        seen[key] += 1
        if seen[key] == 2:
            assert sp.expand(out[key] - v) == 0
        out[key] += v
    assert all(k == 2 for k in seen.values())
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v)}


def expected(x, fields):
    if len(fields) == 2:
        ck = ((("Y", "A", "C", "x0"), ("r", "P", "B", "x0", "D")), ())
        return {("E", (0, 1), ck): sp.sqrt(2)}
    if len(fields) == 4:
        return {}
    ans = {}
    if x == "f":
        for i, j, k in permutations(range(3)):
            ck = (
                (
                    ("Y", "CDE"[j], "x0", "x1"),
                    ("r", "P", "A", "x0", "CDE"[i]),
                    ("r", "P", "B", "x1", "CDE"[k]),
                ),
                (),
            )
            ans["E", (i, j, k), ck] = -sign((i, j, k)) * sp.sqrt(2) * dP
    elif x == X:
        for j, k in ((0, 2), (2, 0)):
            ck = (
                (
                    ("Y", "A", "D", "x0"),
                    ("Yb", "CDE"[j], "x0", "x1"),
                    ("r", "P", "B", "CDE"[k], "x1"),
                ),
                (),
            )
            ds = 2 + sp.I * (dK - dP)
            ans["DS", (1, j, k), ck] = sp.sqrt(2) * ds
            ans["E", (1, j, k), ck] = sp.sqrt(2) * (
                -ds - sp.I * sum(a * b for a, b in zip(z, p[k]))
            )
    else:
        assert x == Y
        for j, k in ((0, 1), (1, 0)):
            ck = (
                (
                    ("Y", "CDE"[j], "x0", "x1"),
                    ("Yb", "A", "E", "x0"),
                    ("r", "P", "B", "x1", "CDE"[k]),
                ),
                (),
            )
            ds = -2 - sp.I * (dK - dP)
            ans["DS", (2, j, k), ck] = sp.sqrt(2) * sign((j, k)) * ds
            ans["E", (2, j, k), ck] = sp.sqrt(2) * sign((j, k)) * (sp.I * dP - ds)
    return {k: sp.expand(v) for k, v in ans.items()}


def check(x, fields):
    c = Counter()
    d = rings(x, "f", fields, c)
    print(x, "f", fields, dict(sorted(c.items())), len(d), flush=True)
    val = canonical(d)
    ref = expected(x, fields)
    assert val.keys() == ref.keys(), set(val) ^ set(ref)
    for key, v in sorted(val.items()):
        assert sp.expand(v - ref[key]) == 0, (key, v, ref[key])
        print(key, v)
    print("orientation pairs", len(val))


def check_faces():
    # Integral of d/dt3 equals the value at t3=t2 minus that at t3=0.
    count = 0
    for i in range(10):
        for j in range(10 - i):
            for k in range(10 - i - j):
                lhs = k * simplex((i, j, k - 1)) if k else 0
                rhs = simplex((i, j + k)) - (0 if k else simplex((i, j)))
                assert lhs == rhs
                count += 1
    print("last coordinate flux, moments through degree 9", count)


if __name__ == "__main__":
    for x, fields in [
        (X, ("FP", "LP")),
        (X, ("SbP", "LP", "SbP")),
        (Y, ("LP", "LP", "SbP")),
        ("f", ("LP",) * 3),
        (X, ("SbP", "LP", "LP", "LP")),
        (Y, ("LP",) * 4),
    ]:
        check(x, fields)
    check_faces()
