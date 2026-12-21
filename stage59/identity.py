"""Compare unmarked finite transport, marked Ward graphs and the physical source map."""

from collections import Counter, defaultdict
from itertools import product
import sympy as sp

from wz import X, Y, rows
from unmarked import difference, F

z = sp.symbols("z0 z1")
K = sp.symbols("K0 K1")
p = tuple(tuple(sp.Symbol(f"p{j}{i}") for i in range(2)) for j in range(3))
P = tuple(sum(m[i] for m in p) for i in range(2))
dP = sum(a * b for a, b in zip(z, P))
dK = sum(a * b for a, b in zip(z, K))
Q = sp.I * sp.sqrt(2)


def canonical(data):
    out = defaultdict(int)
    seen = Counter()
    for (ck, sig), v in data.items():
        n, lines, slots = sig
        assert n in (3, 4)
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
        path = tuple(path)
        if n == 3:
            assert path == (0, 1)
            assert ck == ((("Y", "A", "C", "x0"), ("Yb", "B", "D", "x0")), ())
        else:
            assert path in ((0, 1, 2), (2, 1, 0))
            assert ck == (
                (
                    ("Y", "D", "x0", "x1"),
                    ("Yb", "A", "CDE"[path[0]], "x0"),
                    ("Yb", "B", "CDE"[path[2]], "x1"),
                ),
                (),
            )
        key = path, ck
        seen[key] += 1
        if seen[key] == 2:
            assert sp.expand(out[key] - v) == 0
        out[key] += v
    assert all(k == 2 for k in seen.values())
    return {k: sp.expand(v) for k, v in out.items()}


def verify(x, y, fields):
    count = Counter()
    marked = rows(x, y, fields, count)
    assert all(h == 1 for _, _, h in marked)
    raw = {(ck, sig): v for (ck, sig, h), v in marked.items()}
    print("marked", x, y, fields, dict(sorted(count.items())), len(raw), flush=True)
    if not raw:
        assert fields in (("SbP",) * 3, ("LP", "LP", "SbP", "SbP"))
        return
    assert fields in (("FP", "SbP"), ("SbP", "LP", "SbP"))
    count = Counter()
    fy = difference(F, y, fields, count) if x == Y else {}
    xf = difference(x, F, fields, count)
    print("unmarked", dict(sorted(count.items())), len(fy), len(xf))
    assert raw.keys() == xf.keys()
    if x == Y:
        assert fy.keys() == xf.keys()
    for key, v in raw.items():
        target = -Q * (fy[key] - xf[key] if x == Y else xf[key])
        assert sp.expand(v - target) == 0
    for name, d, expected in [
        ("marked", raw, -Q if x == X else sp.sqrt(2) * dP),
        ("F second", xf, 1 if x == X else -2 - sp.I * dK),
        ("F first", fy, -2 + sp.I * (dP - dK)),
    ]:
        can = canonical(d)
        if name == "F first" and x == X:
            assert not can
            continue
        assert len(can) == (1 if x == X else 2)
        for key, v in sorted(can.items()):
            assert sp.expand(v - expected) == 0
            print(name, key, v)


def simplex(m):
    # integral over 1 > t0 > ... > t_{n-1} > 0
    return sp.prod(sp.Rational(1, sum(m[j:]) + len(m) - j) for j in range(len(m)))


def faces():
    # The total t derivative integrates to the top face minus the bottom face.
    # The monomials below are test functions, not coefficients with momentum factorials.
    t = sp.symbols("t0:3")
    slopes = sp.symbols("l0:3")
    total = sum(slopes)
    for j in range(2):
        assert sum(sp.diff(t[j] - t[j + 1], s) for s in t) == 0
    assert sum(sp.diff(t[j] * slopes[j], t[j]) for j in range(3)) == total
    checked = 0
    for m in product(range(10), repeat=3):
        if sum(m) > 9:
            continue
        lhs = sum(
            n * simplex((*m[:j], n - 1, *m[j + 1 :])) for j, n in enumerate(m) if n
        )
        rhs = simplex(m[1:]) - (simplex(m[:-1]) if not m[-1] else 0)
        assert lhs == rhs
        checked += 1
    print("divergence monomials through degree 9", checked)
    assert [simplex(m) for m in [(0, 0), (1, 0), (0, 1), (0, 0, 0)]] == [
        sp.Rational(1, n) for n in (2, 3, 6, 6)
    ]
    print(
        "one derivative on psi at first input, after stripping i sqrt(2) and tensors",
        -simplex((0, 0, 0)),
    )


if __name__ == "__main__":
    for x, y, fields in [
        (X, Y, ("FP", "SbP")),
        (X, Y, ("SbP",) * 3),
        (Y, Y, ("SbP", "LP", "SbP")),
        (X, Y, ("LP", "LP", "SbP", "SbP")),
    ]:
        verify(x, y, fields)
    faces()
