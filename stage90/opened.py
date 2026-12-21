"""Ordinary cut on the projected background, fixed root order.

Use input labels c b g f 0 1 as in stage88 and Hessian outputs c b g f
D Y Z as in stage89. Momentum symbols are plus-derivative eigenvalues.
"""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys

import sympy as s
from moments90 import integral, simplex, reduced, q

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage89"))
from critical import Chain, critical, vertices  # noqa: E402
from table import signed, leading  # noqa: E402
from matrices import mu, names, t  # noqa: E402
from chains import external  # noqa: E402


def endpoint(split):
    G = Chain(int(split), vertices=vertices())
    for key in ("lines", "left", "right"):
        # Do not alter the cached family.
        setattr(
            G,
            key,
            {
                k: A.subs(t, int(split)).applyfunc(s.expand)
                for k, A in getattr(G, key).items()
            },
        )
    return G


@lru_cache(2)
def rows(split=False):
    graph = endpoint(split)
    out = defaultdict(dict)
    counts = []
    for n, (number, ends) in enumerate(
        critical(graph, threshold=-2, marks={"K": 1, "P": 0}), 1
    ):
        assert not ends or set(ends.values()) == {-2}
        active = 0
        for i, j, tags, w in sorted(ends):
            value = graph.calc(tags, w)[i, j]
            if not value:
                continue
            assert s.Poly(value, *mu[2:]).total_degree() <= n - 2
            v = signed(leading(value, n - 2), j, w, tags)
            if not v:
                continue
            assert set(w) <= set("cbgfDYZ")
            assert not v.has(*(x for k in range(n) for x in external(k)[2:]))
            out[names[i] + names[j], w][tags.index("K")] = v
            active += 1
        counts.append((number, len(ends), active))
    assert counts == (
        [(13, 0, 0), (53, 60, 60)]
        if split
        else [(19, 0, 0), (102, 176, 176), (218, 290, 90), (128, 120, 0)]
    ), counts
    return dict(out)


@lru_cache(None)
def shifts(n):
    out = [(s.S.Zero, s.S.Zero)]
    for i in range(n):
        out.append(tuple(a + b for a, b in zip(out[-1], external(i)[:2])))
    return tuple(out)


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def alternating(row):
    # In a triangle det(q-s_i,q-s_k) is the oriented area coordinate
    # opposite the two indicated shifts. Its reference value is at q=s_j.
    if set(row) != {0, 1, 2}:
        return None
    st = shifts(2)
    denom = det(st[1], st[2])
    c = s.cancel(row[0].xreplace(dict(zip(q, st[0]))) / denom)
    if c.free_symbols:
        return None
    for j in range(3):
        x, y = [tuple(u - v for u, v in zip(q, st[(j + i) % 3])) for i in (1, 2)]
        if s.expand(row[j] - c * det(x, y)):
            return None
    return c


def skew(row):
    """Coefficients M[j,k] of m*(x-s_kx)-l*(y-s_ky)."""
    M = s.zeros(4)
    x, y, z, w = mu
    st = shifts(3)
    for j, val in row.items():
        a = val.diff(w)
        tail = [-a.diff(external(i)[0]) for i in range(3)] + [0]
        M[j, 0] = a.diff(x) - tail[0]
        for k in range(3):
            M[j, k + 1] = tail[k] - tail[k + 1]
        h = sum(M[j, k] * (w * (x - u) - z * (y - v)) for k, (u, v) in enumerate(st))
        if s.expand(val - h):
            return None
    if M + M.T != s.zeros(4):
        return None
    return M


def direct(row, J, n):
    total = s.S.Zero
    for j, val in row.items():
        F = val * J
        if n == 3:
            F = F.diff(mu[3], mu[0]) - F.diff(mu[2], mu[1])
        total += integral(F, shifts(n), j)
    return s.expand(total)


def response(pair, w, J=1, split=False):
    """One open colour tensor. No loop denominator or colour inserted."""
    row = rows(split).get((pair, w))
    if not row:
        return s.S.Zero
    J = s.sympify(J)
    n = len(w)
    st = shifts(n)
    if n == 2:
        c = alternating(row)
        if c is not None:
            return s.expand(c * det(st[1], st[2]) * simplex(J, st))
    elif n == 3:
        M = skew(row)
        if M is not None:
            return s.expand(
                sum(
                    v * reduced(J, st, j, k) for (j, k), v in M.todok().items() if j < k
                )
            )
    return direct(row, J, n)


def jet(pair, left, right, split=False):
    """Emit the Hessian order and value for an actual pair of ordered jets."""
    for inp, w in rows(split):
        if inp != pair:
            continue
        end = shifts(len(w))[-1]
        J = s.prod(q[d] for d in left) * s.prod(end[d] - q[d] for d in right)
        val = response(pair, w, J, split)
        if val:
            yield w, val
