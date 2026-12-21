"""Exact zero-momentum chiral subcomplex with finite vertices on both sides."""

from functools import lru_cache
from fractions import Fraction as Q
from math import factorial

order = 3
alpha = Q(-1, 3)  # A(F, (1-Pi) bar_F)
one = (0, 0, 0, 0, 0, 0)
# v^i z^j u^r w^s b^k hbar^l.  d u = v, d w = z.
# The last two vertices have positive loop degree.
bulk = {
    (2, 0, 0, 0, 1, 0): Q(1, 2),
    (0, 2, 0, 0, 1, 0): 2,
    (1, 2, 0, 0, 1, 0): 1,
    (0, 1, 0, 0, 1, 0): 3,
    (2, 0, 0, 0, 1, 1): 1,
    (1, 1, 0, 0, 1, 1): 1,
}


def add(*terms):
    out = {}
    for f in terms:
        for m, c in f.items():
            out[m] = out.get(m, 0) + c
    return {m: v for m, v in out.items() if v}


def scale(f, value):
    return {m: value * c for m, c in f.items() if c and value}


def times(f, g):
    out = {}
    for m, c in f.items():
        for n, d in g.items():
            if m[4] + n[4] > order or m[2] * n[2] or m[3] * n[3]:
                continue
            v = tuple(a + b for a, b in zip(m, n))
            out[v] = out.get(v, 0) + c * d * (-1) ** (m[3] * n[2])
    return add(out)


def atom(i, power=1):
    return {tuple(power if a == i else 0 for a in range(6)): Q(1)}


def diff(f, i):
    result = {}
    for m, c in f.items():
        if m[i]:
            a = list(m)
            a[i] -= 1
            result[tuple(a)] = c * m[i] * (-1) ** (i == 3 and m[2])
    return result


def d(f):
    return add(times(atom(0), diff(f, 2)), times(atom(1), diff(f, 3)))


def h(f):
    a = {m: c * Q(1, sum(m[:4])) for m, c in f.items() if sum(m[:4])}
    return add(times(atom(2), diff(a, 0)), times(atom(3), diff(a, 1)))


def s(f):
    out = d(f)
    for field, rev in ((0, 3), (1, 2)):
        term = diff(f, rev)
        out = add(
            out,
            scale(times(diff(bulk, field), term), -alpha),
            scale(times(atom(5), diff(term, field)), -alpha),
        )
    return out


def exp(f):
    out = t = {one: Q(1)}
    for i in range(1, order + 1):
        t = scale(times(t, f), Q(1, i))
        out = add(out, t)
    return out


def wick(f):
    terms = []
    for (i, j, r, t, k, loops), c in f.items():
        if i == j and not (r or t):
            terms.append({(0, 0, 0, 0, k, loops + i): factorial(i) * alpha**i * c})
    return add(*terms)


weight = exp(times(atom(5, -1), bulk))
den = wick(weight)
inv = a = {one: Q(1)}
for step in range(order):
    a = times(a, add({one: Q(1)}, scale(den, -1)))
    inv = add(inv, a)


@lru_cache(None)
def moment(m):
    return times(inv, wick(times(weight, {m: Q(1)})))


def p(f):
    return add(*(scale(moment(m), c) for m, c in f.items()))


def forward(f):
    return add(p(f), d(h(f)), h(s(f)))


def inverse(g):
    t = out = g
    for _ in range(order + 4):
        t = add(t, scale(forward(t), -1))
        if not t:
            return out
        out = add(out, t)
    raise AssertionError("geometric series did not terminate")


def homotopy(f):
    return inverse(h(forward(f)))


def check():
    assert times(den, inv) == {one: 1}
    assert p(atom(0))[(0, 0, 0, 0, 1, 0)] == -1
    assert p(atom(0, 2))[(0, 0, 0, 0, 2, 0)] == 1
    count = loops = 0
    for i in range(6):
        for j in range(6 - i):
            for r in range(2):
                for t in range(2):
                    if i + j + r + t > 5:
                        continue
                    f = {(i, j, r, t, 0, 0): Q(1)}
                    sf, hf, ff = s(f), homotopy(f), forward(f)
                    assert not s(sf) and not p(sf)
                    assert forward(sf) == d(ff)
                    assert inverse(ff) == f and forward(inverse(f)) == f
                    assert add(s(hf), homotopy(sf), p(f)) == f
                    assert not p(hf) and not homotopy(hf)
                    assert not homotopy(p(f))
                    for m in {**ff, **hf}:
                        assert m[-1] >= 0
                        loops = max(loops, m[-1])
                    count += 1
    print(
        f"chiral fibre: {count} graded inputs through b^{order}, max hbar power {loops}"
    )
    print(
        "  Wick projection / section / both inverses / homotopy / side conditions: zero"
    )
    # All degrees at one vertex, including a loop-labelled source counterterm
    for r in range(13):
        coeff = Q(1)
        for j in range(1, r + 1):
            coeff *= j * alpha
        assert (
            wick({(r, r, 0, 0, 0, 1 - r): Q(1, factorial(r))})
            == {(0, 0, 0, 0, 0, 1): alpha**r}
            and coeff == factorial(r) * alpha**r
        )
    print("  r auxiliary legs into r potential leaves, r=0..12: (-1/3)^r")


if __name__ == "__main__":
    check()
