"""Jets in the exact doublet coordinates, filtered by the ideal of doublets."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import combinations
from math import factorial, comb
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "stage50"))
import jets as J  # noqa: E402
import fans  # noqa: E402
import pages  # noqa: E402

# In an expanded polynomial U,B are even, V,T are their odd s_0-images.
# Original jet tuples always carry the names of Stage 50.
PAIRS = {"U": "V", "B": "T"}
INVERSE = {v: k for k, v in PAIRS.items()}
IDEAL = set(PAIRS) | set(INVERSE)
ODD = {"H", "n", "V", "T"}


def filtration(m):
    return sum(x in IDEAL for x, _, _ in m)


def keep(poly, degree):
    return {m: w for m, w in poly.items() if filtration(m) <= degree}


def put(out, m, w):
    if not w:
        return
    odd = [v for v in m if v[0] in ODD]
    if len(odd) != len(set(odd)):
        return
    if sum(x > y for x, y in combinations(odd, 2)) % 2:
        w = -w
    out[tuple(sorted(m))] += w


def multiply(a, b, degree):
    out = defaultdict(int)
    b0 = [(m, w, filtration(m)) for m, w in b.items()]
    for u, c in a.items():
        n = degree - filtration(u)
        for m, w, d in b0:
            if d <= n:
                put(out, u + m, c * w)
    return {m: w for m, w in out.items() if w}


def substitute(a, rule, degree):
    out = defaultdict(int)
    for m, w in a.items():
        prod = {(): w}
        for v in m:
            prod = multiply(prod, rule(v, degree), degree)
            if not prod:
                break
        for u, k in prod.items():
            out[u] += k
    return {m: w for m, w in out.items() if w}


def symmetric(i, j, vec):
    items = []
    if i:
        items.append(pages.scale(Q(i, i + j), J.prolong(vec[0], i - 1, j)))
    if j:
        items.append(pages.scale(Q(j, i + j), J.prolong(vec[1], i, j - 1)))
    return J.add(*items)


curl = J.add(J.d(0, J.b[1]), J.neg(J.d(1, J.b[0])))
Hvec = [J.neg(J.c[1]), J.c[0]]


@cache
def physical(v):
    """Unrestricted expression of a single expanded coordinate."""
    x, i, j = v
    if x == "U":
        return J.letter("h", i, j)
    if x == "B":
        assert i + j
        return symmetric(i, j, J.b)
    if x in INVERSE:
        return J.s(physical((INVERSE[x], i, j)))
    if x == "H":
        assert i + j
        return symmetric(i, j, Hvec)
    if x == "F":
        return J.prolong(curl, i, j)
    assert x == "n" and i + j == 0
    return J.n


def restore(poly):
    return J.add(
        *(
            pages.scale(w, pages.prod(*(physical(v) for v in m)))
            for m, w in poly.items()
        )
    )


@cache
def divergence(i, j, degree):
    if degree < 1:
        return {}
    ans = J.letter("V", i, j)
    # div c = V - c^i partial_i h. The h consumes a power of the ideal.
    for a in range(i + 1):
        for b in range(j + 1):
            for k in range(2):
                h = J.letter("U", i - a + int(k == 0), j - b + int(k == 1))
                c = expand(("c" + str(k + 1), a, b), degree - 1)
                ans = J.add(
                    ans, pages.scale(-comb(i, a) * comb(j, b), multiply(h, c, degree))
                )
    return ans


@cache
def expand(v, degree):
    """Physical coordinate as a polynomial modulo I^(degree+1)."""
    x, i, j = v
    if x == "h":
        return J.letter("U", i, j) if degree else {}
    if x == "c1":
        a = J.letter("H", i, j + 1)
        if i:
            a = J.add(a, pages.scale(Q(i, i + j + 1), divergence(i - 1, j, degree)))
        return a
    if x == "c2":
        a = J.neg(J.letter("H", i + 1, j))
        if j:
            a = J.add(a, pages.scale(Q(j, i + j + 1), divergence(i, j - 1, degree)))
        return a
    if x == "b1":
        B = J.letter("B", i + 1, j) if degree else {}
        return (
            J.add(B, pages.scale(Q(-j, i + j + 1), J.letter("F", i, j - 1))) if j else B
        )
    if x == "b2":
        B = J.letter("B", i, j + 1) if degree else {}
        return (
            J.add(B, pages.scale(Q(i, i + j + 1), J.letter("F", i - 1, j))) if i else B
        )
    assert x == "n"
    if not i + j:
        return J.n
    t = J.letter("T", i, j) if degree else {}
    image = physical(("T", i, j))
    rest = J.add(image, J.neg(J.letter("n", i, j)))
    assert all(u[0] != "n" or sum(u[1:]) < i + j for m in rest for u in m)
    return J.add(t, J.neg(substitute(rest, expand, degree)))


@cache
def variation(v, degree):
    x, i, j = v
    if x in INVERSE:
        return {}
    if x in PAIRS:
        return J.letter(PAIRS[x], i, j)
    return substitute(J.s(physical(v)), expand, degree)


def derivation(poly, rule, degree):
    out = defaultdict(int)
    for m, w in poly.items():
        f = filtration(m)
        if f > degree:
            continue
        for i, x in enumerate(m):
            for u, c in rule(x, degree - f + int(x[0] in IDEAL)).items():
                put(out, m[:i] + u + m[i + 1 :], w * c)
            if x[0] in ODD:
                w = -w
    return {m: w for m, w in out.items() if w}


def s(poly, degree):
    return derivation(poly, variation, degree)


def contract(poly, degree):
    def one(v, k):
        x, i, j = v
        return J.letter(INVERSE[x], i, j) if x in INVERSE else {}

    a = {m: w for m, w in poly.items() if filtration(m) == degree}
    return pages.scale(Q(1, degree), derivation(a, one, degree))


def source(k, degree):
    """Every term of O_k through h-jet multiplicity degree."""
    extra = J.add(J.neg(J.times(J.d(0, J.h), J.b[1])), J.times(J.d(1, J.h), J.b[0]))
    ans = []
    for r in range(min(k, degree) + 1):
        p = pages.prod(J.c[0], J.c[1], J.n, *([curl] * (k - r)), *([extra] * r))
        for i in range(degree + 1 - r):
            ans.append(pages.scale(Q(comb(k, r) * (-2 * k) ** i, factorial(i)), p))
            p = J.times(p, J.h)
    return J.add(*ans)


@lru_cache(maxsize=2048)
def op1(v):
    return pages.pull(fans.linear(1, physical(v)))


@lru_cache(maxsize=8192)
def op2(v, w):
    # Remove the two single-slot actions in the product rule.
    cross = pages.pull(fans.linear(1, J.times(physical(v), physical(w))))
    if w[0] not in IDEAL:
        cross = J.add(cross, J.neg(J.times(op1(v), {(w,): 1})))
    if v[0] not in IDEAL:
        cross = J.add(
            cross, pages.scale(1 if v[0] in ODD else -1, J.times({(v,): 1}, op1(w)))
        )
    return cross


def projected(poly):
    """pi s_1 on an expanded polynomial, using order at most two."""
    out = defaultdict(int)
    for m, w in poly.items():
        deg = filtration(m)
        for num in (1, 2):
            if deg > num:
                continue
            for chosen in combinations(range(len(m)), num):
                vs = tuple(m[j] for j in chosen)
                if filtration(vs) != deg:
                    continue
                rest = tuple(j for j in range(len(m)) if j not in chosen)
                tail = tuple(m[j] for j in rest)
                sign = fans.koszul(chosen + rest, [v[0] in ODD for v in m])
                for t, v in (op1(*vs) if num == 1 else op2(*vs)).items():
                    put(out, t + tail, w * sign * v)
    return {m: w for m, w in out.items() if w}


def tests():
    checked = 0
    for order in range(4):
        for i in range(order + 1):
            for x in ("H", "F", "n", "U", "V", "B", "T"):
                if (x == "n" and order) or (x in ("H", "B", "T") and not order):
                    continue
                v = x, i, order - i
                p = physical(v)
                assert substitute(p, expand, 2) == {(v,): 1}, v
                assert not s(variation(v, 2), 2), v
                assert projected({(v,): 1}) == pages.pull(fans.linear(1, p)), v
                checked += 1
    print("coordinate inverses and s_0 square modulo I^3", checked, flush=True)
    for k in range(4):
        assert source(k, 1) == pages.lift(k)
        a = source(k, 2)
        assert substitute(a, expand, 0) == pages.pull(a)
        assert projected(substitute(a, expand, 2)) == pages.pull(fans.linear(1, a))
    print("projected product checks", 4, flush=True)


if __name__ == "__main__":
    tests()
