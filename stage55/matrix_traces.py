"""Fundamental matrix traces, all powers of N, using completeness on each line."""

from collections import Counter
from functools import cache
from itertools import product


def rotate(word, i):
    return word[i + 1 :] + word[:i]


def canonical(words):
    return tuple(
        sorted(min(w[i:] + w[:i] for i in range(len(w))) if w else () for w in words)
    )


@cache
def contract(words, traceless):
    # Empty traces are exactly N. Only the two free output matrices and a
    # marker (unclosed fundamental indices) survive at the end.
    internal = sorted({u for w in words for u in w} - {"C", "D", "@"})
    if not internal:
        if traceless and any(w in [("C",), ("D",)] for w in words):
            return {}
        n = words.count(())
        return {(n, tuple(w for w in words if w)): 1}
    x = internal[0]
    (i, a), (j, b) = [
        (i, a) for i, w in enumerate(words) for a, z in enumerate(w) if z == x
    ]
    rest = tuple(w for k, w in enumerate(words) if k not in (i, j))
    if i == j:
        u, v = words[i][a + 1 : b], words[i][b + 1 :] + words[i][:a]
        main, sub = (u, v), (u + v,)
    else:
        u, v = rotate(words[i], a), rotate(words[j], b)
        main, sub = (u + v,), (u, v)
    ans = Counter(contract(canonical(rest + main), traceless))
    if traceless:
        for (n, w), v in contract(canonical(rest + sub), traceless).items():
            ans[n - 1, w] -= v
    return {k: v for k, v in ans.items() if v}


def traces(f):
    if f[0] == "r":
        _, _, g, x, y = f
        f = ("F", x, g, y)
    tag, x, y, z = f
    assert tag in ("F", "Y", "Yb")
    return [(1, (x, y, z)), (-1 if tag == "F" else 1, (x, z, y))]


@cache
def matrix(net, traceless=False):
    factors, ds = net
    terms = Counter()
    for choice in product(*(traces(f) for f in factors)):
        sign = 1
        words = [("@", "A", "B"), *ds]
        for v, w in choice:
            sign *= v
            words.append(w)
        for k, v in contract(canonical(words), traceless).items():
            terms[k] += sign * v
    return {k: v for k, v in terms.items() if v}


def leading(net):
    terms = matrix(net)
    return tuple(terms.get((1, (("@", u, v),)), 0) for u, v in [("C", "D"), ("D", "C")])


if __name__ == "__main__":
    from colour import relations

    for traceless in (False, True):
        rows = 0
        for rel in relations():
            terms = Counter()
            for coeff, pair in rel:
                for k, v in matrix((pair, ()), traceless).items():
                    terms[k] += coeff * v
            assert not any(terms.values()), (rel, terms)
            rows += 1
        print("sl" if traceless else "gl", rows, "all trace structures zero")
