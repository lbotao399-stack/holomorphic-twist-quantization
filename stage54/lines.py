"""Resolve Stage 42 and Stage 43 operators one graph shape and cut at a time."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache, partial
from itertools import permutations
from pathlib import Path
import sys

from cuts import spider
from network import compositions

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage43"))
from derivative import JetCharge, kernel  # noqa: E402
from charge import Charge  # noqa: E402
from check_charge import c, b, beta, gamma  # noqa: E402

weights = lru_cache(maxsize=16384)(spider)


def edges(lengths):
    yield ("t", 0)
    for i, m in enumerate(lengths, 1):
        for j in range(1, m + 1):
            for kind in ("t", "u"):
                yield (kind, i, j)


@lru_cache(maxsize=2048)
def selected(lengths, edge):
    if not lengths or any(m < 1 for m in lengths) or edge not in edges(lengths):
        raise ValueError((lengths, edge))

    def integrate(center, arms):
        if tuple(len(pairs) for h, pairs in arms) != lengths:
            return 0
        return weights(center, arms)[edge]

    def apply(center, jets, free):
        if tuple(map(len, jets)) != lengths:
            return ()
        return tuple((k, v) for k, v in kernel(center, jets, free, integrate) if v)

    return apply


def marked(factory, lengths, edge):
    """Use factory() to create a fresh Charge or JetCharge, never reuse a cached action."""
    operator = factory()
    if operator.act.cache_info().currsize:
        raise ValueError("The constructor must return a fresh operator")
    operator.kernel = selected(lengths, edge)
    operator.fan = lambda jets: operator.kernel(jets[0], (jets[1:],), 1)
    return operator


def check(label, factory, n, word, target, value):
    total = defaultdict(int)
    witness = []
    for lengths in compositions(n):
        for edge in edges(lengths):
            component = marked(factory, lengths, edge).act(n, word)
            for x, v in component.items():
                total[x] += v
            if target in component:
                witness.append((lengths, edge, component[target]))
    reference = factory().act(n, word)
    assert {w: v for w, v in total.items() if v} == reference
    if target is not None:
        assert reference[target] == value
    print(label, "loops", n, "outputs", len(reference), "target", value, flush=True)
    for shape, line, coeff in witness:
        print(shape, line, coeff)


def tests():
    rho = {(0, i, i): q for i, q in enumerate((1, 2, -1, -2, 0))}
    quartic = partial(Charge, {}, rho, {(0, 1, 2, 3): 1})
    w = (beta(0, 1), beta(1, 0, 1), beta(2), beta(3))
    check("quartic", quartic, 3, w, (c(0, 0, 1), c(0, 0, 3), c(0, 4)), Q(-1, 864))
    quintic = partial(Charge, {}, rho, {(0, 1, 2, 3, 4): 1})
    w = (beta(0, 1), beta(1, 0, 1), beta(2, 2), beta(3), beta(4))
    check(
        "quintic",
        quintic,
        4,
        w,
        (c(0, 0, 1), c(0, 0, 2), c(0, 1, 2), c(0, 6)),
        Q(1, 21600),
    )
    C = {
        (i, j, k): (j - i) * (k - i) * (k - j) // 2
        for i, j, k in permutations(range(3))
    }
    adj = {(j, i, k): -C[i, j, k] for i, j, k in C}
    density = {
        (gamma(q), gamma(q), c(i, 1), c(i, 0, 1)): 1 for i in range(3) for q in range(3)
    }
    charged = partial(JetCharge, C, adj, density)
    w = (beta(0, 1), b(0), b(1), b(2))
    check("kinetic", charged, 3, w, (c(0, 0, 1), c(1, 0, 3), gamma(1, 5)), Q(1, 2400))
    pure = partial(Charge, C, {}, {})
    for n in range(1, 4):
        word = (b(0, 1), b(1, 0, 1), b(2, 1), b(2))[: n + 1]
        target, value = next(iter(sorted(pure().act(n, word).items())))
        check("pure", pure, n, word, target, value)


if __name__ == "__main__":
    tests()
