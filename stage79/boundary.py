"""The two maps into 2 J_L - gh = 0 in Stage 42 word coordinates.

C and rho include g and ig. A strength w is represented by -c_(1,0)/2
or -c_(0,1)/2. Return the coefficient with (32 pi^2)^(-1) removed.
"""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage43"))
from derivative import JetCharge, odd  # noqa: E402
from charge import add, tidy  # noqa: E402


def c(i, p=0, q=0):
    return "c", i, p, q


def gamma(i, p=0, q=0):
    return "gamma", i, p, q


def beta(i):
    return "beta", i, 0, 0


def fundamental(x):
    tag, _, p, q = x
    return (tag == "gamma" and p == q == 0) or (tag == "c" and p + q == 1)


def norm(x):
    a = defaultdict(int)
    for w, v in x.items():
        add(a, w, v)
    return tidy(a)


def product(*factors):
    out = {(): 1}
    for f in factors:
        z = defaultdict(int)
        for w, x in out.items():
            for v, y in f.items():
                add(z, w + v, x * y)
        out = tidy(z)
    return out


def dgamma(i, x):
    out = defaultdict(int)
    for word, v in x.items():
        for k, slot in enumerate(word):
            if slot == gamma(i):
                add(out, word[:k] + word[k + 1 :], v)
    return tidy(out)


def trace(rho, u):
    """Replace beta^i gamma_j by the ordered trace term, beta at left."""
    out = defaultdict(int)
    for (a, i, k), x in rho.items():
        if i not in u:
            continue
        for (b, h2, j), y in rho.items():
            if h2 != k:
                continue
            for w, z in dgamma(j, u[i]).items():
                coeff = -F(1, 2) * x * y * z
                add(out, (c(a, 1), c(b, 0, 1)) + w, coeff)
                add(out, (c(b, 1), c(a, 0, 1)) + w, coeff)
    return tidy(out)


def variation(P, u):
    out = defaultdict(int)
    for i, f in u.items():
        for w, v in product(f, dgamma(i, P)).items():
            add(out, w, -v)
    return tidy(out)


def primitive(u):
    out = defaultdict(int)
    for i, f in u.items():
        for word, v in f.items():
            assert all(map(fundamental, word))
            add(out, (beta(i),) + word, v)
    return tidy(out)


class Boundary:
    def __init__(self, C, rho, P):
        self.rho = rho
        self.P = norm(P)
        assert all(
            all(map(fundamental, w)) and not sum(map(odd, w)) % 2 for w in self.P
        )
        self.gauge = JetCharge(C, rho, {})
        assert not self.gauge.linear(0, self.P), "Potential is not invariant"
        self.full = JetCharge(C, rho, self.P)

    def matter(self, u, verify=0):
        x = primitive(u)
        assert not self.gauge.linear(0, x), "Matter coefficient is not equivariant"
        tree, loop = variation(self.P, u), trace(self.rho, u)
        if verify:
            for n in range(verify + 1):
                expected = (tree, loop)[n] if n < 2 else {}
                actual = self.full.linear(n, x)
                assert expected == actual, (n, expected, actual)
        return tree, loop

    def derivative(self, G, verify=0):
        # Exactly one extra derivative, no differentiated beta.
        for w in G:
            assert sum(p + q - (t == "c") for t, _, p, q in w) == 1
            assert all(t == "gamma" or (t == "c" and p + q) for t, _, p, q in w)
        tree = self.gauge.linear(0, G)
        assert all(all(map(fundamental, w)) for w in tree), "Not invariant"
        if verify:
            assert self.full.linear(0, G) == tree
            for n in range(1, verify + 1):
                assert not self.full.linear(n, G)
        return tree
