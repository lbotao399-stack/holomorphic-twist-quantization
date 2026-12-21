"""Leading coupling degree of the ordinary BMHV projection, in physical letters.

C[A,B,D]=C^A_{BD}, t[A,I,J]=(t_A)^I_J. Pass g separately. Wbar uses actual
monomial coefficients, without an extra factorial. An input is an ordered tuple
of (species, component, plus-dot-plus derivatives, plus-dot-minus derivatives).
Species c, b, gamma, beta mean the Paper I ghost, completed curvature, barred
scalar and completed matter fermion, respectively. Outputs are jet coefficients
with the loop denominator included. No cyclic or finite-rank identities imposed.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
from math import comb
import sys
import sympy as sp

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "stage68"))
from words import ordinary, sign
from period import kernel

I, pi, sqrt2 = sp.I, sp.pi, sp.sqrt(2)


def matrix_product(L, R):
    rows = defaultdict(list)
    for (i, j), a in R.items():
        rows[i].append((j, a))
    ans = defaultdict(int)
    for (i, j), a in L.items():
        for k, b in rows[j]:
            ans[i, k] += a * b
    return {(i, j): v for (i, j), v in ans.items() if v}


def record(ans, word, weight):
    odd = [x for x in word if x[0] in ("beta", "c")]
    if len(set(odd)) == len(odd):
        ans[tuple(sorted(word))] += sign(odd) * weight


def clean(ans):
    return {k: x for k, v in ans.items() if (x := sp.cancel(v))}


class Ordinary:
    def __init__(self, C, t, Wbar, g):
        self.C, self.t, self.Wbar, self.g = C, t, Wbar, g
        lie = set()
        self.ad = defaultdict(dict)
        self.rep = defaultdict(dict)
        for (x, a, y), v in C.items():
            lie.update((x, a, y))
            self.ad[a][x, y] = v
        for (a, x, y), v in t.items():
            lie.add(a)
            self.rep[a][x, y] = v
        self.identity = {(a, a): 1 for a in lie}
        self.classical = lru_cache(1024)(self.classical)
        self.rotation = lru_cache(1024)(self.rotation)
        self.matter = lru_cache(1024)(self.matter)
        self.ordered = lru_cache(2048)(self.ordered)
        self.symbol = lru_cache(512)(self.symbol)

    def classical(self, kind, a):
        # Actual completed letters, leaving every product in its original order.
        out = []
        for (x, b, c), v in self.C.items():
            if kind == "c" and x == a:
                out.append(((("c", b), ("c", c)), sp.Rational(1, 2) * self.g * v))
            if kind == "b" and b == a:
                out.append(((("c", c), ("b", x)), self.g * v))
        for (x, i, j), v in self.t.items():
            if kind == "b" and x == a:
                out.append(((("gamma", i), ("beta", j)), -2 * sqrt2 * self.g * v))
            if kind == "gamma" and j == a:
                out.append(((("c", x), ("gamma", i)), I * self.g * v))
            if kind == "beta" and i == a:
                out.append(((("c", x), ("beta", j)), -I * self.g * v))
        if kind == "beta":
            for fields, v in self.Wbar.items():
                for j, i in enumerate(fields):
                    if i == a:
                        out.append(
                            (
                                tuple(
                                    ("gamma", k) for k in fields[:j] + fields[j + 1 :]
                                ),
                                -I * sqrt2 * v,
                            )
                        )
        return tuple(out)

    def tree(self, word):
        def jets(row, p, q):
            if not row:
                if not (p or q):
                    yield (), 1
                return
            if len(row) == 1:
                yield (row[0] + (p, q),), 1
                return
            for a in range(p + 1):
                for k in range(q + 1):
                    for rest, w in jets(row[1:], p - a, q - k):
                        yield (row[0] + (a, k),) + rest, comb(p, a) * comb(q, k) * w

        ans = defaultdict(int)
        perm = 1
        for j, (x, a, p, q) in enumerate(word):
            for row, v in self.classical(x, a):
                for term, w in jets(row, p, q):
                    record(ans, word[:j] + term + word[j + 1 :], perm * v * w)
            if x in ("beta", "c"):
                perm = -perm
        return clean(ans)

    def rotation(self, seq):
        # Read f slots starting from an external ghost.
        if not seq:
            return self.identity
        return matrix_product(self.ad[seq[-1]], self.rotation(seq[:-1]))

    def matter(self, seq):
        # The product t_{a_0} ... t_{a_m} in this order.
        if len(seq) == 1:
            return self.rep[seq[0]]
        return matrix_product(self.rep[seq[0]], self.matter(seq[1:]))

    def ordered(self, slots):
        # Raw Fourier coefficients of Stages 62-67 for this tagged order.
        seq = tuple(i for _, i in slots)
        special = [j for j, (x, i) in enumerate(slots) if x != "b"]
        n = len(seq) - 1
        ans = defaultdict(int)
        if not special:
            for (D, C), v in self.rotation(seq).items():
                ans[("c", C), ("b", D)] += 2**n * v
            for (J, K), v in self.matter(seq).items():
                ans[("gamma", J), ("beta", K)] -= 2 * sqrt2 * (2 * I) ** n * v
        elif len(special) == 1:
            j = special[0]
            name, A = slots[j]
            for (U, C), v in self.rotation(seq[:j]).items():
                if name == "gamma":
                    for (K, J), w in self.matter(seq[:j:-1] + (U,)).items():
                        if J == A:
                            ans[("c", C), ("gamma", K)] += (
                                v * w * 2**n * I * (-I) ** (n - j)
                            )
                elif name == "beta":
                    for (J, K), w in self.matter((U,) + seq[j + 1 :]).items():
                        if J == A:
                            ans[("c", C), ("beta", K)] -= (
                                v * w * 2**n * I ** (n - j + 1)
                            )
                else:
                    assert name == "c"
                    # Both orientations occur. Count each unordered pair once.
                    for (V, D), w in self.rotation(seq[:j:-1]).items():
                        ans[("c", C), ("c", D)] += (
                            2 ** (n - 1)
                            * (-1) ** (n - j)
                            * v
                            * w
                            * self.C.get((A, U, V), 0)
                        )
        elif len(special) == 2:
            j, k = special
            if (slots[j][0], slots[k][0]) == ("beta", "gamma"):
                factor = (
                    (-sp.Rational(1, 2)) ** n
                    * (-4) ** j
                    * I
                    * sqrt2
                    * (-4 * I) ** (k - j - 1)
                    * 4 ** (n - k)
                )
                for (U, C), v in self.rotation(seq[:j]).items():
                    for (V, D), w in self.rotation(seq[:k:-1]).items():
                        mat = self.matter((U,) + seq[j + 1 : k] + (V,))
                        ans[("c", C), ("c", D)] += (
                            factor * v * w * mat.get((seq[j], seq[k]), 0)
                        )
        return tuple((pair, x) for pair, x in ans.items() if x)

    def symbol(self, word):
        n = len(word) - 1
        if n < 1:
            raise ValueError("The loop index must be positive")
        if any(kind not in ("c", "b", "beta", "gamma") for kind, *_ in word):
            raise ValueError("Unknown letter")
        if sum(x[0] in ("gamma", "c") for x in word) > 1:
            return {}
        ans = defaultdict(int)
        matter = [x[0] for x in word if x[0] != "b"]
        gauge = len(matter) <= 1 or sorted(matter) == ["beta", "gamma"]
        for order in permutations(range(n + 1)) if gauge else ():
            rows = self.ordered(tuple(word[j][:2] for j in order))
            if not rows:
                continue
            perm = sign([j for j in order if word[j][0] in ("c", "beta")])
            moment = kernel(
                word[order[0]][2:], (tuple(word[j][2:] for j in order[1:]),), 1
            )
            for (a, b), v in rows:
                for (p, q), w in moment:
                    record(ans, (a + p, b + q), perm * v * w * self.g ** (n + 1))
        if self.Wbar and all(x[0] in ("b", "beta") for x in word):
            for out, v in ordinary(word, self.C, self.t, self.Wbar).items():
                ans[out] += self.g**n * v
        # The extra 2n derivatives are still Fourier momenta up to here.
        return clean({w: v / (-16 * pi**2) ** n for w, v in ans.items()})

    def act(self, n, word):
        """s_n at total interaction degree n+1 including untouched spectators."""
        if n < 0:
            raise ValueError("Negative loop order")
        if not n:
            return self.tree(word)
        ans = defaultdict(int)
        for sites in combinations(range(len(word)), n + 1):
            rest = tuple(i for i in range(len(word)) if i not in sites)
            perm = sign([i for i in sites + rest if word[i][0] in ("c", "beta")])
            tail = tuple(word[i] for i in rest)
            for out, v in self.symbol(tuple(word[i] for i in sites)).items():
                record(ans, out + tail, perm * v)
        return clean(ans)
