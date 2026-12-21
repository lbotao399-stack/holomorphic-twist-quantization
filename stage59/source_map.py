"""Test the physical commutator without using any Ward graph as a fitting input.

Keep the two input positions and both interior positions as distinct jet
labels. Only the two-site translation acts on the selected occurrences.
"""

from collections import Counter
from functools import cache
from itertools import combinations, product
import sympy as sp

I = sp.I
r = sp.sqrt(2)
matter = range(4)
gauge = range(1, 4)
odd = {"P", "N"}


class Poly(dict):
    def put(self, w, c):
        if not c:
            return
        fermions = [f for f in w if f[0] in odd]
        if len(set(fermions)) < len(fermions):
            return
        if sum(x > y for x, y in combinations(fermions, 2)) % 2:
            c = -c
        key = tuple(sorted(w))
        v = sp.expand(self.get(key, 0) + c)
        if v:
            self[key] = v
        else:
            self.pop(key, None)

    def __add__(self, p):
        if not p:
            return self
        z = Poly(self)
        for w, c in p.items():
            z.put(w, c)
        return z

    __radd__ = __add__

    def __mul__(self, p):
        z = Poly()
        if not isinstance(p, Poly):
            if p:
                for w, c in self.items():
                    z.put(w, c * p)
            return z
        for w, c in self.items():
            for v, d in p.items():
                z.put(w + v, c * d)
        return z

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, q):
        return self + (-q)


def letter(*args):
    return Poly({(args,): sp.S.One})


def total(rows):
    return sum(rows, Poly())


# Gauge generators acting on 1+3, with the invariant Euclidean metric.
rho = {
    (a, i, j): int(sp.LeviCivita(a, i, j))
    for a, i, j in product(gauge, repeat=3)
    if len({a, i, j}) == 3
}


@cache
def column(a, m, t):
    return total(
        letter("P", j, t) * v for (b, i, j), v in rho.items() if b == a and i == m
    )


@cache
def row(a, m, t):
    return total(
        letter("G", i, t) * v for (b, i, j), v in rho.items() if b == a and j == m
    )


class Test:
    def __init__(self, W, Wb):
        self.potential = {"H": W, "G": Wb}

    @cache
    def partial(self, k, t, *indices):
        out = Poly()
        for inputs, z in self.potential[k].items():
            xs = list(inputs)
            for i in indices:
                z = z * xs.count(i)
                if not z:
                    break
                xs.remove(i)
            if z:
                out.put(tuple((k, i, t) for i in xs), z)
        return out

    @cache
    def U(self, i, m, t):
        return total(self.partial("H", t, i, m, j) * letter("P", j, t) for j in matter)

    @cache
    def V(self, i, m, t):
        aux = total(
            self.partial("H", t, i, m, j) * (-self.partial("G", t, j)) for j in matter
        )
        return aux + total(
            self.partial("H", t, i, m, j, k) * letter("P", j, t) * letter("N", k, t)
            for j, k in product(matter, repeat=2)
        )

    def B(self, i, m, t):
        return self.partial("G", t, i, m)

    @cache
    def image(self, k, i, t):
        if k == "P":
            return self.partial("G", t, i) * (-I * r)
        if k == "H":
            return letter("N", i, t) * (-I * r)
        if k == "f":
            return total(row(i, j, t) * letter("P", j, t) * r for j in matter)
        return Poly()

    def Q(self, p):
        out = Poly()
        for w, c in p.items():
            for j, f in enumerate(w):
                for v, d in self.image(*f).items():
                    out.put(w[:j] + v + w[j + 1 :], c * d)
                if f[0] in odd:
                    c = -c
        return out

    @cache
    def elementary(self, i, s, k, j, t):
        if s == t:
            x = y = s
            vol = sp.Rational(1, 2)
        else:
            assert {s, t} == {"a", "b"}
            x, y = ("1", "2") if s == "a" else ("2", "1")
            vol = 1
        if k == "P":
            return total(self.U(i, m, x) * self.B(j, m, y) * vol for m in matter)
        return total(self.U(i, m, x) * column(j, m, y) * I * vol for m in matter)

    def T(self, p):
        out = Poly()
        for w, c in p.items():
            for h, (field, i, s) in enumerate(w):
                if field != "G":
                    continue
                for l, (k, j, t) in enumerate(w):
                    if k not in ("P", "f"):
                        continue
                    # Remove the even scalar and leave the parity of slot l in place.
                    prefix = tuple(f for m, f in enumerate(w) if m != h and m < l)
                    suffix = tuple(f for m, f in enumerate(w) if m != h and m > l)
                    for v, d in self.elementary(i, s, k, j, t).items():
                        out.put(prefix + v + suffix, c * d)
        return out

    @cache
    def action(self, a, t):
        # The local lambda_- term from the separately computed bulk graph.
        return total(
            self.U(i, m, t) * self.B(j, m, t) * (r * v / 2)
            for (b, i, j), v in rho.items()
            if b == a
            for m in matter
        )

    def graph(self, x, i, y, j):
        if (x, y) == ("G", "G"):
            return Poly()
        if (x, y) == ("G", "P"):
            return total(
                self.V(i, m, "1") * self.B(j, m, "2") * (-I * r) for m in matter
            )
        if (x, y) == ("P", "P"):
            return total(
                (
                    self.B(i, h, "a") * self.U(h, m, "1") * self.B(j, m, "2")
                    - self.B(i, h, "1") * self.U(h, m, "2") * self.B(j, m, "b")
                )
                * (-I * r)
                for h, m in product(matter, repeat=2)
            )
        if (x, y) == ("G", "f"):
            a = total(self.V(i, m, "1") * column(j, m, "2") * r for m in matter)
            b = total(
                self.U(i, m, "1")
                * self.B(m, l, "2")
                * (row(j, l, "b") - row(j, l, "2"))
                * r
                for m, l in product(matter, repeat=2)
            )
            return a + b
        if (x, y) == ("P", "f"):
            return total(
                (
                    self.B(i, h, "a") * self.U(h, m, "1") * column(j, m, "2")
                    - self.B(i, h, "1") * self.U(h, m, "2") * column(j, m, "b")
                )
                * r
                for h, m in product(matter, repeat=2)
            )
        assert (x, y) == ("f", "f")
        return total(
            (
                column(i, h, "a") * self.U(h, m, "1") * column(j, m, "2")
                - column(i, h, "1") * self.U(h, m, "2") * column(j, m, "b")
            )
            * (I * r)
            for h, m in product(matter, repeat=2)
        )

    def check(self):
        counts = Counter()
        families = {"G": matter, "P": matter, "f": gauge}
        for x, xs in families.items():
            for i in xs:
                assert not self.Q(self.image(x, i, "a")), (x, i)
        for x, y in (
            ("G", "G"),
            ("G", "P"),
            ("P", "P"),
            ("G", "f"),
            ("P", "f"),
            ("f", "f"),
        ):
            for i, j in product(families[x], families[y]):
                a, b = letter(x, i, "a"), letter(y, j, "b")
                graph = self.graph(x, i, y, j)
                ct = Poly()
                if x == "f":
                    ct += self.action(i, "a") * b
                if y == "f":
                    ct += a * self.action(j, "b") * (-1 if x in odd else 1)
                expected = self.T(self.Q(a * b)) - self.Q(self.T(a * b))
                assert not graph + ct - expected, (
                    x,
                    i,
                    y,
                    j,
                    list((graph + ct - expected).items())[:2],
                )
                counts["checked"] += 1
                counts["nonzero graph"] += bool(graph)
                counts["graph monomials"] += len(graph)
                counts["without bulk fails"] += bool(graph - expected)
        return counts


if __name__ == "__main__":
    cubic = {(0, 0, 0): 2, **{(0, i, i): 3 for i in gauge}}
    eft = {
        **cubic,
        (0,): 5,
        (0, 0): 7,
        **{(i, i): 11 for i in gauge},
        **{(0, 0, i, i): 13 for i in gauge},
        **{(0, 0, 0, i, i): 17 for i in gauge},
    }
    for name, W, Wb in [
        ("cubic", cubic, cubic),
        ("independent quintic", cubic, eft),
        ("both quintic", eft, eft),
    ]:
        counts = Test(W, Wb).check()
        print(name, dict(counts), flush=True)
        assert counts["without bulk fails"] and counts["nonzero graph"]
