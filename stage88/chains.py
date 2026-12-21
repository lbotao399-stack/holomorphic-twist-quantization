"""Two-sided opened propagator. Compute paths until no cut can close."""

from functools import lru_cache
from itertools import permutations, product
import sympy as s

from matrices import expand, fields, hessian, inputs, marked, mu, names, odd, r, t


def placements(n):
    for cut in range(n + 1):
        yield "P" * cut + "R" + "P" * (n - cut)
    for cut, form in permutations(range(n + 1), 2):
        yield "".join(
            "K" if j == cut else "B" if j == form else "P" for j in range(n + 1)
        )


def marks_sign(tag):
    return -1 if "B" in tag and tag.index("B") < tag.index("K") else 1


@lru_cache(None)
def external(i):
    return s.symbols(f"a{i} b{i} m{i} n{i}")


def shift(k):
    return tuple(x - sum(external(j)[a] for j in range(k)) for a, x in enumerate(mu))


class Chain:
    def __init__(self, leg, roots=None, vertices=None):
        self.lines = marked(leg)
        self.roots = inputs() if roots is None else roots
        self.vertices = (
            {j: hessian(j) for j in fields} if vertices is None else vertices
        )
        self.left = {k: expand(self.roots * A) for k, A in self.lines.items()}
        self.right = {
            k: expand(A * self.roots.T.xreplace({x: -x for x in mu}))
            for k, A in self.lines.items()
        }
        self.edge_cache = {}
        self.vertex_cache = {}
        self.path_cache = {}

    def reach(self, states=None):
        # At a vertex before the final propagator, 'end' prescribes the
        # mark bits which must already have been spent.
        if states is None:
            states = {"P": 0, "K": 1, "B": 2, "R": 3}
        full = max(states.values())
        pairs = set.union(*(set(A.todok()) for A in self.vertices.values()))
        start = {(j, v) for k, v in states.items() for i, j in self.left[k].todok()}
        end = {
            (i, full ^ v) for k, v in states.items() for i, j in self.right[k].todok()
        }
        paths = {
            ((a, st), (b, st | v))
            for a, z in pairs
            for tag, v in states.items()
            for w, b in self.lines[tag].todok()
            if z == w
            for st in range(full + 1)
            if not (st & v)
        }
        goals = {(a, k) for a, b in pairs for c, k in end if b == c}
        seen = goals.copy()
        while True:
            more = seen | {a for a, b in paths if b in seen}
            if more == seen:
                break
            seen = more
        layer = start & seen
        counts = []
        history = set()
        while layer:
            key = frozenset(layer)
            if key in history:
                raise ValueError(("recurrent support", counts, sorted(layer)))
            history.add(key)
            counts.append(len(layer))
            layer = {y for x, y in paths if x in layer and y in seen}
        return tuple(counts + [0])

    def edge(self, tag, k, last):
        key = tag, k, last
        if key not in self.edge_cache:
            source = self.right if last else self.left if k == 0 else self.lines
            self.edge_cache[key] = expand(source[tag].xreplace(dict(zip(mu, shift(k)))))
        return self.edge_cache[key]

    def vertex(self, k, letter):
        if (k, letter) not in self.vertex_cache:
            self.vertex_cache[k, letter] = self.vertices[letter].xreplace(
                dict(zip(mu + r, shift(k) + external(k)))
            )
        return self.vertex_cache[k, letter]

    def prefix(self, tags, word):
        key = tags, word
        if key not in self.path_cache:
            if not word:
                val = self.edge(tags, 0, False)
            else:
                prev = self.prefix(tags[:-1], word[:-1])
                val = (
                    expand(
                        prev
                        * self.vertex(len(word) - 1, word[-1])
                        * self.edge(tags[-1], len(word), False)
                    )
                    if prev.todok()
                    else prev
                )
            self.path_cache[key] = val
        return self.path_cache[key]

    def calc(self, tags, word):
        assert len(tags) == len(word) + 1 and word
        prev = self.prefix(tags[:-1], word[:-1])
        if not prev.todok():
            return s.zeros(self.roots.rows)
        return expand(
            prev
            * self.vertex(len(word) - 1, word[-1])
            * self.edge(tags[-1], len(word), True)
        )

    def rows(self, n, placements=placements):
        for tags in placements(n):
            for letters in product(self.vertices, repeat=n):
                word = "".join(letters)
                for (i, j), v in self.calc(tags, word).todok().items():
                    yield i, j, word, tags, v


def signs(second, word, tags):
    n = sum(k in odd for k in word)
    return marks_sign(tags) * (-1) ** (n * int(second in odd) + n * (n - 1) // 2)


def bubbles():
    want = {}
    for j in range(2):
        q, p = mu[j], external(0)[j]
        for a in fields:
            for tag, value in zip(("RP", "PR", "KB", "BK"), (p - q, q, p - q, q)):
                if tag == "RP" and a in "bf" or tag == "BK" and a != "c":
                    continue
                want[a + str(j), a, tag] = 2 * value
                # Strip the commutator in internal-slot order, reversed here.
                want[str(j) + a, a, tag[::-1]] = -2 * value.xreplace({q: p - q})
    for tag in ("RP", "PR"):
        want["01", "b", tag] = 4 * s.I * (1 - t)
        want["10", "b", tag] = -4 * s.I * (1 - t)
    return want


def check():
    for leg, bound in enumerate(((31, 18, 6, 0), (0,))):
        graph = Chain(leg)
        assert graph.reach() == bound
        print("segment", leg + 1, "states that can finish", bound)
        for n, count in enumerate((48, 86, 16), start=1):
            rows = {}
            for i, j, w, tags, v in graph.rows(n):
                assert not v.has(*mu[2:])
                key = (names[i] + names[j], w, tags)
                rows[key] = signs(names[j], w, tags) * v
            assert len(rows) == (0 if leg else count)
            if n == 1 and not leg:
                expected = bubbles()
                assert set(rows) == set(expected)
                assert all(
                    s.expand(value - expected[k]) == 0 for k, value in rows.items()
                )
            print(n, "bulk Hessians,", len(rows), "rows, no minus loop momentum")
