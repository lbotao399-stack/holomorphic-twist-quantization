"""Keep exactly the transverse degree that can survive each partial product."""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys

import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "stage89"), str(ROOT / "stage90")]
from critical import Chain, vertices, paths, best_remaining  # noqa: E402
from matrices import inputs, inv, expand, mu, r, t, names  # noqa: E402
from chains import shift, external, marks_sign  # noqa: E402
from table import leading  # noqa: E402

labels = names + "uvpd"
odd = "cfuvp"
rows = (6, 7, 25, 17)
forms = {"P": 0, "K": 1, "B": 2, "R": 3}
ordinary = {"P": 0, "K": 1}


def setup(leg, form):
    roots = s.Matrix.vstack(inputs(), *(inv.T[i, :] for i in rows))
    G = Chain(leg, roots=roots, vertices=vertices())
    if not form:
        for key in ("lines", "left", "right"):
            setattr(
                G, key, {k: expand(A.subs(t, leg)) for k, A in getattr(G, key).items()}
            )
    return G


def tight(G, marks, threshold):
    full = max(marks.values())
    initial, transitions = paths(G, marks)
    best = best_remaining(transitions)
    table = defaultdict(dict)

    @lru_cache(None)
    def top(kind, label):
        A = getattr(G, kind)[label]
        result = defaultdict(list)
        for (i, j), v in A.todok().items():
            d = int(s.Poly(v, *mu[2:]).total_degree())
            result[i].append((j, d, leading(v, d)))
        return result

    @lru_cache(None)
    def shifted(kind, label, k):
        repl = dict(zip(mu[:2] + r, shift(k)[:2] + external(k)))
        return {
            a: [(b, d, v.xreplace(repl)) for b, d, v in row]
            for a, row in top(kind, label).items()
        }

    for (j, mask), starts in initial.items():
        for d, i, tag in starts:
            if (j, mask) not in best or d + best[j, mask] < threshold:
                continue
            assert d + best[j, mask] == threshold, (
                tag,
                i,
                j,
                d,
                best[j, mask],
                threshold,
            )
            table[i, tag, ""][j, mask, d] = leading(G.left[tag][i, j], d)

    # Test absence of reachable score-saturating cycles, even before using
    # cancellations. A state is (coordinate, spent bits, prefix score).
    layer = {k for row in table.values() for k in row}
    seen = set()
    while layer:
        signature = frozenset(layer)
        if signature in seen:
            raise ValueError("recurrent leading support")
        seen.add(signature)
        layer = {
            (*w, d + step)
            for a, mask, d in layer
            for w, step, *_ in transitions[a, mask]
            if w and w in best and d + step + best[w] >= threshold
        }

    n = 0
    while table:
        work = defaultdict(lambda: defaultdict(int))
        ends = defaultdict(int)
        for (i, tags, w), row in table.items():
            for (a, spent, d), value in row.items():
                for name in G.vertices:
                    for b, d1, val in shifted("vertices", name, n).get(a, ()):
                        for tag, mask in marks.items():
                            if spent & mask:
                                continue
                            nextmask = spent | mask
                            if nextmask == full:
                                for j, d2, v in shifted("right", tag, n + 1).get(b, ()):
                                    if d + d1 + d2 - 1 < threshold:
                                        continue
                                    assert d + d1 + d2 - 1 == threshold
                                    ends[i, j, tags + tag, w + name] += value * val * v
                            for c, d2, v in shifted("lines", tag, n + 1).get(b, ()):
                                total = d + d1 + d2 - 1
                                if (c, nextmask) not in best or total + best[
                                    c, nextmask
                                ] < threshold:
                                    continue
                                assert total + best[c, nextmask] == threshold
                                work[i, tags + tag, w + name][c, nextmask, total] += (
                                    value * val * v
                                )
        table = {
            key: reduced
            for key, row in work.items()
            if (reduced := {z: u for z, v in row.items() if (u := s.expand(v))})
        }
        n += 1
        yield {k: e for k, v in ends.items() if (e := s.expand(v))}
    assert n <= len(seen)


def sign(second, w, tags):
    n = sum(a in "cfYA" for a in w)
    return marks_sign(tags) * (-1) ** (n * int(second in odd) + n * (n - 1) // 2)


def integrated(v):
    return s.expand(sum(c / (m + 1) for (m,), c in s.Poly(v, t).terms()))


@lru_cache(4)
def kernel(leg, form):
    graph = setup(leg, form)
    result = defaultdict(dict)
    for layer in tight(graph, forms if form else ordinary, -1 if form else -2):
        for (i, j, tags, w), value in layer.items():
            assert set(w) <= set("cbgfDYZ")
            assert not value.has(*(x for k in range(len(w)) for x in external(k)[2:]))
            value = integrated(value) if form else value
            if value:
                result[labels[i] + labels[j], w][tags] = (
                    sign(labels[j], w, tags) * value
                )
    return dict(result)
