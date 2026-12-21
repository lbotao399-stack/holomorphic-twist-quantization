"""Cut paths with enough transverse loop degree to survive the short-time limit."""

from collections import defaultdict
from pathlib import Path
import sys
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage88"))
from matrices import (  # noqa: E402
    action,
    expand,
    fields,
    hessian,
    inv,
    mu,
    order,
    parity,
    src,
    tables,
)  # noqa: E402
from chains import Chain as Chain  # noqa: E402


def entries(*rows):
    M = s.zeros(40)
    for a, b, c in rows:
        M[a, b] = c
    return M


# The projected monomials multiply ordered tensors with the two internal
# slots first and the external(s) last. w is the external coordinate.
def from_action(sector, w):
    param, sign = {"W": (9, 1), "Wbar": (10, 1), "gauge_matter": (8, -1)}[sector]
    M = s.zeros(40)
    for (b, k, a), value in action()[sector].items():
        if order[k % 40] != w:
            continue
        i, j = order[a % 40], order[b % 40]
        M[i, j] += sign * (-1) ** parity[i] * value.sym().subs(src.BASE[param], 1)
    return expand(inv * M * inv.T)


def vertices():
    extra = {
        "M": ("W", 24, entries((24, 27, 1), (27, 24, 1), (25, 26, 1), (26, 25, -1))),
        "D": ("Wbar", 28, entries((28, 31, 1), (31, 28, 1), (29, 30, -1), (30, 29, 1))),
        "Y": ("W", 25, entries((26, 24, -1), (24, 26, -1))),
        "Z": ("W", 27, entries((24, 24, 1))),
        "F": ("gauge_matter", 27, entries((9, 35, 1), (35, 9, 1))),
        "A": ("gauge_matter", 32, entries((9, 24, -1), (24, 9, 1))),
    }
    V = {j: hessian(j) for j in fields}
    for tag, (sect, w, matrix) in extra.items():
        assert from_action(sect, w) == matrix, tag
        V[tag] = matrix
    return V


def acyclic():
    A = expand(-tables()["chiral"][1][0]["h"].T * tables()["chiral"][1][3])
    assert A[:, 7].todok() == {(3, 0): -s.Rational(1, 3)}
    assert set(A[:, 2].todok()) == {(8, 0)}
    assert not A[:, [0, 1, 4, 11]].todok()
    return A


def degree(A, degree_vars):
    return {
        k: int(s.Poly(v, *degree_vars).total_degree()) for k, v in A.todok().items()
    }


def paths(G, marks=None, degree_vars=mu[2:]):
    # Store one sparse transition per Hessian and following line. The cost
    # is the maximum transverse degree gained, minus one integration time.
    if marks is None:
        marks = {"P": 0, "K": 1, "B": 2, "R": 3}
    full = max(marks.values())
    initial = defaultdict(list)
    final = defaultdict(list)
    transitions = defaultdict(list)
    edges = defaultdict(list)
    for tag, v in marks.items():
        for (i, j), d in degree(G.left[tag], degree_vars).items():
            initial[j, v].append((d, i, tag))
        for (i, j), d in degree(G.right[tag], degree_vars).items():
            final[i, full ^ v].append((d, j, tag))
        for (i, j), d in degree(G.lines[tag], degree_vars).items():
            edges[i].append((d, j, tag, v))
    for letter, H in G.vertices.items():
        for (a, b), dh in degree(H, degree_vars).items():
            for spent in range(full + 1):
                for d, j, tag in final[b, spent]:
                    transitions[a, spent].append((None, dh + d - 1, letter, tag, j))
                for d, z, tag, v in edges[b]:
                    if not spent & v:
                        transitions[a, spent].append(
                            ((z, spent | v), dh + d - 1, letter, tag, None)
                        )
    return initial, transitions


def best_remaining(transitions):
    best = {None: 0}
    # If the fixed point fails, the proposed finite proof is invalid.
    for _ in range(len(transitions) + 2):
        prev = best.copy()
        for v, rows in transitions.items():
            for w, d, *_ in rows:
                if w in prev:
                    value = d + prev[w]
                    if v not in best or value > best[v]:
                        best[v] = value
        if best == prev:
            return best
    raise ValueError("positive cycle")


def critical(G, threshold=-1, marks=None, degree_vars=mu[2:]):
    initial, transitions = paths(G, marks, degree_vars)
    best = best_remaining(transitions)
    layer = {
        (v, i, tag, ""): d
        for v, rows in initial.items()
        for d, i, tag in rows
        if v in best and d + best[v] >= threshold
    }
    previous = set()
    while layer:
        # State and weight determine every possible continuation.
        signature = frozenset((v, d) for (v, *_), d in layer.items())
        if signature in previous:
            raise ValueError("recurrent critical support")
        previous.add(signature)
        more = {}
        ends = {}
        for (v, i, tags, word), d in layer.items():
            for w, d2, letter, tag, j in transitions[v]:
                total = d + d2
                if w not in best or total + best[w] < threshold:
                    continue
                if w is None:
                    key = i, j, tags + tag, word + letter
                    if key not in ends or total > ends[key]:
                        ends[key] = total
                else:
                    key = w, i, tags + tag, word + letter
                    if key not in more or total > more[key]:
                        more[key] = total
        yield len(layer), ends
        layer = more
