"""Polarized one-loop gamma Psi gauge transport with active connection slots."""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys

import sympy as s

root = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(root / "stage45"), str(root / "stage82")]
from lines import Q, seg, t as t  # noqa: E402
from manuscript_free import source  # noqa: E402
from radial import Edge, Word, finite, q, zero  # noqa: E402

S, SB = source.SIG, source.SIGB
I = s.I  # noqa: E741
sq = s.sqrt(2)
p, k = s.symbols("p k")
ell = tuple(A[0, 0] for A in S)


def first(m):
    return m, 0, 0, 0


def plus(mom):
    return s.expand(I * sum(x * y for x, y in zip(ell, mom)))


def add(v, w, sign=1):
    return tuple(a + sign * b for a, b in zip(v, w, strict=True))


def gamma_vertex(mom, incoming):
    # Open background gamma(p), then [matter,vector]. The loop's incoming
    # scalar momentum on this vertex is -incoming.
    for mu in range(4):
        yield 0, mu, -I * (mom[mu] + incoming[mu])
        for a in range(2):
            yield 13 + a, mu, -sq * S[mu][1, a]
    yield 0, 8, -I
    yield 12, 9, -1
    yield 1, 5, -sq
    yield 2, 4, sq
    yield 15, 5, -2 * I


def psi_vertex():
    # [matter,vector], then external projected Psi.
    for mu in range(4):
        for a in range(2):
            yield 5 + a, mu, I * SB[mu][a, 0]
    yield 4, 5, sq
    yield 9, 9, -s.Rational(1, 3)
    yield 7, 9, -I * sq / 3


def parity_sign(parity, pairs, order):
    rest = list(range(len(parity)))
    sign = 1
    for e in order:
        for pos in pairs[e]:
            sign *= (-1) ** (
                parity[pos] * sum(parity[a] for a in rest[: rest.index(pos)])
            )
            rest.remove(pos)
    assert not rest
    return sign


@lru_cache(None)
def tables():
    return {kind: tuple(seg(kind)) for kind in ("chiral", "vector")}


@lru_cache(None)
def entry(leg, vector, a, b, orientation, offset, tag):
    # -R_epsilon is the positive matrix R in stage45/lines.py.
    d, _, _, K, P, B, R = tables()["vector" if vector else "chiral"][leg]
    A = dict(K=K, P=P, B=B, R=R)[tag]
    if a == "Psi":
        value = A[1, b] + I * sq * A[15, b]
    elif isinstance(a, str) and a.startswith("V"):
        value = sum(S[i][0, int(a[-1])] * A[i, b] for i in range(4))
    else:
        value = A[a, b]
    return s.expand(
        value.xreplace(dict(zip(Q, (orientation * (x + y) for x, y in zip(q, offset)))))
    )


def paired(leg, slots, pairs, lines, coefficient):
    # Each pair is listed in momentum order. The cut is contracted
    # first. For the one-form terms the odd B acts after K.
    par = []
    for vec, a in slots:
        d = tables()["vector" if vec else "chiral"][leg][0]
        par.append(1 if a == "Psi" else 0 if isinstance(a, str) else d["par"][a])
    n = len(pairs)
    for cut in range(n):
        for mark in range(n):
            tags = ["P"] * n
            tags[cut] = "R" if mark == cut else "K"
            if mark != cut:
                tags[mark] = "B"
            value = coefficient
            for i, ((a, b), (o, shift), tag) in enumerate(zip(pairs, lines, tags)):
                vec, u = slots[a]
                assert vec == slots[b][0]
                value *= entry(leg, vec, u, slots[b][1], o, shift, tag)
                if not value:
                    break
            if value:
                order = (
                    [cut]
                    + ([] if cut == mark else [mark])
                    + [i for i in range(n) if i not in (cut, mark)]
                )
                yield (cut, mark), value * parity_sign(par, pairs, order)


def group(leg, kind, p1, p2, dot=0):
    # q leaves the source on its first slot. The second carries total-q.
    # In the two bubbles q is always on the matter field.
    out = defaultdict(int)
    if kind in ("pair", "gg", "ff", "fg"):
        lines = (
            (1, zero),
            (1, tuple(-x for x in p1)),
            (-1, tuple(-x for x in add(p1, p2))),
        )
        left = kind in ("pair", "gg")
        right = kind in ("gg", "fg")
        second = add(add(p1, p2), q, -1)
        for m, v, a in gamma_vertex(p1, q) if left else psi_vertex():
            for f, w, b in gamma_vertex(p2, second) if right else psi_vertex():
                # Moving the first outgoing Psi past the two slots at the
                # second vertex crosses odd total parity only for ff.
                if not left and not right:
                    b = -b
                slots = [
                    (0, 4 if left else "Psi"),
                    (0, 4 if right else "Psi"),
                    (0, m),
                    (1, v),
                    (0, f),
                    (1, w),
                ]
                for key, n in paired(
                    leg, slots, ((0, 2), (3, 5), (1, 4)), lines, a * b
                ):
                    out[key] += n
    else:
        g = kind == "gamma"
        assert kind in ("gamma", "psi")
        lines = ((1, zero), (-1, tuple(-x for x in (p1 if g else p2))))
        for m, v, a in gamma_vertex(p1, q) if g else psi_vertex():
            slots = [(0, 4 if g else "Psi"), (1, "V" + str(dot)), (0, m), (1, v)]
            for key, n in paired(leg, slots, ((0, 2), (1, 3)), lines, a):
                out[key] += n
    return lines, {key: s.expand(v) for key, v in out.items() if s.expand(v)}


def commands(lines, terms, jet=1):
    for (cut, mark), n in terms.items():
        edges = tuple(
            Edge(offset, int(i != cut)) for i, (_, offset) in enumerate(lines)
        )
        if mark == cut:
            yield Word(n * jet, 1, edges)
            continue
        for rate in [1, 0]:
            for eps in [0, 1]:
                selected = list(edges)
                selected[cut] = edges[cut]._replace(rate=rate)
                selected[mark] = edges[mark]._replace(power=2 - eps)
                yield Word((2 * rate - 1) * n * jet, eps, tuple(selected))


if __name__ == "__main__":
    for leg in range(2):
        for tag in ("pair", "gamma", "psi"):
            e, c = group(leg, tag, first(p), first(k))
            print(leg, tag, c, flush=True)
            print(finite(commands(e, c)), flush=True)
