"""Konishi derivative tower, with independent external connections."""

import sys
import json
from collections import Counter, defaultdict
from pathlib import Path
from itertools import product
from functools import cache
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage57"))
import interactions as I
import cycle
from chiral import V, loop, branches
import tensor as T
from pole import pair

X, Y = V.DP.al, V.DP.be
K = sp.symbols("K1 K2")
lb = V.AN.lb0, V.AN.lb1
p = V.AN.bp, V.AN.cp, sp.symbols("p1 p2"), sp.symbols("q1 q2")
A = sp.symbols("V1 V2"), sp.symbols("W1 W2"), sp.symbols("U1 U2")


@cache
def monomial(w, fields, z):
    im, u, v, r, s = T.decode(w)[:5]
    val = sp.I**im * (-1) ** s * V.DP.GEN_E[(w // T.GEN) % 16]
    for j, f in enumerate(fields):
        a = (w // T.POL[j]) % 16
        if f == "c":
            assert a == 0
        elif f == "L":
            assert j < 2 and a in (1, 2)
            val *= lb[j][a - 1]
        elif f == "V":
            assert j >= 1 and a in (1, 2)
            val *= A[j - fields.index("V")][a - 1]
        else:
            raise ValueError(f)
        for m, x in zip(T.MOM[j], p[j], strict=True):
            val *= x ** ((w // m) % 16)
    return val * pair(K[0], z[0], u, s) * pair(K[1], z[1], v, r)


def routes(terms, legs, assign, n):
    pairs, sign, mom, m, _ = cycle.routing(terms, legs, assign, n, True)
    lines = tuple(
        mom[a] for a, b in pairs if loop.ENGINE.den_line(terms[a[0]].slots[a[1]])
    )
    t = terms[0]
    sig = (
        m,
        lines,
        tuple((t.letter[j], t.weight[j], *mom[0, j]) for j in range(len(t.slots))),
    )
    return pairs, sign, mom, sig


def tensor_rows(
    root, fields, seq, stats, branch_rule=branches, can_line=None, *, marked=True
):
    order = len(fields)
    ext = [(f, j, "CDEF"[j]) for j, f in enumerate(fields)]
    rest = order - sum(v.order for v in seq)
    acc = defaultdict(int)
    for terms, legs, assign in cycle.diagrams([root, *seq], fields, rest, can_line):
        stats["wick"] += 1
        rt = routes(terms, legs, assign, order)
        for ck, sig, r, h, e, d, val, tr in loop.raw(
            terms, legs, assign, None, stats, branch_rule, routed=rt, externals=ext
        ):
            # Minus from moving the odd insertion past the source.
            fac = (
                (-val if marked else val)
                * sp.S(-2) ** h
                * sp.sqrt(2) ** e
                * sp.S(2) ** (-1 - d - r // 2)
            )
            z = tuple(
                sum(
                    sk * th[a] * (1 if w == "1" else V.DP.s_)
                    for t, w, sk, _ in sig[2]
                    for th in (X if t == "X" else Y,)
                )
                for a in (0, 1)
            )
            value = fac * sum(v * monomial(w, fields, z) for w, v in tr.items())
            acc[terms[0].name, ck, sig, h] += value
    return {k: sp.expand(v) for k, v in acc.items() if sp.expand(v)}


def rings(n, stats):
    root = V.source("phib:P", "Psi:P")["O"]
    assert (
        {t.order for t in root.terms}
        == {t.order for t in I.blocks()["O"].terms}
        == {0, 1}
    )
    for fields in product(("L", "c"), repeat=2):
        fields += ("V",) * (n - 2)
        for seq in I.sequences(n, "O"):
            stats["sequences"] += 1
            row = tensor_rows(root, fields, seq, stats)
            if row:
                stats["nonzero sequences"] += 1
                for (name, ck, sig, h), v in row.items():
                    yield fields, tuple(t.name for t in seq), name, ck, sig, h, v


def matrices(ck):
    items = list(ck[0])
    assert not ck[1]
    word = ""
    u = "B"
    while items:
        (t,) = [s for s in items if u in s[-2:]]
        items.remove(t)
        r, m, g, i, j = t
        assert r == "r" and m == "P"
        word += g if i == u else g.lower()
        u = j if i == u else i
    assert u == "A"
    return word


def path(sig):
    n, lines, slots = sig
    assert all(sk == 0 if weight == "s" else sk != 0 for _, weight, sk, _ in slots)
    direction = next(-sk for a, weight, sk, _ in slots if a == "X" and weight == "1")
    shifts = [tuple(sk * x for x in q) for sk, q in lines]
    ordering = []
    for a, b in zip(shifts, shifts[1:]):
        delta = tuple(y - x for x, y in zip(a, b, strict=True))
        assert sum(delta) == 1 and set(delta) <= {0, 1}
        ordering.append("CDEF"[delta.index(1)])
    return "".join(ordering[::direction])


times = sp.symbols("tC tD tE tF")


def unmarked(n, stats):
    root = V.source("phib:P", "Psi:P")["O"]
    fields = ("L",) + ("V",) * (n - 1)
    d = I.blocks()
    for j in range(n):
        seq = [d["sg_P"]] * j + [d["Y2_P"]] + [d["Pg_P"]] * (n - j - 1)
        for order in (seq, seq[::-1]):
            row = tensor_rows(root, fields, order, stats, marked=False)
            for (src, ck, sig, h), v in row.items():
                if h == 0:
                    assert not any(c.islower() for c in matrices(ck))
                    continue
                assert h == 1 and not v.has(*K)
                yield fields, tuple(t.name for t in order), src, ck, sig, h, v


def simple(d):
    return {k: t for k, v in d.items() if (t := sp.expand(v))}


def rows(n, stats, method=rings, *, records=None):
    data = defaultdict(int)
    for fs, seq, src, ck, sig, h, v in method(n, stats):
        assert h > 0
        if h > 1:
            stats["higher hat powers"] += 1
            continue
        region = path(sig)
        direction = next(
            -sk for a, weight, sk, _ in sig[2] if a == "X" and weight == "1"
        )
        v = v.xreplace(
            {
                K[a]: sum(
                    (times[j] if direction == 1 else 1 - times[j]) * p[j][a]
                    for j in range(n)
                    if "CDEF"[j] in region
                )
                for a in (0, 1)
            }
        )
        s = ("X" if src.startswith("D[") else "Y") if "D[" in src else ""
        word = matrices(ck)
        assert len(region) + bool(s) == n
        if records is not None:
            records.append(
                dict(
                    fields="".join(fs),
                    vertices=seq,
                    source=src,
                    region=region,
                    word=word,
                    orientation=direction,
                    coefficient=str(sp.expand(v)),
                )
            )
        data["".join(fs), s, region, word] += v
    return simple(data)


def pack(start, stop, method):
    results = {}
    for n in range(start, stop + 1):
        stats = Counter()
        entries = []
        data = rows(n, stats, method, records=entries)
        print(
            method.__name__,
            n,
            dict(sorted(stats.items())),
            "oriented",
            len(entries),
            "combined",
            len(data),
            flush=True,
        )
        results[str(n)] = dict(
            oriented=sorted(entries, key=lambda row: json.dumps(row, sort_keys=True)),
            combined=[[*k, str(v)] for k, v in sorted(data.items())],
        )
    return results


if __name__ == "__main__":
    records = {"marked": pack(2, 3, rings), "unmarked": pack(2, 4, unmarked)}
    value = json.dumps(records, indent=2, sort_keys=True) + "\n"
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(value)
    else:
        assert (Path(__file__).with_name("rings.json")).read_text() == value
