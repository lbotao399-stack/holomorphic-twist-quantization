"""Ordinary derivatives on both source slots. No on-shell equations."""

from collections import Counter, defaultdict
from functools import cache
from math import comb, factorial
import argparse
import json
from pathlib import Path
import sympy as sp
from spin import T, EXT, R, ROOT, elementary, profile

HERE = Path(__file__).resolve().parent
legs = R.L.LEGS
p, q = [leg["p"][:2] for leg in legs[:2]]
k = sp.symbols("k0 k1")


@cache
def moment(counts, i, j):
    """Unnormalised simplex integral of K_1^i K_2^j, nodes 0, p, q, p+q."""
    d0, dp, dq, ds = counts
    assert d0 and ds and (dp == 0 or dq == 0)
    a = p if dp else q
    m = dp + dq
    z = sp.S.Zero
    for s in range(i + 1):
        for t in range(j + 1):
            if not m and s + t:
                continue
            w = (
                comb(i, s)
                * comb(j, t)
                * factorial(i + j - s - t + ds - 1)
                // factorial(ds - 1)
            )
            if m:
                w *= factorial(s + t + m - 1) // factorial(m - 1)
            z += (
                w
                * a[0] ** s
                * a[1] ** t
                * (p[0] + q[0]) ** (i - s)
                * (p[1] + q[1]) ** (j - t)
            )
    return sp.expand(z / factorial(i + j + sum(counts) - 1))


@cache
def average(u, v, r, s, sig, pattern):
    n, lines, slots = sig
    counts = Counter(tuple(sk * j for j in ext) for sk, ext in lines)
    groups = tuple(counts[t] for t in ((0, 0), (1, 0), (0, 1), (1, 1)))
    assert sum(groups) == n
    z = k[0] ** u * k[1] ** v
    for ds, (_, weight, sk, (x, y)) in zip(pattern, slots, strict=True):
        assert weight == "1"
        for j in ds:
            z *= sp.I * (sk * k[j] + x * p[j] + y * q[j])
    z = sp.diff(z, k[0], s, k[1], r) * (-1) ** s
    return sp.expand(
        sum(
            c * (-1) ** (i + j) * moment(groups, i, j)
            for (i, j), c in sp.Poly(z, *k).terms()
        )
    )


@cache
def outside(ch, w):
    ph, *_, a, b, c, d, gen, j, l = T.decode(w)
    assert gen == 0
    z = sp.I**ph * p[0] ** a * p[1] ** b * q[0] ** c * q[1] ** d
    for (f, i, _), slot in zip(EXT[ch], (j, l), strict=True):
        if f == "c":
            assert slot == 0
            z *= legs[i][f]
        else:
            assert 1 <= slot <= 4
            z *= legs[i][f][slot - 1]
    return z


def report(label, pattern):
    order, names, attach = label
    inputs = names[0].split("*")
    tags = [
        x + "".join(f"d{j}" for j in js) for x, js in zip(inputs, pattern, strict=True)
    ]
    return " :: ".join([order, ",".join(["*".join(tags), *names[1:]]), str(attach)])


def data(ch):
    counts = Counter()
    acc = defaultdict(int)
    for *key, c in elementary(ch, counts):
        # These tests are on individual numerator terms, before adding diagrams.
        assert profile(ch, key) == (0, 0, ()), (ch, key)
        counts["eligible monomials"] += 1
        acc[tuple(key)] += c
    return {k: v for k, v in acc.items() if v}, counts


def evaluate(ch, table, pattern):
    """Each returned graph includes its cyclic weight, orientation and Ward sign."""
    polys = defaultdict(int)
    for (label, ck, sig, r, h, w), c in table.items():
        assert r // 2 + sum(T.decode(w)[3:5]) == sig[0] - 2
        pol = average(*T.decode(w)[1:5], sig, pattern)
        polys[label, ck, h] += c * outside(ch, w) * pol
    out = {}
    for (label, ck, h), val in polys.items():
        val = sp.expand(val)
        assert not val.has(sp.Float)
        if val:
            tag = report(label, pattern)
            slot = out.setdefault(tag, {}).setdefault(
                R.L.ck_json(ck), dict(fin="0", pole="0")
            )
            slot["fin" if h else "pole"] = str(val)
    return out


def allpatterns():
    results = {}
    for ch in EXT:
        table, counts = data(ch)
        print(
            ch,
            counts["wick"],
            "contractions",
            counts["branches"],
            "branches",
            counts["eligible monomials"],
            "eligible monomials",
            len(table),
            "grouped",
        )
        results[ch] = {str(pat): evaluate(ch, table, pat) for pat in R.PATS}
    return results


def verify(new):
    original = ROOT / "stage36/ch3_2_3_5/out/deriv_offshell.json"
    old = json.loads(original.read_text())
    assert old.keys() == new.keys()
    for ch, d in old.items():
        for pat, row in d.items():
            val = new[ch][pat]
            assert row.keys() == val.keys(), (ch, pat, set(row) ^ set(val))
            for label, entry in row.items():
                assert entry == val[label], (ch, pat, label, entry, val[label])
        print(
            ch,
            len(d),
            "archived",
            sum(map(len, d.values())),
            "graph entries",
            len(new[ch]),
            "complete",
            sum(map(len, new[ch].values())),
            "graph entries",
        )
    return new


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--pattern", nargs=2, help="derivatives, e.g. 001 -")
    args = parser.parse_args()
    if args.pattern:
        pattern = tuple(tuple(map(int, x)) if x != "-" else () for x in args.pattern)
        assert all(set(ds) <= {0, 1} for ds in pattern)
        print(
            json.dumps({ch: evaluate(ch, data(ch)[0], pattern) for ch in EXT}, indent=1)
        )
    else:
        new = verify(allpatterns())
        if args.save:
            args.save.write_text(json.dumps(new, indent=1, sort_keys=True) + "\n")
        else:
            assert new == json.loads((HERE / "deriv_offshell.json").read_text())
