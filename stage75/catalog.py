"""Lossless rational row reduction of the symbolic planar contraction."""

from collections import defaultdict
from itertools import product
from pathlib import Path
import sys
import json

from channel import N, QQ, HERE, load, split

BOOK = HERE / "symbols.json"
letters = ("c", "b", "g", "be")
words = {" ".join(w) for w in product(letters, repeat=3)}


def rows(folder):
    results = {"ordinary": defaultdict(dict), "marked": defaultdict(dict)}
    for i in range(7):
        d, e = load(folder, i), load(folder, i, 2)
        assert d.keys() == e.keys() == words
        for word in sorted(d):
            assert {key: v for key, v in d[word].items() if key.endswith("/S")} == e[
                word
            ]
            for key, val in d[word].items():
                out, lab = key.split("|")
                ordinary = lab.endswith("/S")
                factors = split(val, ordinary)
                for pref, f in sorted(factors.items()):
                    assert sum(pref[:3]) == 3 and max(pref[3:]) <= 1
                    if ordinary:
                        assert pref[3] == pref[1] == 0
                        assert all(sum(k[2:4] + k[6:8]) == 0 for k in f)
                    else:
                        assert all(sum(k[2:4] + k[6:8]) == int(i < 3) for k in f)
                    name = "ordinary" if ordinary else "marked"
                    dat = results[name][word, out, pref]
                    dat[str(i) + ":" + lab] = f
    return results


def add(x, y, a):
    for k, v in y.items():
        value = x.get(k, 0) + a * v
        if value:
            x[k] = value
        else:
            x.pop(k, None)


def encode(rows):
    basis = []
    pivots = []
    entries = []
    for key, row in sorted(rows.items(), key=lambda item: (len(item[1]), item[0])):
        rem = dict(row)
        coeffs = []
        for i, (lab, k) in enumerate(pivots):
            if lab in rem and (v := rem[lab].get(k)):
                add(rem, basis[i], -v)
                coeffs.append((i, str(v)))
        if rem:
            lab = min(rem)
            k = min(rem[lab])
            v = rem[lab][k]
            coeffs.append((len(basis), str(v)))
            basis.append({s: p / v for s, p in sorted(rem.items())})
            pivots.append((lab, k))
        entries.append((*key, coeffs))
    return dict(
        basis=[{k: str(f) for k, f in b.items()} for b in basis], entries=entries
    )


def decode(data):
    base = [
        {k: N.from_dict(d) for k, s in b.items() if (d := polynomial(s))}
        for b in data["basis"]
    ]
    d = {}
    for word, out, pref, coords in data["entries"]:
        total = {}
        for i, v in coords:
            add(total, base[i], QQ(v))
        key = (word, out, tuple(pref))
        assert key not in d
        d[key] = total
    return d


def polynomial(s):
    import sympy as sp

    return dict(N.from_expr(sp.sympify(s)))


def dataset():
    return json.loads(BOOK.read_text())


def check(folder, write=False):
    raw = rows(folder)
    data = {what: encode(d) for what, d in raw.items()}
    text = json.dumps(data, indent=1) + "\n"
    if write:
        BOOK.write_text(text)
    assert BOOK.read_text() == text
    for what, d in dataset().items():
        assert raw[what] == decode(d)
        print(
            what,
            len(d["entries"]),
            "rows, rank",
            len(d["basis"]),
            "nonzero placements",
            sum(map(len, raw[what].values())),
            flush=True,
        )


if __name__ == "__main__":
    check(Path(sys.argv[1]), "--write" in sys.argv)
