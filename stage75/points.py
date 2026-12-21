"""Read back ordered amplitudes computed with the original dense Wick operators."""

from collections import defaultdict
import json
from functools import cache
import sympy as sp
from catalog import HERE, dataset, decode
from channel import N
from transport import factor

Q = sp.Rational
mat = sp.Matrix([[Q(2, 3), Q(3, 4)], [-Q(5, 7), Q(1, 5)]])
adj = mat.adjugate()
delta = sp.Symbol("q0")
values = (
    Q(3, 7),
    -Q(2, 5),
    *(adj * sp.Matrix([Q(4, 9), -Q(7, 5)])),
    Q(5, 11),
    Q(1, 3),
    *(adj * sp.Matrix([-Q(3, 8), Q(5, 13)])),
)
sub = dict(zip(N.symbols, values))


def parity(word):
    return bool(sum(s in ("c", "be") for s in word.split()) % 2)


@cache
def factors(pref, ordinary):
    return (
        factor(pref, True) if ordinary else factor(pref).subs(sp.Symbol("t"), Q(3, 11))
    )


def amplitudes(data, ordinary):
    d = defaultdict(dict)
    for (word, out, pref), terms in data.items():
        for lab, num in terms.items():
            idx, tag = lab.split(":")
            scale = factors(pref, ordinary)
            if not ordinary:
                scale *= mat.det()
                if int(idx) < 3:
                    scale *= delta
            value = scale * num.as_expr().xreplace(sub)
            row = d[int(idx), word, tag]
            row[out] = row.get(out, 0) + value
    return {
        key: {out: sp.expand(v) for out, v in row.items() if sp.expand(v)}
        for key, row in d.items()
    }


def check():
    data = dataset()
    s = amplitudes(decode(data["ordinary"]), True)
    u = amplitudes(decode(data["marked"]), False)
    old = HERE.parent / "stage31/twoloop/out"
    count = 0
    for path in sorted(old.glob("scan*d[0-6].json")):
        rec = json.loads(path.read_text())
        assert rec["free"] == ["X0", "X1"]
        for key, d in rec["rows"].items():
            w, gauge, cut = key.split(" | ")
            assert parity(w) == d["odd"]
            got = s.get((rec["index"], w, cut[4:] + "/S"), {})
            expect = {
                k: sp.expand(sp.sympify(v))
                for k, v in d["class / eps(b,c)^2 (s=1)"].items()
            }
            assert got == expect, (path, key, got, expect)
            count += 1
    print("Stage 31 unmarked amplitudes", count)
    stage = HERE.parent / "stage36/ch7_1/out"
    count = 0
    for path in [
        *sorted(stage.glob("scan_*_plane*.jsonl")),
        HERE / "independent.jsonl",
    ]:
        nonzero = 0
        for row in map(json.loads, path.read_text().splitlines()):
            i, w = row["diagram"], row["word"]
            assert parity(w) == row["odd"]
            if row.get("kind") == "S":
                got = {
                    k: v * mat.det() ** 2
                    for k, v in s.get((i, w, row["cut"] + "/S"), {}).items()
                }
            elif row.get("seg", 1) == 2:
                got = {}
            else:
                tag = row.get("label") or row["cut"] + "/" + (row["marked"] or "R")
                got = u.get((i, w, tag), {})
            expected = row.get("outputs", row.get("class"))
            assert set(got) == set(expected) and all(
                sp.expand(got[k] - sp.sympify(v)) == 0 for k, v in expected.items()
            ), (path, w, row, got)
            nonzero += bool(got)
            if path.parent == stage:
                count += 1
    print("Stage 36 plane and planeD amplitudes", count)
    print(
        "additional dense Wick amplitudes",
        len(path.read_text().splitlines()),
        "nonzero",
        nonzero,
    )


if __name__ == "__main__":
    check()
