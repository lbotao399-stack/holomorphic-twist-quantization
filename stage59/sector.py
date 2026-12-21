"""Full two-field external slot test for the four-dimensional physical components."""

from collections import Counter, defaultdict
from itertools import product
from functools import cache
from spin import Full, T, EXTRA, loop
from vertices import vertices, source, DP
from pole import evaluate
import sympy as sp

INPUTS = ("c", "lb0", "lb1", "f", "phib:P", "Psi:P")
OUTPUTS = ("c", "V", "L", "SbP", "LP", "SP", "FP", "FbP", "D", "cb")


class Matter(Full):
    colour = loop.ENGINE.colour

    @staticmethod
    def external(f, leg, mu):
        return Full.external("L" if f == "LP" else f, leg, mu)


@cache
def channels(k):
    return [
        ".".join(pair)
        for pair in product(OUTPUTS, repeat=2)
        if pair.count("c") - pair.count("cb") == k
    ]


def sweep(x, y, stats):
    V, fam = vertices(), source(x, y)
    for part, op, insert in (
        ("E", "E", None),
        ("DS", "O", [V["DS2"], V["DS3"]]),
        ("DB", "O", [V["DB"]]),
    ):
        X = fam[op]
        if not X.terms:
            continue
        flip = -1 if part.startswith("D") and fam["odd"] else 1
        available = (x == "c") + (y == "c") + (part == "DB")
        for mix in range(available + 3):  # two external antighost slots at most
            codes = channels(available - mix)
            if not codes:
                continue
            for seq in loop.sequences(V, insert, mix):
                if not seq or sum(t.order for t in seq) < max(
                    0, 2 - max(t.order for t in X.terms)
                ):
                    continue
                for terms, legs, assign, code in loop.diagrams([X] + seq, codes):
                    stats["wick"] += 1
                    if "cb" in code.split("."):
                        stats["external antighost"] += 1
                    for ck, sig, r, h, e, d, v, tr in loop.raw(
                        terms, legs, assign, code, stats, basis=Matter
                    ):
                        if h > 1:
                            stats["higher hat powers"] += 1
                            continue
                        for w, val in tr.items():
                            yield (
                                (part, mix, code, ck, sig, r, h, e, d, w),
                                flip * v * val,
                            )


def property_of(k):
    part, mix, code, ck, sig, r, h, e, d, w = k
    m = 2 * sum(T.decode(w)[3:5]) + r + 4 - 2 * sig[0]
    minus = sum((w // j) % 16 for j in EXTRA)
    pol = tuple((w // j) % 16 for j in T.POL[:2])
    bad = tuple(
        (f, p)
        for f, p in zip(code.split("."), pol, strict=True)
        if f == "L"
        and p <= 2
        or f == "V"
        and p > 2
        or f == "LP"
        and p != 1
        or f not in OUTPUTS[:5]
    )
    return m, minus, bad


def physical(key):
    part, mix, code, ck, sig, r, h, e, d, w = key
    excess, minus, extras = property_of(key)
    assert excess == 0 and minus == 0
    assert all(f == "FP" for f, _ in extras), (key, extras)
    for field, digit in zip(code.split("."), T.POL, strict=False):
        if field == "L":
            w -= 2 * digit
    return (code, part + "_mix" * mix, ck, sig, r, h, e, d), w


def collect(x, y):
    stats = Counter()
    raw = defaultdict(dict)
    for key, val in sweep(x, y, stats):
        k, w = physical(key)
        stats["monomials"] += 1
        if "FP" in k[0].split("."):
            stats["auxiliary monomials"] += 1
        a = raw[k]
        a[w] = a.get(w, 0) + val
    return {
        k: {w: v for w, v in row.items() if v}
        for k, row in raw.items()
        if any(row.values())
    }, stats


def expected(x, y):
    """Canonical kernel per orientation with the slots still labelled."""
    out = {}
    if "phib:P" not in (x, y):
        return out
    i = (x, y).index("phib:P")
    other = (x, y)[1 - i]
    if other not in ("Psi:P", "f"):
        return out
    root = "AB"[i]
    yroot = "AB"[1 - i]
    for j in (0, 1):
        f = "CD"[j]
        z = "CD"[1 - j]
        if other == "Psi:P":
            field, part, scalar, second = "SbP", "DS", -sp.I, ("Yb", yroot, z, "x0")
        else:
            field, part, scalar, second = (
                "LP",
                "E",
                DP.PSI_LEG[1 - j],
                ("r", "P", yroot, "x0", z),
            )
        ck = ((("Y", root, f, "x0"), second), ())
        code = ".".join(("FP", field)[:: 1 - 2 * j])
        # In one orientation the intermediate node is p_F and phib sees -k.
        # In the reverse orientation the node is p_Z and phib sees k+p_F+p_Z.
        for rev in (0, 1):
            node = tuple(-int(k == (j ^ rev)) for k in (0, 1))
            ends = ((-1, (0, 0)), (1, (1, 1)))
            slots = tuple((l, "1", *ends[k ^ i ^ rev]) for k, l in enumerate("XY"))
            sig = (3, (ends[0], (-1, node), ends[1]), slots)
            out[part, code, ck, sig] = sp.sqrt(2) * scalar / 2
    return out


def inspect(x, y):
    raw, stats = collect(x, y)
    aux = {k: v for k, v in raw.items() if "FP" in k[0].split(".")}
    projected = {k: v for k, v in raw.items() if k not in aux}
    prior = loop.sweep(
        x, y, [".".join(p) for p in product(OUTPUTS[:5], repeat=2)], Counter()
    )
    prior = {k: v for k, v in prior.items() if k[5] <= 1}
    assert projected == prior, (x, y, set(projected) ^ set(prior))
    stats["matched polynomials"] = len(projected)
    # Use the actual species codes. Scalar external polarizations are one.
    pole = evaluate(raw, npow=0)
    assert not any(z for row in pole.values() for z in row.values()), (x, y, pole)
    stats["pole groups"] = sum(map(len, pole.values()))
    stats["auxiliary pole groups"] = sum(
        len(row) for name, row in pole.items() if "FP" in name.split(".")
    )
    finite = {}
    for part in sorted({k[1] for k in aux}):
        for code, d in evaluate(aux, npow=1, parts=(part,)).items():
            for (ck, sig), z in d.items():
                if z:
                    finite[part, code, ck, sig] = z
    assert finite == expected(x, y), (x, y, finite)
    stats["finite auxiliary signatures"] = len(finite)
    print(x, y, dict(sorted(stats.items())), flush=True)
    for k, z in sorted(finite.items()):
        print(" ", k, z)
    return stats


def main():
    import sys

    cases = [s.split() for s in sys.argv[1:]] or list(product(INPUTS, repeat=2))
    totals = Counter()
    for x, y in cases:
        row = inspect(x, y)
        for key, n in row.items():
            if key.endswith("_max"):
                totals[key] = max(totals[key], n)
            else:
                totals[key] += n
    print("input pairs", len(cases), "output species per pair", len(OUTPUTS) ** 2)
    print(dict(sorted(totals.items())))
    if not sys.argv[1:]:
        assert totals["finite auxiliary signatures"] == 16


if __name__ == "__main__":
    main()
