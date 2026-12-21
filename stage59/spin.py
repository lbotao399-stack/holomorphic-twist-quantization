"""Exact spin matrices before setting any physical momentum or field component to zero."""

from collections import Counter, defaultdict
from pathlib import Path
from functools import cache
from fractions import Fraction
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage52"))
from vertices import MD, B, dyadic
import tensor as T
import loop

sys.path.insert(0, str(ROOT / "stage36" / "ch3_2_3_5"))
import run_deriv as R

# Four physical components per external momentum. Preserve the plus digits.
EXTRA = tuple(1 << (2 + 4 * j) for j in range(17, 25))
MOM = tuple((*row, *EXTRA[2 * j : 2 * j + 2]) for j, row in enumerate(T.MOM))
EXT = {
    "ff": (("L", 0, "C"), ("V", 1, "D")),
    "cf_Lc": (("L", 0, "C"), ("c", 1, "E")),
    "cf_LL": (("L", 0, "C"), ("L", 1, "D")),
}


class Full:
    colour = B.Ring(MD.Model, None).colour

    @staticmethod
    @cache
    def external(f, leg, mu):
        if f == "L":
            return ((T.POL[leg] * (mu + 1), 1),)
        assert f == "V"
        return tuple(
            (T.POL[leg] * (j + 1) + q[0], q[1])
            for j, q in enumerate(T.BRIDGE[mu])
            if q is not None
        )

    @staticmethod
    @cache
    def component(mu, momentum):
        sk, ext = momentum
        out = []
        for j, q in enumerate(T.BRIDGE[mu]):
            if q is None:
                continue
            phase, coeff = q
            if sk:
                out.append((T.STEP[j] + phase, coeff * sk))
            for i, s in enumerate(ext):
                if s:
                    out.append((MOM[i][j] + phase, coeff * s))
        return tuple(out)

    @staticmethod
    def select(tr, r, sig):
        # Pairing a four-dimensional minus with a plus consumes one minus.
        return {
            w: v
            for w, v in tr.items()
            if 2 * sum(T.decode(w)[3:5]) + r >= 2 * sig[0] - 4
        }


def plans(channel):
    X = R.E_ff((), ())
    E, O = R.ops_cf((), ())
    if channel == "ff":
        for s in R.L.sequences(R.ORD, 2):
            yield X, s, "", 1
    else:
        mix = R.MIX if channel == "cf_LL" else None
        for s in R.L.sequences(R.ORD, 2, extra=mix):
            yield E, s, "", 1
        for s in R.L.sequences(R.ORD, 1, extra=mix):
            for j in range(len(s) + 1):
                yield O, s[:j] + [R.D0] + s[j:], "D0|", -1


def elementary(ch, counts):
    ext = EXT[ch]
    code = ".".join(x[0] for x in ext)
    for X, s, prefix, flip in plans(ch):
        if sum(v.order for v in s) != 2:
            continue
        for v in [X, *s]:
            for t in v.terms:
                t.power = 0
                t.shift, t.entries = dyadic(t)
                if v == X:
                    t.letter = ("X", "Y")
                    t.weight = ("1", "1")
                    assert len(t.slots) == 2
        for terms, legs, assign, c in loop.diagrams([X] + s, [code]):
            counts["wick"] += 1
            label = (
                prefix + "|".join(v.name for v in s),
                tuple(t.name for t in terms),
                tuple(sorted((ext[j][0] + str(j), i) for (i, k), j in assign.items())),
            )
            for ck, sig, r, h, e, d, a, poly in loop.raw(
                terms, legs, assign, c, counts, externals=ext, basis=Full
            ):
                assert e == 0 and r % 2 == 0 and sig[0] == len(s) + 1
                if h > 1:
                    continue
                factor = Fraction(a * flip * (-2) ** h, 1 << (1 + d + r // 2))
                for w, v in poly.items():
                    yield label, ck, sig, r, h, w, factor * v


def graphs(ch, counts):
    acc = defaultdict(Fraction)
    for *key, coefficient in elementary(ch, counts):
        acc[tuple(key)] += coefficient
    return {k: v for k, v in acc.items() if v}


def profile(ch, key):
    label, ck, sig, r, h, w = key
    v = sum(T.decode(w)[3:5])
    shift = v + r // 2 + 2 - sig[0]
    minus = sum((w // j) % 16 for j in EXTRA)
    pol = tuple((w // j) % 16 for j in T.POL[:2])
    return (
        shift,
        minus,
        tuple(
            (f, p)
            for (f, _, _), p in zip(EXT[ch], pol)
            if f == "L" and p <= 2 or f == "V" and p > 2
        ),
    )


if __name__ == "__main__":
    for ch in EXT:
        cnt = Counter()
        data = graphs(ch, cnt)
        print(ch, cnt, len(data), Counter(profile(ch, k) for k in data))
        for i, k in enumerate(k for k in data if profile(ch, k) != (0, 0, ())):
            print(profile(ch, k), k, data[k])
            if i >= 2:
                break
