"""Integer contraction of BMHV cycles with two composite gauge letters."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from functools import cache
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage59"))
from spin import T, EXTRA, Full, loop  # noqa: E402
from vertices import dyadic, MD, SM  # noqa: E402
from wz import cycle  # noqa: E402

sys.path.insert(0, str(ROOT / "stage38/deriv_g3"))
import lib38 as H  # noqa: E402

assert MD is H.MD


@cache
def source(pair, b):
    if pair == "ff":
        return H.E_ff((), ()), H.O_ff((), ())
    assert pair == "Vf"
    v = MD.Term(
        [MD.Slot("V", "x")],
        np.array([MD.SIG[mu][0, b] for mu in range(4)]),
        colour=[("d", "x", "A")],
        name=f"V{b}",
    )
    return MD.product([v], MD.E_f("B"), "E"), MD.product([v], MD.f_part("B"), "Vf")


def plans(pair, b, order):
    E, operator = source(pair, b)
    for root, extra in ((E, None), (operator, H.D0)):
        for seq in H.L.sequences(H.ORD, order - int(extra is not None), extra=extra):
            rest = order - sum(v.order for v in seq)
            if not seq or not any(t.order == rest for t in root.terms):
                continue
            for v in [root, *seq]:
                for t in v.terms:
                    if not hasattr(t, "entries"):
                        t.power = 0
                        t.shift, t.entries = dyadic(t)
            yield root, seq, rest, "D0" if extra else "E"


def route(terms, legs, assign, n):
    pairs, sign, mom, m, _ = cycle.routing(terms, legs, assign, n, True)
    assert m == len(terms)
    lines = tuple(mom[s] for s, t in pairs)
    # MD.product keeps the order of the two source slots, even for [V,V].
    slots = tuple((s.col[0], *mom[0, j]) for j, s in enumerate(terms[0].slots))
    assert {x[0] for x in slots} == {"1", "2"}
    return pairs, sign, mom, (m, lines, slots)


POL = T.POL + (1 << (2 + 4 * 25),)


class Constant(Full):
    @staticmethod
    @cache
    def component(mu, momentum):
        sk, ext = momentum
        return Full.component(mu, (sk, ()))

    @staticmethod
    @cache
    def external(f, leg, mu):
        if leg < len(T.POL):
            return Full.external(f, leg, mu)
        assert f == "V"
        return tuple(
            (POL[leg] * (i + 1) + q[0], q[1])
            for i, q in enumerate(T.BRIDGE[mu])
            if q is not None
        )


def elementary(pair, b, order, cnt, ghost=False, unique=False, constant=False):
    fields = (("c" if ghost else "L"),) + ("V",) * (order - 1)
    ext = tuple((f, i, "CDEGH"[i]) for i, f in enumerate(fields))
    for root, seq, rest, part in plans(pair, b, order):
        for terms, legs, assign in cycle.diagrams(
            [root, *seq], fields, rest, SM.can_line
        ):
            cnt["wick"] += 1
            if unique and [j for x, j in sorted(assign.items()) if j] != list(
                range(1, order)
            ):
                continue
            cnt["computed"] += 1
            label = (
                part,
                "|".join(v.name for v in seq),
                tuple(t.name for t in terms),
                tuple(sorted((ext[j][0] + str(j), i) for (i, k), j in assign.items())),
            )
            rt = route(terms, legs, assign, order)
            for ck, sig, r, h, e, d, z, tr in loop.raw(
                terms,
                legs,
                assign,
                None,
                cnt,
                routed=rt,
                externals=ext,
                basis=Constant if constant else Full,
            ):
                assert e == 0 and r % 2 == 0
                if h > 1:
                    continue
                factor = Fraction(z * (-2) ** h, 1 << (1 + d + r // 2))
                for w, v in tr.items():
                    cnt["eligible"] += 1
                    yield (label, ck, sig, r, h, w), v * factor


def profile(order, k):
    label, ck, sig, r, h, w = k
    shift = sum(T.decode(w)[3:5]) + r // 2 + 2 - sig[0]
    minus = sum(w // j % 16 for j in EXTRA)
    pol = tuple(w // j % 16 for j in POL[:order])
    return shift, minus, any(i > 2 for i in pol[1:]) or pol[0] <= 2


def data(pair, b, order, ghost=False, unique=False, constant=False):
    cnt = Counter()
    acc = defaultdict(Fraction)
    for k, c in elementary(pair, b, order, cnt, ghost, unique, constant):
        assert profile(order, k) == (0, 0, False), (k, profile(order, k))
        acc[k] += c
    out = {k: c for k, c in acc.items() if c}
    print(
        pair,
        b,
        order,
        "c" if ghost else "L",
        cnt["wick"],
        cnt["computed"],
        cnt["branches"],
        cnt["eligible"],
        len(out),
        flush=True,
    )
    return out


if __name__ == "__main__":
    for pair, b, order in (("Vf", 0, 2), ("ff", 0, 2), ("ff", 0, 3), ("ff", 0, 4)):
        data(pair, b, order)
        data(pair, b, order, True)
