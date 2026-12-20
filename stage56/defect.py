"""Coefficientwise three-point BRST defect with a formal reference transpose."""

from collections import defaultdict
from fractions import Fraction as Q
from chiral import vertices, MA, V


def vertex(terms):
    out = defaultdict(Q)
    for t in terms:
        (ghost,) = [j for j, u in enumerate(t.slots) if u.f == "c"]
        fermions = [j for j, u in enumerate(t.slots) if u.f == "L"]
        assert len(fermions) == 2 and t.power == 0
        ((a, b, word),) = t.bilinears
        assert sorted((a, b)) == fermions
        if word:
            assert (
                len(word) == 1
                and len(t.hat_mom) == 1
                and t.hat_mom[0][1] == word[0]
                and not t.mom_slots
            )
            leg = t.hat_mom[0][0]
        else:
            assert not t.hat_mom
            (leg,) = t.mom_slots
        for i, j in (fermions, fermions[::-1]):
            sign = (-1) ** (ghost + (i > j) + (a == j) * len(word))
            slot = {t.slots[ghost].col: "A", t.slots[i].col: "B", t.slots[j].col: "C"}
            factors = [tuple(slot.get(arg, arg) for arg in u) for u in t.colour]
            colors = defaultdict(Q)
            for c, fs in V.GC.from_engine_key(
                (
                    tuple(u for u in factors if u[0] != "d"),
                    tuple(u[1:] for u in factors if u[0] == "d"),
                )
            ):
                sg, ((mat,), deltas) = V.GC.canon(fs)
                assert (
                    not deltas
                    and mat[:3] == ("r", "P", "A")
                    and set(mat[-2:]) == {"B", "C"}
                )
                colors[mat[-2:]] += Q(c) * sg
            for (u, v, *axis), n, im in t.entries:
                spin = (u, v) if i < j else (v, u)
                for transpose, c in colors.items():
                    for ext, w in (
                        [(0, -1), (1, -1)] if leg == ghost else [(int(leg == j), 1)]
                    ):
                        key = transpose, spin, tuple(axis), ext, im
                        out[key] += sign * w * Q(n, 1 << t.shift) * c
    return {k: v for k, v in out.items() if v}


if __name__ == "__main__":
    bs, ba = MA.brst_basis()
    for t in bs + ba:
        t.power = 0
        t.shift, t.entries = V.dyadic(t)
    sym, anti = map(vertex, (bs, ba))
    assert sym and anti
    for power in (0, 1):
        selected = [
            u for u in vertices()["DB"].terms if int("Pg_P_hat" in u.name) == power
        ]
        d = vertex(selected)
        for k in d.keys() | sym.keys() | anti.keys():
            assert d.get(k, 0) == -(1 - power) * sym.get(k, 0) + Q(
                2 * power - 1, 2
            ) * anti.get(k, 0), (power, k, d.get(k, 0))
        assert all(not k[2] for k in d)
        print(
            "gluon power",
            power,
            "terms",
            len(selected),
            "nonzero",
            len(d),
            "symmetric",
            power - 1,
            "antisymmetric",
            Q(2 * power - 1, 2),
        )
