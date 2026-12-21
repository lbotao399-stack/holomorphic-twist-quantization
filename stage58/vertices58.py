"""Eliminate zero matter vertices before, and independently of, the Wick series."""

from collections import Counter, defaultdict
import sympy as sp
from wilson import V, T, I, loop, simple


def restricted(name):
    rows = defaultdict(int)
    seen = Counter()
    for t, (a, b), ext, fs in loop.variants(I.blocks()[name]):
        if (
            a > b
            or not all(V.MM.species(t.slots[j]) == "P" for j in (a, b))
            or not set(fs) <= {"L", "V"}
        ):
            continue
        seen["before"] += 1
        # q, -q-p are the two internal momenta of a cubic. No quartic has a derivative.
        mom = {a: (1, (0,)), b: (-1, (-1,)), **{j: (0, (1,)) for j in ext}}
        assert len(ext) == 1 or not (t.mom_slots or t.hat_mom)
        if any(not mom[j][0] for j, _ in t.hat_mom):
            continue
        shift, mat = T.vertex(
            t,
            a,
            b,
            tuple(zip(ext, range(len(ext)))),
            tuple(mom[j] for j in t.mom_slots),
        )
        if not mat:
            continue
        seen["barred"] += 1
        assert not t.hat_mom and not any(term[2] for term in t.bilinears)
        key = tuple(t.slots[j].f for j in (a, b))
        assert (a, b) == (0, 2) and ext == (1,)
        # All nonzero entries carry one generator, same ordered indices.
        red = loop.ENGINE.colour(
            [t],
            [],
            {(0, 0): 0, (0, 1): 1, (0, 2): 2},
            [("", j, k) for j, k in enumerate("XYZ")],
        )
        assert red == (1, ((("r", "P", "Y", "X", "Z"),), ())), (t.name, red)
        for i, j, m in mat:
            for code, val in m:
                rows[key, t.name, i, j, code] += (
                    sp.S(2) ** (-shift) * sp.sqrt(2) ** t.power * val
                )
    return simple(rows), seen


def main():
    for name in ("DS4", "DeltaS3", "sea_P"):
        table, seen = restricted(name)
        if name != "DeltaS3":
            assert table == {}
            print(name, "allowed", seen["before"], "nonzero", 0)
            continue
        out = defaultdict(int)
        for (key, t, i, j, code), z in table.items():
            out[key, i, j, code] += z
        assert not simple(out)
        assert seen["barred"] == 8
        names = {t for _, t, *_ in table}
        print(
            name,
            seen["before"],
            "nonzero",
            len(names),
            "after summing barred components",
            0,
        )
        for key in sorted({k for k, *_ in table}):
            print(" ".join(key), sorted({t for k, t, *_ in table if k == key}))
        # Only this pair distinguishes two hat-spinor contractions.
        assert {t for k, t, *_ in table if k == ("L", "L")} == {
            "s[Pg_P_bar@1:RV_bar]",
            "s[Y2_P@2:Rphi]",
        }


if __name__ == "__main__":
    main()
