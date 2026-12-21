"""Regenerate the eleven Stage 26 matter comparisons from fresh loop families."""

import json
from pathlib import Path

import sympy as sp
import density
import dpost
import mcompare
import split_density


def pointwise(key):
    x, y, mult, xh, yh, ex, ey, odd, channels, _ = mcompare.ROWS[key]
    data = [
        (mcompare.load(x, y, code, coup), 2 if coup == "g2" else 1)
        for code, coup in channels
    ]
    rho = split_density.family_rho(data, None, mult)
    assert not any("not on R1" in name for name in rho)
    heat = density.hk_rho(xh, yh, ex, ey, odd)
    assert sp.expand(sum(rho.values()) - heat) == 0
    if key == "phib phib":
        assert not rho and heat == 0
        message = "pointwise density on R_1: zero, as the heat kernel (g g) -> {}"
    else:
        assert key == "f lb0 (matter loops)" and heat != 0
        pure = split_density.family_rho([(dpost.load(x, y, "g2_LL"), 2)], None, mult)
        assert set(rho) == {"E", "Delta"} and set(pure) == {"E", "Delta0"}
        assert sp.expand(rho["E"] - pure["E"]) == 0
        assert sp.expand(rho["Delta"] - pure["Delta0"]) == 0
        message = ("pointwise density on R_1 (split_density.family_rho): identical "
                   "to the pure-SYM density g^2 eps q_1 cc (2 x f lambdabar)")
    print(key, "rho on R_1 =", sp.factor(heat), flush=True)
    return dict(equal_all_orders=True, method=message, one_site_graphs=None)


if __name__ == "__main__":
    cells = ("f lb0 (matter loops)", "phib phib")
    rows = mcompare.main([key for key in mcompare.ROWS if key not in cells])
    rows.update((key, pointwise(key)) for key in cells)
    assert set(rows) == set(mcompare.ROWS)
    assert all(row["equal_all_orders"] for row in rows.values())
    Path(__file__).with_name("mcompare.json").write_text(json.dumps(rows, indent=1))
