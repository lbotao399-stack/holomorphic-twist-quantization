"""Direct relation to the sterile densities and to the relative divergence."""

import json
from pathlib import Path
import sympy as sp
from chiral import ROOT
from divergence import check


def key(entry):
    return str([entry[k] for k in ("network", "deltas", "output", "cell")])


def run():
    variable = json.loads(Path(__file__).with_name("cells.json").read_text())
    sterile = json.loads((ROOT / "stage52/densities.json").read_text())
    assert variable.keys() == sterile.keys()
    matched = transposed = appeared = cancelled = 0
    for name, rows in sorted(variable.items()):
        ref = {key(r): r for r in sterile[name]}
        for d in rows:
            a = sum(map(sp.sympify, d["0"].values()))
            h = sum(map(sp.sympify, d["1"].values()))
            hk = sp.sympify(d["HK"])
            expected = ref.pop(key(d), None)
            if expected is not None:
                assert (
                    sp.expand(a - sum(map(sp.sympify, expected["BMHV"].values()))) == 0
                )
                assert sp.expand(hk - sp.sympify(expected["HK"])) == 0
                matched += 1
            else:
                assert not hk and sp.expand(a) == 0
            if not expected and d["0"]:
                assert len(d["0"]) == 2 and {s.split()[0] for s in d["0"]} == {
                    "DS",
                    "DB",
                }
                cancelled += 1
            if not h:
                continue
            assert name in ("f Psi:P", "Psi:P f")
            (_, _, _, _), r = d["network"]
            assert r[:3] == ["r", "P", "x0"]
            slot = "B" if name.startswith("f") else "A"
            if r[3] == slot:
                assert sp.expand(a - hk + 2 * h) == 0
                check(name, d["cell"], -2 * h)
                appeared += 1
            else:
                assert r[4] == slot and hk == 0 and a == 0
                check(name, d["cell"], 2 * h)
                transposed += 1
        assert not ref
    print("constant coefficient equals sterile in", matched, "cells")
    print("DB and DS cancellation in", cancelled, "extra cells")
    print("gluon variation: original", appeared, "transposed", transposed)
    assert appeared == transposed == 4


if __name__ == "__main__":
    run()
