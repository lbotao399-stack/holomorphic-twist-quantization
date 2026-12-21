"""Bare V_{+b} times a completed curvature, through two ordinary powers of g."""

import json
import sys
import numpy as np

from two_site import G, L, A, HERE

T = G.T
MD = T.MD


def graphs(b):
    v = MD.Term(
        [MD.Slot("V", "x")],
        np.array([MD.SIG[mu][0, b] for mu in range(4)]),
        colour=[("d", "x", "A")],
        name=f"V{b}",
    )
    defect = MD.product([v], MD.E_f("B"), "E")
    physical = MD.product([v], MD.f_part("B"), "Vf")
    data = {}
    for order, ext, shift in [
        (1, T.EXT2[:1], 0),
        (1, G.EXT2c[:1], 1),
        (2, T.EXT2, 0),
        (2, G.EXT2c, 1),
    ]:
        key = "".join(t for t, j, colour in ext)
        data[key] = {
            "E": L.run_family(
                defect, L.sequences(T.ORD, order), ext, order, 3 - order + shift
            ),
            "D0": L.run_family(
                physical,
                L.sequences(T.ORD, order - 1, extra=T.D0),
                ext,
                order,
                3 - order + shift,
            ),
        }
    return data


if __name__ == "__main__":
    for b in (0, 1):
        data = graphs(b)
        for key, block in data.items():
            for family in ("E", "D0"):
                total, one, two = A.load_total(block[family])
                print(
                    b,
                    key,
                    family,
                    len(block[family]),
                    len(one),
                    len(two),
                    total,
                    flush=True,
                )
        path = HERE / f"vf{b}.json"
        if "--save" in sys.argv:
            path.write_text(json.dumps(data, indent=1) + "\n")
        else:
            assert json.loads(path.read_bytes()) == data
