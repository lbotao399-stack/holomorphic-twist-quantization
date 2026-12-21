"""Parity pruning against the complete historical tensor product."""

import numpy as np
from fp import FPEngine, PT, angular_product, uv_outer


def check():
    rng = np.random.default_rng(268)
    engine = FPEngine(1, nx=2)

    def factor(axes):
        entries = {}
        for _ in range(4):
            k = [0] * 4
            for _ in range(int(rng.integers(0, 3))):
                k[int(rng.integers(0, 4))] += 1
            e = [0] * len(engine.zero_e)
            e[int(rng.integers(0, 6))] = 1
            shape = (2,) * len(axes)
            x = rng.integers(-2, 3, shape) + 1j * rng.integers(-2, 3, shape)
            entries[0, tuple(k), tuple(e)] = x
        return PT(axes, entries)

    checks = kept = 0
    for n in range(2, 6):
        engine.nl = n
        for _ in range(12):
            cells = [
                factor(["a", "b"]),
                factor(["b", "c"]),
                factor([]),
                factor(["c", "a", "d"]),
                factor(["d", "e"]),
            ]
            last = factor(["gen"])
            total = cells[0]
            for x in cells[1:]:
                total = engine.mul(
                    total, x, [(a, a) for a in total.axes if a in x.axes]
                )
            for r in range(0, 2 * n, 2):

                def average(A):
                    u = uv_outer(engine, A, last, r, ["e", "gen"]) if A else {}
                    return {k: v for k, v in u.items() if np.any(v)}

                dense = average(total)
                got = average(angular_product(cells, last, 2 * n - 4 - r))
                assert dense.keys() == got.keys()
                assert all(np.array_equal(got[k], v) for k, v in dense.items())
                checks += 1
                kept += len(dense)
    assert kept
    print(
        checks,
        "angular tensor comparisons,",
        kept,
        "nonzero coefficients, exact array equality",
    )


if __name__ == "__main__":
    check()
