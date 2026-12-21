"""Run the low-degree identities and freshly regenerate the V f data."""

import json

import numpy as np

import two_site as d
import completion
import identities
import connection
import covariant
from ghost_min import projected_fit


def ranks():
    for name in ("A", "B"):
        data = json.loads((d.G.OUT / f"min_{name}0.json").read_bytes())
        assert data["minimal_sets"] == [["L8"]]
        assert data["types"]["L8"]["rank_mod_image"] == 6
        for k in ("L3", "L5"):
            assert data["types"][k] == {
                "rank_mod_image": 0,
                "resid": data["obstruction_norm"],
            }
    # Treat an entire block at machine precision as zero. Keep a real direction.
    cols = np.eye(4, dtype=complex)
    y = np.array([1, 2, 0, 0], dtype=complex)
    assert projected_fit(cols * np.finfo(float).eps, y, 1) == (0, np.linalg.norm(y))
    assert projected_fit(cols[:, :1], y, 1) == (1, 2)
    try:
        projected_fit(cols * 1e-9, y, 1)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("rank without a singular value gap")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    ranks()
    d.trees.check()
    completion.check()
    kappa = d.check("0", 0, d.inputs("0", 0))
    for b in (0, 1):
        identities.check(b)
        assert connection.graphs(b) == json.loads((d.HERE / f"vf{b}.json").read_bytes())
        covariant.check(b)
        for word in ("A", "B"):
            d.check(word, b, d.inputs(word, b), kappa)


if __name__ == "__main__":
    main()
