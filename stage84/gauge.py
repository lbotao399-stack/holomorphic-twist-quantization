"""Polynomial two-parameter gauges on the physical heat blocks."""

import sys
from pathlib import Path
import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage45"))
from lines import check as zero, exact, q2, rev, seg, t  # noqa: E402

from manuscript_free import source  # noqa: E402

r = s.Symbol("r")


def square(name):
    first, second = seg(name)
    data, M, G, K, _, B0, _ = first
    P = data["Pi"]
    h, H = data["h"], data["GH"]
    X = -G.diff(t)
    A = exact(G.subs(t, 1) - H)
    Ah = q2 * h
    J = Ah - A
    signs = s.diag(*[(-1) ** j for j in data["par"]])
    n = M.cols
    eye = s.eye(n)
    affine = exact(G + r * J)
    assert len(exact(affine**2).todok()) == (40 if name == "vector" else 0)
    if name == "vector":
        Y = exact(h * X)
        zero(Y * H - A * Y)
        zero(Y * data["PiB"])
        zero(Y.T * K * rev(M * Y))
        zero(M * Y - Y * M - X * P)
        # Nonzero part of Y is supported on the A multiplet.
        # In the ordering of stage23/manuscript_free.py: c 7,
        # V_- 4,5, lambda_- 1. Assign the dual degrees as well.
        deg = (2, 2, 1, 1, 1, 1, 0, 0)
        weight = s.diag(*[(1 - r) ** j for j in deg])
        Z = exact(data["iota"] * weight * data["pi"])
        zero(Z * H - (1 - r) * H * Z)
        Y = exact(Y * Z)
        inward = exact(M * Y - Y * M)
        outward = exact(K * rev(inward.T * K) * signs)
        mixed = exact(inward + outward)
        ac = exact(A + r * J)
        zero(mixed.subs(r, 0) - X)
        zero(Y * H - ac * Y)
        zero(ac * inward + inward * H)
        zero(inward * outward)
        zero(outward * inward)
        gauge = exact(H + ac + (1 - t) * mixed)
    else:
        zero(J)
        gauge = G
    zero(gauge.subs(r, 0) - G)
    zero(gauge.subs(t, 1) - second[2].subs(t, r))
    degree = s.diag(*source.matrices(source.model(name))[3])
    zero(degree * gauge - gauge * degree + gauge)
    zero(gauge * gauge)
    zero(M * gauge + gauge * M - q2 * eye)
    line = exact(-gauge.T * K)
    zero(line.T - signs * rev(line))
    print(name, "polynomial gauge: G^2 = 0, heat and pairing residuals zero")
    return data, M, K, gauge, B0, second[5].subs(t, r)


if __name__ == "__main__":
    for name in ("chiral", "vector"):
        square(name)
