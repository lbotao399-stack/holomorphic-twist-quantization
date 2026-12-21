"""Curved transfer and the stationary projection before imposing invariance."""

from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage43" / "tests"))
import check_transfer as t  # noqa: E402


def check():
    # Four retained coordinates. Two complements with different free counts.
    par = [0, 1, 0, 1, 0, 1, 1, 0]
    d = t.Series(t.matrix(8, (5, 4, 1), (7, 6, 1)))
    h = t.Series(d[0].T)
    rev = t.Series(t.matrix(8, (4, 5, 2), (6, 7, 3)))
    i = t.Series(sp.eye(8)[:, :4])
    p = t.Series(sp.eye(8)[:4, :])
    delta = t.Series(
        sp.zeros(8),
        sp.Matrix(
            8,
            8,
            lambda j, k: ((13 * j + 7 * k + j * k) % 9 - 4) if par[j] != par[k] else 0,
        ),
    )
    total = d + delta
    curv = total * total
    a = (t.unit(8) + h * delta).inv()
    b = (t.unit(8) + delta * h).inv()
    J, P, H = a * i, p * b, h * b
    q = P * total * J
    rate = total * rev + rev * total
    zero = t.Series(sp.zeros(8))
    assert P * J == p * J == P * i == t.unit(4)
    assert H * rate == rev and rate * H == rev
    assert rate * J == zero * i and P * rate == p * zero
    assert H * H == H * J * p == i * P * H == zero
    assert P * total * H == p * zero and H * total * J == zero * i
    assert q == p * total * J
    assert q * q == P * curv * J
    assert total * J - J * q == H * curv * J
    assert P * total - q * P == P * curv * H
    assert t.unit(8) - J * P == total * H + H * total - H * curv * H
    controls = (H * curv * J, P * curv * H, P * curv * J, H * curv * H)
    print(
        "open transfer, two complementary counts, nonzero curvature through order", t.N
    )
    for name, row in zip(("section", "projection", "square", "homotopy"), controls):
        assert any(row.nonzero())
        print(name, row.nonzero())
    # Constant term at infinity on the positive-rate sector means its
    # resolvent at zero has no pole. Test that the inverse also gives H.
    identity = t.unit(8)
    reg = rate + J * P
    inv0 = t.Series(reg[0].inv())
    inv = (inv0 * reg).inv() * inv0
    assert inv * reg == reg * inv == identity
    assert rev * inv == inv * rev == H
    print("reverse times integrated complementary evolution equals H")


if __name__ == "__main__":
    check()
