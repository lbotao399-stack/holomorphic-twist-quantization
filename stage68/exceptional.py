"""Elementary cancellations for branches without an ordinary scalar or ghost end."""

from arms import (
    I,
    L,
    Y1,
    Y2,
    YB,
    Matrix,
    parameters,
    ordinary,
    physical,
    uncut,
    cut,
    pg,
    assert_zero,
    sqrt2,
    clean,
    sp,
    det,
    block,
    tensor,
)
from vertices import slash, conversion
from action import u
from action import vector


def check():
    p, s, k = map(parameters, "psk")
    X, _ = ordinary(p)
    Z, _ = ordinary(s)
    assert not sp.expand((X * YB * Z.T)[0] + det(p, s))
    assert_zero(conversion(L(p), L(s)))
    print(
        "Two input-only arms give minus their minor. Two unmarked ghost currents give zero."
    )

    # The barred scalar and an extra outward ghost meet at the undotted Yukawa.
    def extra(r):
        return I * L(p) * Y1 * physical(-r) / 2

    y = extra(s)
    assert_zero(y - tensor(Matrix([[0, 0, *block(s)]]), u * slash(p)) / sqrt2)
    v = uncut(k)
    assert_zero(y * pg(v) * physical(k - s) + I * det(s, k) * extra(s - k))
    assert_zero(X * YB * y.T)
    # At a later marked vector the cancellation is already a row identity.
    op = cut(k) * Y2
    act = vector(k - s, k, v)
    assert_zero(op + act)
    assert any(clean(op * y.T))
    print(
        "Excess ghost carries one slash. Later operator and action marks cancel before gluing."
    )
    assert_zero(X * Y2 * cut(k).T)
    assert_zero(vector(s, k, v) * X.T)
    print("No marked conversion on a single input-only arm")


if __name__ == "__main__":
    check()
