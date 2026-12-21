"""Check orbit sums, a crossed determinant, and its one-fermion primitive."""

from collections import defaultdict
from pencil import companion, diagonal_check, lift, matrices, sp
from quotient import Quotient, eliminate


def residual(Q, fields, x):
    variables = sum((list(v) for v in fields), [])
    z = sp.Poly(x, *variables)
    bits = defaultdict(dict)
    for powers, coeff in z.terms():
        assert coeff.is_Integer
        if not coeff:
            continue
        m = tuple(i for i, n in enumerate(powers) for _ in range(n))
        bits[Q.grade(m)][m] = int(coeff)
    for (u, w), row in bits.items():
        assert not eliminate(Q.basis(u, w), row)
    return sum(len(row) for row in bits.values())


def test_primitive():
    f = matrices(2)
    a, b, c, d = f
    M = sp.Matrix.vstack(sp.Matrix.hstack(a * c * a, b), sp.Matrix.hstack(a, b * d * b))
    C = companion(f, [(1, (2, 2, 1, 1)), (-1, (1, 1, 0, 0))], 2)
    delta = sp.expand(M.det(method="berkowitz") - C.det(method="berkowitz"))
    Q = Quotient(2)
    n = residual(Q, f, delta)
    assert n == 96
    k = sp.Symbol("k", nonzero=True)
    W = (4 * sp.pi / k) * (a * c * b * d - a * d * b * c).trace()
    # Q psi is minus the trace-dual cyclic derivative.
    qpsi = sp.Matrix(2, 2, lambda i, j: -sp.diff(W, a[j, i]))
    assert qpsi.applyfunc(sp.expand) == (
        -(4 * sp.pi / k) * (c * b * d - d * b * c)
    ).applyfunc(sp.expand)
    primitive = k / (4 * sp.pi) * a.det() * b.det() * (a * qpsi).trace()
    assert sp.expand(delta - primitive) == 0
    assert sp.expand(delta + primitive) != 0
    print(
        "rank 2 crossed determinant, raw terms / F-term residue / Ward residue", n, 0, 0
    )

    # For any rank the directional derivative of det is valid on singular matrices.
    for r in range(1, 6):
        for case in range(3):
            a, b, c, d = [
                sp.Matrix(
                    r,
                    r,
                    lambda i, j: (
                        (t + 2) * (i + 1)
                        + (i + 2) * (j + 3) ** 2
                        + 3 * t * j
                        + t * i * j
                    )
                    % 11
                    - 5,
                )
                for t in range(1, 5)
            ]
            if case == 1:
                a[0, :] = sp.zeros(1, r)
            elif case == 2:
                a, b = sp.eye(r), sp.eye(r)
                c, d = sp.eye(r), sp.eye(r)
            M = sp.Matrix.vstack(
                sp.Matrix.hstack(a * c * a, b), sp.Matrix.hstack(a, b * d * b)
            )
            C = sp.Matrix.vstack(
                sp.Matrix.hstack(-b, a * c * a * d * b), sp.Matrix.hstack(-b, a)
            )
            delta = M.det() - C.det()
            z = sp.Symbol("z")
            X = a * d * b * c - sp.eye(r)
            change = a * (c * b * d - d * b * c)
            tangent = ((X + z * change).adjugate() * change).trace()
            assert delta == a.det() * b.det() * sp.integrate(tangent, (z, 0, 1))
    print("rank 1 through 5, determinant integral including singular endpoints", 15)


def test_orbits():
    groups = [
        [(2, 0, 0, 0), (0, 2, 0, 0)],
        [(2, 0, 0, 0), (2, 0, 0, 0)],
        [(2, 1, 0, 1), (0, 2, 0, 0)],
        [(1, 1, 0, 1), (1, 1, 1, 0)],
        [(1, 1, 1, 1), (1, 0, 1, 0)],
        [(0, 0, 0, 2), (1, 0, 2, 1), (0, 1, 2, 1)],
        [(1, 1, 1, 0), (1, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0)],
        [(2, 1, 0, 0), (1, 2, 0, 0), (1, 2, 0, 0)],
        [(0, 0, 0, 0)] * 4,
        [(1, 1, 1, 0)],
    ]
    for group in groups:
        diagonal_check(group)
    f = matrices(2)
    a, b, _, _ = f
    assert (
        sp.expand(
            lift(f, groups[0]) - (a.adjugate() * b).trace() ** 2 + 2 * a.det() * b.det()
        )
        == 0
    )
    assert sp.expand(lift(f, groups[1]) - a.det() ** 2) == 0
    for group in groups[2:5]:
        residual(Quotient(2), f, lift(f, group) - lift(f, group, True))
    print("diagonal and frame checks in both path orders", 4 * len(groups))
    print("double determinant orbit and repeated-word multiplicities", 2)


if __name__ == "__main__":
    test_orbits()
    test_primitive()
