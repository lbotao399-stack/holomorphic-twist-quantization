"""Detect d_2 and obtain its coefficient on a simple invariant generator."""

from fractions import Fraction as Q
from itertools import product
import sys

from paired import J, pages
from quotient import basis, column, data, derivation
from sparse import dot, solve


def target():
    # Component order is unreversed, c^1 c^2 = -H_01 H_10.
    A, B, C = [J.letter("F", 2 - i, i) for i in range(3)]
    h3, h2, h1, h0 = [J.letter("H", 3 - i, i) for i in range(4)]
    top = pages.prod(*pages.C, *([pages.F] * 4))
    psi1 = J.add(J.times(C, h3), pages.scale(-2, J.times(B, h2)), J.times(A, h1))
    psi2 = J.add(J.times(C, h2), pages.scale(-2, J.times(B, h1)), J.times(A, h0))
    disc = J.add(J.times(A, C), J.neg(J.times(B, B)))
    form = J.add(J.times(h3, h0), pages.scale(-3, J.times(h2, h1)))
    return J.neg(J.times(top, J.add(J.times(psi1, psi2), J.times(disc, form))))


def spinor():
    # Rebuild the same object from X and W. For the comparison evaluate
    # X = -2 F, Wbar = H/(2i). Keep the two factors of 1/(2i) outside.
    def eps(i, j):
        return j - i

    def dx(i, j):
        return pages.scale(-2, J.letter("F", 2 - i - j, i + j))

    def w(i, j, k):
        return J.letter("H", 3 - i - j - k, i + j + k)

    def pair(i):
        return J.add(
            *(
                pages.scale(eps(j, idx) * eps(k, r), J.times(dx(j, k), w(i, idx, r)))
                for j, k, idx, r in product(range(2), repeat=4)
            )
        )

    norm = J.add(
        *(
            pages.scale(eps(i, k) * eps(j, idx), J.times(dx(i, j), dx(k, idx)))
            for i, j, k, idx in product(range(2), repeat=4)
        )
    )
    scalar = J.add(
        *(
            pages.scale(
                eps(i, r) * eps(j, s) * eps(k, t), J.times(w(i, j, k), w(r, s, t))
            )
            for i, j, k, r, s, t in product(range(2), repeat=6)
        )
    )
    # ( -2 )^4 * ( -2 )^2 / ( 2i )^2 = -16, so X^4 times the physical
    # bracket of the two Hessian contractions below equals 16 T.
    body = J.add(J.times(pair(0), pair(1)), pages.scale(Q(1, 4), J.times(norm, scalar)))
    X = pages.scale(-2, pages.F)
    return pages.scale(Q(-1, 64), pages.prod(*pages.C, *([X] * 4), body))


def certify(z, other):
    T = target()
    assert T == spinor() and len(T) == 8 and not derivation(T)
    print("target terms", len(T), "including spinor conversion", flush=True)
    columns = [(m, column(m)) for m in basis(6, 3, 4)]
    universe = set(basis(6, 4, 4))
    assert len(columns) == 2240 and len(universe) == 5262 and T.keys() <= universe
    for m, c in columns:
        assert c == pages.hd({m: 1}) and c.keys() <= universe
    print(
        "two differential implementations agree on all columns",
        len(columns),
        flush=True,
    )
    ok, _, row = solve(columns, z)
    assert not ok and dot(z, row) == 1
    assert all(not dot(c, row) for m, c in columns)
    factor = dot(T, row)
    print(
        "annihilator support",
        len(row),
        "on target",
        factor,
        "on both lifts",
        dot(z, row),
        dot(other, row),
        flush=True,
    )
    assert factor == Q(32, 105)
    for v in (z, other):
        assert not derivation(v) and v.keys() <= universe and dot(v, row) == 1
        # The coefficient is computed by the separating row. Check exactness
        # after subtraction with an independent right hand side, and multiply back.
        rem = J.add(v, pages.scale(-1 / factor, T))
        ok, rank, primitive = solve(columns, rem, track=False)
        assert ok and derivation(primitive) == rem
        assert pages.hd(primitive) == rem
        print(
            "rank",
            rank,
            "coefficient",
            1 / factor,
            "primitive terms",
            len(primitive),
            flush=True,
        )
    return row


if __name__ == "__main__":
    from pathlib import Path
    import json

    row = certify(data(sys.argv[1]), data(sys.argv[1], "alternate"))
    packed = [[m, str(c)] for m, c in sorted(row.items())]
    text = json.dumps(packed, separators=(",", ":")) + "\n"
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(text)
    else:
        assert text == Path(__file__).with_name("row.json").read_text()
