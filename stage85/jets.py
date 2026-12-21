"""Two point contractions from the same physical component matrices."""

from functools import lru_cache
from pathlib import Path
import sys

import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage81"))
from lines import components, Q  # noqa: E402

derivatives = s.symbols("plus0 plus1 minus0 minus1")
momenta = s.Matrix(
    [Q[0] + s.I * Q[3], s.I * Q[1] + Q[2], s.I * Q[1] - Q[2], Q[0] - s.I * Q[3]]
)
change = dict(zip(Q, momenta.jacobian(Q).inv() * s.Matrix(derivatives)))


@lru_cache(None)
def powers(w, degrees=(3, 3, 1, 1)):
    if w < 0:
        return ()
    if not degrees:
        return ((),) if not w else ()
    return tuple(
        (i,) + tail
        for i in range(w // degrees[0] + 1)
        for tail in powers(w - degrees[0] * i, degrees[1:])
    )


def basis(weights, w):
    return [(i, m) for i, v in enumerate(weights) for m in powers(w - v)]


def zero(a):
    left = {k: z for k, v in a.todok().items() if (z := v.expand())}
    assert not left, list(left.items())[:3]


def columns(a, ids):
    return a.extract(range(a.rows), ids)


def rows(a, ids):
    return a.extract(ids, range(a.cols))


def clean(a):
    return a.applyfunc(s.expand)


def contract(d):
    """Choose free representatives only. No supersymmetry input enters this solve."""
    zero(d * d)
    one = s.SparseMatrix.eye(d.rows)
    src = d.rref()[1]
    dst = columns(d, src).T.rref()[1]
    if not src:
        return one, one, d
    h0 = columns(one, src) * d.extract(dst, src).inv() * rows(one, dst)
    h = clean(h0 * (one - h0 * d))
    proj = clean(one - d * h - h * d)
    i = columns(proj, proj.rref()[1])
    out = i.T.rref()[1]
    p = rows(i, out).inv() * rows(proj, out)
    check(d, i, p, h, s.SparseMatrix.zeros(i.cols))
    return i, p, h


def check(d, i, p, h, q):
    zero(q * q)
    zero(d * i - i * q)
    zero(p * d - q * p)
    zero(p * i - s.SparseMatrix.eye(p.rows))
    zero(d * h + h * d + i * p - s.SparseMatrix.eye(d.rows))
    zero(h * h)
    zero(h * i)
    zero(p * h)


def perturb(i, p, h, delta):
    # Sum the finite series using its actual ghost lowering.
    a = delta
    term = delta
    for _ in range(8):
        term = clean(-term * h * delta)
        if not term.nnz():
            break
        a += term
    else:
        raise AssertionError("No ghost bound")
    return tuple(map(clean, (i - h * a * i, p - p * a * h, h - h * a * h, p * a * i)))


def polynomial(matrix):
    return [
        (i, j, mm, v)
        for (i, j), entry in matrix.todok().items()
        for mm, v in s.Poly(entry.xreplace(change), *derivatives).terms()
        if v
    ]


def jet_map(poly, source, target):
    index = {v: i for i, v in enumerate(target)}
    cols = {}
    for col, (j, m) in enumerate(source):
        cols.setdefault(j, []).append((col, m))
    entries = {}
    for i, j, mm, v in poly:
        for col, m in cols.get(j, ()):
            a = (i, tuple(k + back for k, back in zip(m, mm)))
            entries[index[a], col] = v
    return s.SparseMatrix(len(target), len(source), entries)


def matrices(kind):
    data, d, delta, k = components(kind)
    if kind == "chiral":
        weights = [2, 4, 2, 4, 2, 3, 3, 4]
        retained = [4, 3, 3, 6, 2, 5, 5, 4]
        T = s.eye(16)
    else:
        weights = [1, 1, 3, 3, 4, 2, 3, 3, 4, 0, 4, 4]
        retained = [8, 2, 7, 7, 1, 1, 6, 0]
        # Homogeneous connection slots. Transport the dual frame as well.
        V = s.Matrix([[1, 0, 1, 0], [0, 1, 0, 1], [0, s.I, 0, -s.I], [-s.I, 0, s.I, 0]])
        T = s.diag(V, s.eye(8), V.inv().T, s.eye(8))
    inv = T.inv()
    weights += [8 - i for i in weights]
    a, b = data["iota"], data["pi"]
    m = b * data["M"] * a
    maps = tuple(
        map(
            polynomial,
            (inv * d * T, inv * delta * T, inv * a, b * T, inv * data["h"] * T, m),
        )
    )
    return weights, retained, maps


def sector(kind, tables, w):
    weights, retained, maps = tables
    full = basis(weights, w)
    hol = basis(retained, w)
    d, delta, j, p, h, m = [
        jet_map(poly, src, tgt)
        for poly, src, tgt in zip(
            maps, (full, full, hol, full, full, hol), (full, full, full, hol, full, hol)
        )
    ]
    if kind == "vector" and w == 0:
        # i_w c_{23}=-w, with w constant. Do not add any w derivatives.
        assert len(full) == len(hol) == 1
        d = m = s.SparseMatrix([[0, 0], [-1, 0]])
        delta = h = s.SparseMatrix.zeros(2)
        j = p = s.SparseMatrix.eye(2)

    total = d + delta
    check(total, j, p, h, m)
    i0, p0, h0 = contract(d)
    a, b, k, q = perturb(i0, p0, h0, delta)
    check(total, a, b, k, q)
    e, f, back = contract(m)
    c = clean(j * e)
    r = clean(f * p)
    z = clean(h + j * back * p)
    check(total, c, r, z, s.SparseMatrix.zeros(c.cols))
    forward = clean(r * a)
    reverse = clean(b * c)
    left = clean(b * z * a)
    right = clean(r * k * c)
    zero(forward * q)
    zero(q * reverse)
    zero(reverse * forward + q * left + left * q - s.SparseMatrix.eye(q.rows))
    zero(forward * reverse - s.SparseMatrix.eye(r.rows))
    # The ranks agree with the plus-jet Hilbert series, including weight zero.
    expected = sum(
        len(powers(w - i, (3, 3)))
        for i in ((2, 4) if kind == "chiral" else (6, 0) if w else (6,))
    )
    assert r.rows == expected, (kind, w, expected, r.rows)
    if kind == "chiral" and w == 4:

        def ket(i):
            return s.SparseMatrix.eye(d.rows)[:, full.index((i, (0,) * 4))]

        completed = ket(1) + s.I * s.sqrt(2) * ket(15)
        zero(total * completed)
        zero(a * b * ket(1) - completed)
        zero(3 * r * ket(1) - r * completed)
        zero(r * completed - r[:, full.index((1, (0,) * 4))] * 3)
        assert (r * ket(1)).nnz() == 1
    return (
        total.rows,
        q.rows,
        c.cols,
        forward.nnz(),
        reverse.nnz(),
        left.nnz(),
        right.nnz(),
    )


def test():
    for kind in ("chiral", "vector"):
        tables = matrices(kind)
        stats = [sector(kind, tables, w) for w in range(9)]
        print(kind, "weights 0..8, BV / physical / relative / F / G / left / right")
        print(*stats)
        print(
            "free chain and side conditions, transferred charge and both homotopies: zero"
        )
    print(
        "psi_+ lifted with bar_F dual, bare bottom coefficient 1/3, completed coefficient 1"
    )


if __name__ == "__main__":
    test()
