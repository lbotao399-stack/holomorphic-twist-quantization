"""Lane W2 session 2: exact linear algebra with INDEPENDENT right-hand sides.

w2lin.solve_conditions reduces [A | b_1 ... b_r] jointly, so a pivot in the column of b_k removes the component of every later
b_l along it: when b_k is inconsistent, the consistency of b_l (l > k) is tested only modulo b_k.  Here the pivots are restricted
to the unknown columns; every right-hand side is reduced by the same row operations and tested on its own (rows with zero
unknown part).  Exact over Q via one prime + rational reconstruction (w2lin), cross-checked at a second prime."""
from fractions import Fraction
import numpy as np
import w2lin as WL

P1 = WL.P
P2 = 2147483629


def rref_restricted(A, npiv, p):
    A = A.copy() % p
    m, n = A.shape
    piv = []
    r = 0
    for c in range(npiv):
        if r >= m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        col = A[:, c].copy(); col[r] = 0
        rows = np.nonzero(col)[0]
        if len(rows):
            f = col[rows][:, None]
            A[rows] = (A[rows] - (f * A[r][None, :]) % p) % p
        piv.append(c)
        r += 1
    return A, piv


def _build(rows, rhs_list, ncol, p):
    m = len(rows); nr = len(rhs_list)
    A = np.zeros((m, ncol + nr), dtype=np.int64)
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            if v:
                A[i, j] = WL.to_mod(v, p)
        for k, rh in enumerate(rhs_list):
            if rh[i]:
                A[i, ncol + k] = WL.to_mod(rh[i], p)
    return A


def solve_sep(rows, rhs_list, ncols_elim, names_keep, second_prime=True):
    """as w2lin.solve_conditions, every rhs tested independently.  Returns consistent (per rhs), the residual rows (per rhs:
    number of nonzero entries outside the rank), conditions on the kept unknowns (only meaningful for consistent rhs)."""
    ncol = ncols_elim + len(names_keep)
    nr = len(rhs_list)
    out = {}
    for p in ((P1, P2) if second_prime else (P1,)):
        A = _build(rows, rhs_list, ncol, p)
        R, piv = rref_restricted(A, ncol, p)
        rk = len(piv)
        cons = [not np.any(R[rk:, ncol + k]) for k in range(nr)]
        nbad = [int(np.count_nonzero(R[rk:, ncol + k])) for k in range(nr)]
        conds = []
        if p == P1:
            for i, c in enumerate(piv):
                if c >= ncols_elim:
                    coeffs = {names_keep[j - ncols_elim]: WL.ratrec(R[i, j], p) for j in range(ncols_elim, ncol) if R[i, j]}
                    rh = [WL.ratrec(R[i, ncol + k], p) if cons[k] else None for k in range(nr)]
                    conds.append((coeffs, rh))
        out[p] = {'consistent': cons, 'n_inconsistent_rows': nbad, 'rank': rk,
                  'rank_aux': sum(1 for c in piv if c < ncols_elim), 'conditions': conds}
    res = out[P1]
    if second_prime:
        res['second prime agrees'] = (out[P2]['consistent'] == res['consistent'] and out[P2]['rank'] == res['rank']
                                      and out[P2]['rank_aux'] == res['rank_aux'])
    res['rows'] = len(rows); res['cols'] = ncol
    return res


def nullspace_rational(M, p=P1):
    """exact null space of a rational matrix M (list of lists of Fractions) by mod-p RREF + rational reconstruction;
    returns a list of rational vectors (checked exactly)."""
    m = len(M); n = len(M[0]) if m else 0
    A = np.zeros((m, n), dtype=np.int64)
    for i, r in enumerate(M):
        for j, v in enumerate(r):
            if v:
                A[i, j] = WL.to_mod(v, p)
    R, piv = rref_restricted(A, n, p)
    free = [j for j in range(n) if j not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for i, c in enumerate(piv):
            if R[i, f]:
                v[c] = -WL.ratrec(R[i, f], p)
        basis.append(v)
    for v in basis:
        for r in M:
            s = sum((a * b for a, b in zip(r, v) if a and b), Fraction(0))
            assert s == 0, 'null vector check failed'
    return basis, len(piv)
