"""Lane W2: exact linear algebra for the class equations (mod-p row reduction + rational reconstruction + exact check).
Systems over Q (complex equations split into real and imaginary parts); several right-hand sides (log components)."""
from fractions import Fraction
import numpy as np

P = 2147483587          # prime < 2^31


def _modinv(a, p=P):
    return pow(int(a) % p, p - 2, p)


def to_mod(fr, p=P):
    fr = Fraction(fr)
    return (fr.numerator % p) * _modinv(fr.denominator % p, p) % p


def ratrec(x, p=P):
    """rational reconstruction of x mod p (|num|, den < sqrt(p/2))"""
    x = int(x) % p
    bound = int((p / 2) ** 0.5)
    r0, r1 = p, x
    s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        raise ValueError('rational reconstruction failed')
    return Fraction(r1, s1) if s1 > 0 else Fraction(-r1, -s1)


def rref_mod(A, p=P):
    """A: int64 array (m x n), entries in [0, p).  Returns (R, pivots) reduced row echelon form mod p."""
    A = A.copy() % p
    m, n = A.shape
    piv = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        k = r + nz[0]
        if k != r:
            A[[r, k]] = A[[k, r]]
        inv = _modinv(A[r, c], p)
        A[r] = (A[r] * inv) % p
        col = A[:, c].copy(); col[r] = 0
        rows = np.nonzero(col)[0]
        if len(rows):
            # A[rows] -= col[rows, None] * A[r]  (mod p, avoid overflow by splitting)
            f = col[rows][:, None]
            prod = (f * A[r][None, :]) % p          # entries < 2^31: products < 2^62 fit in int64
            A[rows] = (A[rows] - prod) % p
        piv.append(c)
        r += 1
    return A, piv


def solve_conditions(rows, rhs_list, ncols_elim, names_keep):
    """rows: list of lists of Fractions (length ncols_elim + len(names_keep)); rhs_list: list over right-hand sides of
    lists of Fractions.  Columns [0, ncols_elim) are eliminated (auxiliary unknowns), the last len(names_keep) are the
    kept unknowns.  Returns dict with: consistent (per rhs), conditions: list of (coefficients on kept, rhs values),
    rank information."""
    m = len(rows)
    ncol = ncols_elim + len(names_keep)
    nr = len(rhs_list)
    A = np.zeros((m, ncol + nr), dtype=np.int64)
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            if v:
                A[i, j] = to_mod(v)
        for k, rh in enumerate(rhs_list):
            if rh[i]:
                A[i, ncol + k] = to_mod(rh[i])
    R, piv = rref_mod(A)
    consistent = [True] * nr
    conds = []
    for i, c in enumerate(piv):
        if c >= ncol:
            consistent[c - ncol] = False
            continue
        if c >= ncols_elim:
            coeffs = {names_keep[j - ncols_elim]: ratrec(R[i, j]) for j in range(ncols_elim, ncol) if R[i, j]}
            rh = [ratrec(R[i, ncol + k]) for k in range(nr)]
            conds.append((coeffs, rh))
    # rows of R with all-zero coefficient part but nonzero rhs are captured by pivots >= ncol
    rank_elim = sum(1 for c in piv if c < ncols_elim)
    return {'consistent': consistent, 'conditions': conds, 'rank_aux': rank_elim, 'rank': sum(1 for c in piv if c < ncol),
            'rows': m, 'cols': ncol}


def lstsq_check(rows, rhs, tol=1e-8):
    A = np.array([[float(x) for x in r] for r in rows])
    b = np.array([float(x) for x in rhs])
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    res = A @ x - b
    return float(np.abs(res).max()), x
