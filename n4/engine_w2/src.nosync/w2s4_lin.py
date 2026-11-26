"""Lane W2 session 4: exact linear algebra over Q(i) by reduction modulo primes p = 1 mod 4 (embeddings i -> +I, -I), with
INDEPENDENT right-hand sides (pivots restricted to the unknown columns, every rhs reduced by the same row operations and tested on
its own), memory-bounded in-place forward elimination (int64, p < 2^31, row chunks).

A complex system  sum_j A_ij z_j = b_i  over Q(i) (entries (Fraction re, Fraction im)) is reduced at (p, +I) and (p, -I); the
reduced row echelon data of the kept unknowns (conditions) are reconstructed in Q(i): a = (x_+ + x_-)/2, b = (x_+ - x_-)/(2I),
rational reconstruction of a and b.  A second prime repeats the reduction (ranks, consistency, conditions must agree).
Equivalence: the real/imaginary split of w2lin2 (unknowns z = x + iy, both real) is the realification of the same Q(i)-linear
system, so consistency and the solution set agree; conditions are Q(i)-linear (real conditions appear with real coefficients)."""
from fractions import Fraction
import numpy as np

PRIMES = {2147483629: 1518275076, 2147483549: 895500278}
P1, P2 = 2147483629, 2147483549


def ratrec(x, p):
    x = int(x) % p
    bound = int((p / 2) ** 0.5)
    r0, r1 = p, x
    s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        raise ValueError('ratrec failed')
    return Fraction(r1, s1) if s1 > 0 else Fraction(-r1, -s1)


def fr_mod(fr, p):
    fr = Fraction(fr)
    return (fr.numerator % p) * pow(fr.denominator % p, p - 2, p) % p


def c_mod(z, p, I):
    """(Fraction re, Fraction im) -> re + im I mod p"""
    re, im = z
    a = fr_mod(re, p) if re else 0
    b = fr_mod(im, p) if im else 0
    return (a + b * I) % p


def build(rows, ncol, p, I):
    """rows: list of dicts {col: (re, im)} or dense lists of (re, im); returns int64 matrix"""
    m = len(rows)
    A = np.zeros((m, ncol), dtype=np.int64)
    for i, r in enumerate(rows):
        it = r.items() if isinstance(r, dict) else enumerate(r)
        for j, z in it:
            if z[0] or z[1]:
                A[i, j] = c_mod(z, p, I)
    return A


def forward(A, npiv, p, chunk=512):
    """in-place forward elimination with pivots among the first npiv columns; returns pivot list [(row, col)]"""
    m, n = A.shape
    piv = []
    r = 0
    for c in range(npiv):
        if r >= m:
            break
        col = A[r:, c]
        nz = np.flatnonzero(col)
        if len(nz) == 0:
            continue
        k = r + int(nz[0])
        if k != r:
            A[[r, k]] = A[[k, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv) % p
        below = r + 1 + np.flatnonzero(A[r + 1:, c])
        prow = A[r, c:]
        for s in range(0, len(below), chunk):
            rr = below[s:s + chunk]
            f = A[rr, c][:, None]
            A[rr, c:] = (A[rr, c:] - (f * prow[None, :]) % p) % p
        piv.append((r, c))
        r += 1
    return piv


def solve(rows, rhs_list, n_elim, names_keep, primes=(P1, P2), holdout=None):
    """rows: complex equations over the unknowns (first n_elim eliminated, then the kept ones); rhs_list: list of rhs vectors
    (one per channel), each a list of (re, im).  Returns rank data, per-rhs consistency, the conditions on the kept unknowns
    (reduced row echelon form, Q(i) coefficients) for the consistent rhs."""
    nk = len(names_keep)
    ncol = n_elim + nk
    nr = len(rhs_list)
    res = {}
    for p in primes:
        I = PRIMES[p]
        per = {}
        for sg in (1, -1):
            Ie = I if sg == 1 else (p - I) % p
            m = len(rows)
            A = np.zeros((m, ncol + nr), dtype=np.int64)
            Ab = build(rows, ncol, p, Ie)
            A[:, :ncol] = Ab
            del Ab
            for k, rh in enumerate(rhs_list):
                for i, z in enumerate(rh):
                    if z[0] or z[1]:
                        A[i, ncol + k] = c_mod(z, p, Ie)
            piv = forward(A, ncol, p)
            rk = len(piv)
            rk_aux = sum(1 for (_, c) in piv if c < n_elim)
            cons = [not np.any(A[rk:, ncol + k]) for k in range(nr)]
            nbad = [int(np.count_nonzero(A[rk:, ncol + k])) for k in range(nr)]
            # kept block: rows whose pivot is a kept column; reduce to RREF inside the kept block (+ rhs)
            krows = [r for (r, c) in piv if c >= n_elim]
            K = A[krows][:, n_elim:].copy() if krows else np.zeros((0, nk + nr), dtype=np.int64)
            kp = [c - n_elim for (r, c) in piv if c >= n_elim]
            for a, ca in enumerate(kp):                     # back substitution (rows already normalised)
                for b_ in range(a):
                    f = int(K[b_, ca])
                    if f:
                        K[b_] = (K[b_] - f * K[a]) % p
            per[sg] = {'rank': rk, 'rank_aux': rk_aux, 'consistent': cons, 'n_bad': nbad, 'K': K, 'kp': kp}
            del A
        res[p] = per
    p0 = primes[0]
    a, b = res[p0][1], res[p0][-1]
    out = {'rank': a['rank'], 'rank_aux': a['rank_aux'], 'consistent': a['consistent'], 'n_inconsistent_rows': a['n_bad'],
           'embeddings agree': a['rank'] == b['rank'] and a['consistent'] == b['consistent'] and a['kp'] == b['kp'],
           'rows': len(rows), 'cols': ncol}
    if len(primes) > 1:
        q = res[primes[1]][1]
        out['second prime agrees'] = (q['rank'] == a['rank'] and q['rank_aux'] == a['rank_aux'] and q['consistent'] == a['consistent']
                                      and q['kp'] == a['kp'])
    # reconstruction of the kept-block RREF in Q(i)
    I = PRIMES[p0]
    inv2 = pow(2, p0 - 2, p0); inv2I = pow(2 * I % p0, p0 - 2, p0)
    conds = []
    if a['kp'] == b['kp']:
        for row in range(len(a['kp'])):
            coeffs = {}
            for j in range(nk):
                xp, xm = int(a['K'][row, j]), int(b['K'][row, j])
                if xp == 0 and xm == 0:
                    continue
                re = ratrec((xp + xm) * inv2 % p0, p0); im = ratrec((xp - xm) * inv2I % p0, p0)
                coeffs[names_keep[j]] = (re, im)
            rh = []
            for k in range(nr):
                if not a['consistent'][k]:
                    rh.append(None); continue
                xp, xm = int(a['K'][row, nk + k]), int(b['K'][row, nk + k])
                rh.append((ratrec((xp + xm) * inv2 % p0, p0), ratrec((xp - xm) * inv2I % p0, p0)))
            conds.append((coeffs, rh))
    out['conditions'] = conds
    if len(primes) > 1 and a['kp'] == res[primes[1]][1]['kp']:
        # the reconstructed conditions must reduce to the second-prime data
        p1 = primes[1]; I1 = PRIMES[p1]; q = res[p1][1]
        ok = True
        for row, (coeffs, rh) in enumerate(conds):
            for j in range(nk):
                z = coeffs.get(names_keep[j], (Fraction(0), Fraction(0)))
                if c_mod(z, p1, I1) != int(q['K'][row, j]) % p1:
                    ok = False
            for k in range(nr):
                if rh[k] is not None and c_mod(rh[k], p1, I1) != int(q['K'][row, nk + k]) % p1:
                    ok = False
        out['conditions reproduced at the second prime'] = ok
    return out


def fmt_c(z):
    re, im = z
    if im == 0:
        return str(re)
    if re == 0:
        return '%si' % im
    return '(%s%s%si)' % (re, '+' if im > 0 else '-', abs(im))


def pretty(conds, chan_names):
    out = []
    for coeffs, rh in conds:
        lhs = ' + '.join('%s %s' % (fmt_c(v), k) for k, v in coeffs.items())
        rr = {chan_names[i]: fmt_c(rh[i]) for i in range(len(rh)) if rh[i] is not None and (rh[i][0] or rh[i][1])}
        out.append('%s = %s' % (lhs, rr if rr else 0))
    return out


# ------------------------------------------------------------------------------------------------ array form (memory bounded)
DSCALE = 720720                     # lcm(1..16): every value used here is an exact Gaussian rational with a denominator dividing it


def to_scaled(Z, D=DSCALE, tol=1e-3):
    """complex ndarray -> (R, I) int64 with Z = (R + i I)/D exactly (asserted to tol)"""
    Z = np.asarray(Z, dtype=complex)
    xr = Z.real * D; xi = Z.imag * D
    R = np.rint(xr); I_ = np.rint(xi)
    err = max(float(np.abs(xr - R).max(initial=0.0)), float(np.abs(xi - I_).max(initial=0.0)))
    assert err < tol, ('to_scaled: not an exact Gaussian rational with denominator | %d (err %.2e)' % (D, err))
    return R.astype(np.int64), I_.astype(np.int64)


def residues(R, I_, p, Ie, D=DSCALE):
    invD = pow(D % p, p - 2, p)
    r = np.mod(R, p); i_ = np.mod(I_, p)
    return ((r + (i_ * Ie) % p) % p * invD) % p


def solve_blocks(blocks, rhs_fr, n_elim, names_keep, primes=(P1, P2), D=DSCALE):
    """blocks: list of (R, I) int64 arrays (rows x ncol, scaled by D) stacked vertically = the unknown part;
    rhs_fr: list over channels of lists of (Fraction re, Fraction im) (one per row).  Same output as solve()."""
    nk = len(names_keep)
    ncol = n_elim + nk
    nr = len(rhs_fr)
    m = sum(b[0].shape[0] for b in blocks)
    res = {}
    for p in primes:
        I = PRIMES[p]
        per = {}
        for sg in (1, -1):
            Ie = I if sg == 1 else (p - I) % p
            A = np.zeros((m, ncol + nr), dtype=np.int64)
            r0 = 0
            for (R, I_) in blocks:
                A[r0:r0 + R.shape[0], :ncol] = residues(R, I_, p, Ie, D)
                r0 += R.shape[0]
            for k, rh in enumerate(rhs_fr):
                for i, z in enumerate(rh):
                    if z[0] or z[1]:
                        A[i, ncol + k] = c_mod(z, p, Ie)
            piv = forward(A, ncol, p)
            rk = len(piv)
            rk_aux = sum(1 for (_, c) in piv if c < n_elim)
            cons = [not np.any(A[rk:, ncol + k]) for k in range(nr)]
            nbad = [int(np.count_nonzero(A[rk:, ncol + k])) for k in range(nr)]
            krows = [r for (r, c) in piv if c >= n_elim]
            K = A[krows][:, n_elim:].copy() if krows else np.zeros((0, nk + nr), dtype=np.int64)
            kp = [c - n_elim for (r, c) in piv if c >= n_elim]
            for a, ca in enumerate(kp):
                for b_ in range(a):
                    f = int(K[b_, ca])
                    if f:
                        K[b_] = (K[b_] - f * K[a]) % p
            per[sg] = {'rank': rk, 'rank_aux': rk_aux, 'consistent': cons, 'n_bad': nbad, 'K': K, 'kp': kp}
            del A
        res[p] = per
    return _finish(res, primes, nk, nr, names_keep, m, ncol)


def _finish(res, primes, nk, nr, names_keep, m, ncol):
    p0 = primes[0]
    a, b = res[p0][1], res[p0][-1]
    out = {'rank': a['rank'], 'rank_aux': a['rank_aux'], 'consistent': a['consistent'], 'n_inconsistent_rows': a['n_bad'],
           'embeddings agree': a['rank'] == b['rank'] and a['consistent'] == b['consistent'] and a['kp'] == b['kp'],
           'rows': m, 'cols': ncol}
    if len(primes) > 1:
        q = res[primes[1]][1]
        out['second prime agrees'] = (q['rank'] == a['rank'] and q['rank_aux'] == a['rank_aux'] and q['consistent'] == a['consistent']
                                      and q['kp'] == a['kp'])
    I = PRIMES[p0]
    inv2 = pow(2, p0 - 2, p0); inv2I = pow(2 * I % p0, p0 - 2, p0)
    conds = []
    if a['kp'] == b['kp']:
        for row in range(len(a['kp'])):
            coeffs = {}
            for j in range(nk):
                xp, xm = int(a['K'][row, j]), int(b['K'][row, j])
                if xp == 0 and xm == 0:
                    continue
                coeffs[names_keep[j]] = (ratrec((xp + xm) * inv2 % p0, p0), ratrec((xp - xm) * inv2I % p0, p0))
            rh = []
            for k in range(nr):
                if not a['consistent'][k]:
                    rh.append(None); continue
                xp, xm = int(a['K'][row, nk + k]), int(b['K'][row, nk + k])
                rh.append((ratrec((xp + xm) * inv2 % p0, p0), ratrec((xp - xm) * inv2I % p0, p0)))
            conds.append((coeffs, rh))
    out['conditions'] = conds
    if len(primes) > 1 and a['kp'] == res[primes[1]][1]['kp']:
        p1 = primes[1]; I1 = PRIMES[p1]; q = res[p1][1]
        ok = True
        for row, (coeffs, rh) in enumerate(conds):
            for j in range(nk):
                z = coeffs.get(names_keep[j], (Fraction(0), Fraction(0)))
                if c_mod(z, p1, I1) != int(q['K'][row, j]) % p1:
                    ok = False
            for k in range(nr):
                if rh[k] is not None and c_mod(rh[k], p1, I1) != int(q['K'][row, nk + k]) % p1:
                    ok = False
        out['conditions reproduced at the second prime'] = ok
    return out
