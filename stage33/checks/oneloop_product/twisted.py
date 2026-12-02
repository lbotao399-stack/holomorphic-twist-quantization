#!/usr/bin/env python3
"""Exact polynomial algebra for twisted (and physical) local operators with explicit sl(N) colour.

Generators: (letter, a, n1, n2) = d_{+1}^n1 d_{+2}^n2 X^a, X in {'c' (odd), 'g' (even, gamma = bar_phi)};
a indexes the basis B_a of sl(N, C): E_ij (i != j), H_k = E_kk - E_{k+1,k+1}.  A matrix field is
X = sum_a X^a B_a (the engine's matrices; tr = matrix trace).  Coefficients: Python Fractions (all numbers below
are rational once the overall constants i sqrt2 g^n / 16 pi^2 are factored out, which the callers do).
"""
from fractions import Fraction as Fr
import itertools

PARITY = {"c": 1, "g": 0, "b": 0, "be": 1}


def basis(N):
    B = []
    for i in range(N):
        for j in range(N):
            if i != j:
                m = [[Fr(0)] * N for _ in range(N)]
                m[i][j] = Fr(1)
                B.append(m)
    for k in range(N - 1):
        m = [[Fr(0)] * N for _ in range(N)]
        m[k][k], m[k + 1][k + 1] = Fr(1), Fr(-1)
        B.append(m)
    return B


def mmul(A, B):
    N = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(N)) for j in range(N)] for i in range(N)]


def mtr(A):
    return sum(A[i][i] for i in range(len(A)))


# ---------------------------------------------------------------- polynomials
def canon(seq):
    """sort generators; sign from odd-odd transpositions; None if an odd generator repeats"""
    seq = list(seq)
    sign = 1
    for i in range(1, len(seq)):
        j = i
        while j > 0 and seq[j - 1] > seq[j]:
            if PARITY[seq[j - 1][0]] and PARITY[seq[j][0]]:
                sign = -sign
            seq[j - 1], seq[j] = seq[j], seq[j - 1]
            j -= 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1] and PARITY[seq[i][0]]:
            return None, 0
    return tuple(seq), sign


def padd(p, q, s=1):
    out = dict(p)
    for m, v in q.items():
        out[m] = out.get(m, 0) + s * v
        if out[m] == 0:
            del out[m]
    return out


def pscale(p, s):
    return {m: v * s for m, v in p.items() if v * s != 0} if s != 0 else {}


def pmul(p, q):
    out = {}
    for m1, v1 in p.items():
        for m2, v2 in q.items():
            m, s = canon(m1 + m2)
            if m is None:
                continue
            out[m] = out.get(m, 0) + s * v1 * v2
            if out[m] == 0:
                del out[m]
    return out


def parity_mono(m):
    return sum(PARITY[g[0]] for g in m) % 2


# ---------------------------------------------------------------- matrix fields
class Alg:
    def __init__(self, N):
        self.N = N
        self.B = basis(N)
        self.dim = len(self.B)

    def field(self, letter, d):
        """matrix of polynomials sum_a gen(letter,a,d) B_a"""
        N = self.N
        M = [[{} for _ in range(N)] for _ in range(N)]
        for a, Ba in enumerate(self.B):
            for i in range(N):
                for j in range(N):
                    if Ba[i][j]:
                        M[i][j] = padd(M[i][j], {((letter, a) + tuple(d),): Ba[i][j]})
        return M

    def matmul(self, A, B):
        N = self.N
        out = [[{} for _ in range(N)] for _ in range(N)]
        for i in range(N):
            for j in range(N):
                acc = {}
                for k in range(N):
                    if A[i][k] and B[k][j]:
                        acc = padd(acc, pmul(A[i][k], B[k][j]))
                out[i][j] = acc
        return out

    def madd(self, A, B, s=1):
        return [[padd(A[i][j], B[i][j], s) for j in range(self.N)] for i in range(self.N)]

    def mscale(self, A, s):
        return [[pscale(A[i][j], s) for j in range(self.N)] for i in range(self.N)]

    def comm(self, A, B, parA, parB):
        sgn = -1 if (parA and parB) else 1
        return self.madd(self.matmul(A, B), self.matmul(B, A), -sgn)

    def trace(self, A):
        acc = {}
        for i in range(self.N):
            acc = padd(acc, A[i][i])
        return acc

    def components(self, M):
        """M traceless matrix of polynomials -> list of polynomials M^a with M = sum M^a B_a"""
        N = self.N
        comps = []
        for i in range(N):
            for j in range(N):
                if i != j:
                    comps.append(M[i][j])
        acc = {}
        for k in range(N - 1):
            acc = padd(acc, M[k][k])
            comps.append(dict(acc))
        return comps

    # ------------------------------------------------------------ the twisted differential (engine conventions)
    def s_generator(self, gen, gcoef=-1):
        """s(d^alpha X^a), with s c = gcoef * c c, s gamma = gcoef * [c, gamma] (engine: gcoef = -g, g factored)"""
        letter, a, n1, n2 = gen
        out = [[{} for _ in range(self.N)] for _ in range(self.N)]
        for k1 in range(n1 + 1):
            for k2 in range(n2 + 1):
                binom = _binom(n1, k1) * _binom(n2, k2)
                C = self.field("c", (k1, k2))
                X = self.field(letter, (n1 - k1, n2 - k2))
                if letter == "c":
                    term = self.matmul(C, X)
                else:
                    term = self.comm(C, X, 1, PARITY[letter])
                out = self.madd(out, self.mscale(term, binom))
        return pscale(self.components(out)[a], gcoef)

    def s(self, poly, cache=None):
        """odd derivation s on a polynomial"""
        if cache is None:
            cache = {}
        out = {}
        for m, v in poly.items():
            for i, gen in enumerate(m):
                if gen not in cache:
                    cache[gen] = self.s_generator(gen)
                sg = cache[gen]
                if not sg:
                    continue
                sign = -1 if parity_mono(m[:i]) else 1
                left, right = {m[:i]: Fr(1)}, {m[i + 1:]: Fr(1)}
                out = padd(out, pscale(pmul(pmul(left, sg), right), sign * v))
        return out


def _binom(n, k):
    from math import comb
    return comb(n, k)


# ---------------------------------------------------------------- exact linear algebra
def solve(columns, target):
    """columns: list of polynomials (dicts); find rational a with sum a_k columns[k] = target.
    Returns (solution or None, nullspace basis list, rank)."""
    keys = sorted(set().union(*[set(c) for c in columns], set(target)), key=repr)
    n = len(columns)
    rows = []
    for k in keys:
        row = [Fr(c.get(k, 0)) for c in columns] + [Fr(target.get(k, 0))]
        if any(row):
            rows.append(row)
    piv_cols, r = [], 0
    for col in range(n):
        p = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        pv = rows[r][col]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        piv_cols.append(col)
        r += 1
    consistent = all(rows[i][n] == 0 for i in range(r, len(rows)))
    sol = None
    if consistent:
        sol = [Fr(0)] * n
        for i, col in enumerate(piv_cols):
            sol[col] = rows[i][n]
    free = [c for c in range(n) if c not in piv_cols]
    null = []
    for f in free:
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for i, col in enumerate(piv_cols):
            v[col] = -rows[i][f]
        null.append(v)
    return sol, null, r


def lincomb(cols, coeffs):
    out = {}
    for c, a in zip(cols, coeffs):
        if a:
            out = padd(out, pscale(c, a))
    return out


def fmt(p, limit=12):
    items = sorted(p.items(), key=repr)[:limit]
    return [[str(v), " ".join(f"{g[0]}^{g[1]}[{g[2]}{g[3]}]" for g in m)] for m, v in items]
