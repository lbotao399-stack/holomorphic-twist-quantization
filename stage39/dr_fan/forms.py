"""Holomorphic-plane fan numerators N_c (line c carries the two-form, the others one-forms),
with the Leibniz sign (-1)^i of line c at position i in the order (s_0..s_n, c_1..c_n), evaluated at the Kirchhoff saddle; checks N_c U^{-2} = t_c G with G common to all lines c,
and G = C (k k')^n prod nu_r^3 / tau^(2n+1) (flat measure on R_n). Exact rational arithmetic."""
from fractions import Fraction as F
import random, itertools, sys

def fan(n):
    # nodes: 'R', 0..n ; lines: spokes ('s',r): R->r ; rails ('c',r): r-1->r
    lines = [('s', r) for r in range(n + 1)] + [('c', r) for r in range(1, n + 1)]
    ends = {}
    for (kind, r) in lines:
        ends[(kind, r)] = ('R', r) if kind == 's' else (r - 1, r)
    return lines, ends

def solve(M, b):
    # exact Gaussian elimination
    m = len(M); A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for i in range(m):
        p = next(j for j in range(i, m) if A[j][i] != 0); A[i], A[p] = A[p], A[i]
        for j in range(m):
            if j != i and A[j][i] != 0:
                f = A[j][i] / A[i][i]; A[j] = [x - f * y for x, y in zip(A[j], A[i])]
    return [A[i][m] / A[i][i] for i in range(m)]

def det(M):
    M = [row[:] for row in M]; m = len(M); d = F(1)
    for i in range(m):
        p = next((j for j in range(i, m) if M[j][i] != 0), None)
        if p is None: return F(0)
        if p != i: M[i], M[p] = M[p], M[i]; d = -d
        d *= M[i][i]
        for j in range(i + 1, m):
            f = M[j][i] / M[i][i]; M[j] = [x - f * y for x, y in zip(M[j], M[i])]
    return d

def kirchhoff(n, t):
    lines, ends = fan(n)
    nodes = list(range(n + 1))
    L = [[F(0)] * (n + 1) for _ in nodes]
    for e in lines:
        a, b = ends[e]; g = 1 / t[e]
        for x, y in ((a, b), (b, a)):
            if x != 'R':
                L[x][x] += g
                if y != 'R': L[x][y] -= g
    cur = {}
    for src, name in ((0, 'k'), (n, 'kp')):
        rhs = [F(0)] * (n + 1); rhs[src] = F(-1)
        phi = solve(L, rhs); phi_of = lambda v: F(0) if v == 'R' else phi[v]
        for e in lines:
            a, b = ends[e]; cur.setdefault(e, {})[name] = (phi_of(a) - phi_of(b)) / t[e]
    prodt = F(1)
    for e in lines: prodt *= t[e]
    U = prodt * det(L)
    return lines, ends, cur, U

# --- exterior algebra on generators (v, bdot), v in 0..n, bdot in 1,2
def wedge(A, B):
    out = {}
    for ka, ca in A.items():
        for kb, cb in B.items():
            if set(ka) & set(kb): continue
            seq = list(ka) + list(kb)
            # sign of sorting permutation
            sgn = 1
            arr = seq[:]
            for i in range(len(arr)):
                for j in range(len(arr) - 1 - i):
                    if arr[j] > arr[j + 1]: arr[j], arr[j + 1] = arr[j + 1], arr[j]; sgn = -sgn
            key = tuple(arr); out[key] = out.get(key, 0) + sgn * ca * cb
    return {k: v for k, v in out.items() if v != 0}

def dzb(e, ends, bd):
    a, b = ends[e]  # tail a, head b: d(zbar_head - zbar_tail)
    f = {}
    if b != 'R': f[((b, bd),)] = f.get(((b, bd),), 0) + 1
    if a != 'R': f[((a, bd),)] = f.get(((a, bd),), 0) - 1
    return f

def scal(f, c): return {k: c * v for k, v in f.items()}
def add(f, g):
    out = dict(f)
    for k, v in g.items(): out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}

def numerators(n, t, k, kp):
    lines, ends, cur, U = kirchhoff(n, t)
    q = {e: (cur[e]['k'] * k[0] + cur[e]['kp'] * kp[0], cur[e]['k'] * k[1] + cur[e]['kp'] * kp[1]) for e in lines}
    omega = {e: add(scal(dzb(e, ends, 2), q[e][0]), scal(dzb(e, ends, 1), -q[e][1])) for e in lines}
    Kf = {e: wedge(dzb(e, ends, 1), dzb(e, ends, 2)) for e in lines}
    top = tuple(sorted((v, bd) for v in range(n + 1) for bd in (1, 2)))
    N = {}
    for i, c in enumerate(lines):
        f = Kf[c]
        for e in lines:
            if e != c: f = wedge(f, omega[e])
        N[c] = (-1) ** i * f.get(top, 0)        # Leibniz sign: the two-form replaces the i-th odd one-form
    return lines, cur, U, N

def run(n, seed=1):
    random.seed(seed)
    lines, _ = fan(n)
    t = {e: F(random.randint(1, 9), random.randint(1, 9)) for e in lines}
    k = (F(random.randint(-9, 9), 7), F(random.randint(-9, 9), 5)); kp = (F(random.randint(-9, 9), 3), F(random.randint(-9, 9), 4))
    kk = k[0] * kp[1] - k[1] * kp[0]
    lines, cur, U, N = numerators(n, t, k, kp)
    al = [cur[('s', r)]['k'] for r in range(n + 1)]; be = [cur[('s', r)]['kp'] for r in range(n + 1)]
    a = [sum(al[j] for j in range(r, n + 1)) for r in range(n + 2)]
    b = [sum(be[j] for j in range(0, r)) for r in range(n + 2)]
    nu = [a[r] * b[r + 1] - b[r] * a[r + 1] for r in range(n + 1)]
    taus = [t[('s', r)] * nu[r] for r in range(n + 1)]
    mu = [None] + [al[r - 1] * be[r] - al[r] * be[r - 1] for r in range(1, n + 1)]
    tau = taus[0]
    ok_tau = all(x == tau for x in taus)
    ok_u = all(t[('c', r)] == tau * mu[r] / (nu[r - 1] * nu[r]) for r in range(1, n + 1))
    pnu = F(1)
    for x in nu: pnu *= x
    ok_U = (U == tau ** n / pnu)
    G = {c: N[c] / (U ** 2 * t[c]) for c in lines}
    Gs = set(G.values())
    ref = kk ** n * pnu ** 3 / tau ** (2 * n + 1)
    print(f"n={n}: tau const {ok_tau}, u_r formula {ok_u}, U=tau^n/prod nu {ok_U}, sum alpha={sum(al)}, sum beta={sum(be)}")
    print("   N_c U^-2 / t_c common to all lines:", len(Gs) == 1, "  ratio to (kk')^n prod nu^3/tau^(2n+1):", sorted(set(str(G[c] / ref) for c in lines)))
    return G[lines[0]] / ref

if __name__ == '__main__':
    for n in range(1, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 4):
        for s in (1, 2):
            run(n, s)
