"""Lemma (Ohm + chain saturation) on the fan Gamma_n, exact rationals, random Schwinger parameters.
Lines in vertex order (t_0; t_1,u_1; ...; t_n,u_n), Leibniz sign (-1)^(c-1).  Checks for n = 1..4:
  (-1)^(c-1) [vol_c ^ wedge_{f!=c} <q_f,dx_f>]_top = t_c * (prod_r t_r)^(n-1) * <k,k'>^n / U^n   for every line c,
  [cut on t_0]_top = prod_{r>=1} <q_r, I_r>  (chain saturation),
  t_r * nu_r = tau = prod_r t_r / U  (Kirchhoff, Paper III), with nu_r from the spoke currents."""
from fractions import Fraction as F
import random
from forms import solve, det, wedge, add, scal

def check(n, rng):
    nodes = list(range(n + 1))
    lines = [('R', 0)]
    for r in range(1, n + 1):
        lines += [('R', r), (r - 1, r)]          # vertex order: t_0; t_1,u_1; ...
    t = [F(rng.randint(1, 30), rng.randint(1, 30)) for _ in lines]
    m = n + 1; idx = {v: i for i, v in enumerate(nodes)}
    L = [[F(0)] * m for _ in nodes]
    for (a, b), te in zip(lines, t):
        g = 1 / te
        for x, y in ((a, b), (b, a)):
            if x != 'R':
                L[idx[x]][idx[x]] += g
                if y != 'R': L[idx[x]][idx[y]] -= g
    k, kp = (F(1), F(0)), (F(0), F(1))
    q = [[F(0), F(0)] for _ in lines]
    for v, mom in ((0, k), (n, kp)):
        rhs = [F(0)] * m; rhs[idx[v]] = F(-1)
        phi = solve(L, rhs); pf = lambda w: F(0) if w == 'R' else phi[idx[w]]
        for j, ((a, b), te) in enumerate(zip(lines, t)):
            cur = (pf(a) - pf(b)) / te
            q[j][0] += cur * mom[0]; q[j][1] += cur * mom[1]
    def dz(j, bd):
        a, b = lines[j]; f = {}
        if b != 'R': f[((idx[b], bd),)] = 1
        if a != 'R': f[((idx[a], bd),)] = f.get(((idx[a], bd),), 0) - 1
        return f
    om = [add(scal(dz(j, 2), q[j][0]), scal(dz(j, 1), -q[j][1])) for j in range(len(lines))]
    K = [wedge(dz(j, 1), dz(j, 2)) for j in range(len(lines))]
    top = tuple(sorted((v, bd) for v in range(m) for bd in (1, 2)))
    U = det(L)
    for te in t: U *= te
    prod_spokes = F(1)
    for r in range(n + 1): prod_spokes *= t[0 if r == 0 else 2 * r - 1]
    pair = lambda a, b: a[0] * b[1] - a[1] * b[0]
    ok_all = True
    for c in range(len(lines)):
        f = {(): 1}
        for j in range(len(lines)):
            f = wedge(f, K[j] if j == c else om[j])
        lhs = (-1) ** c * f.get(top, 0)
        rhs = t[c] * prod_spokes ** (n - 1) / U ** n
        ok_all &= (lhs == rhs)
    # chain saturation at c = t_0 and Kirchhoff tau
    f = {(): 1}
    for j in range(len(lines)):
        f = wedge(f, K[j] if j == 0 else om[j])
    sat = F(1)
    for r in range(1, n + 1): sat *= pair(q[2 * r - 1], q[2 * r])   # <q_r, I_r>, I_r = current on u_r
    tau = prod_spokes / U
    nus = [pair(q[0 if r == 0 else 2 * r - 1], q[2 * (r + 1)] if r < n else [F(0), F(1)]) for r in range(n + 1)]   # <q_r, I_{r+1}> = nu_r <k,k'>
    return ok_all, f.get(top, 0) == sat, all(t[0 if r == 0 else 2 * r - 1] * abs(nus[r]) == tau for r in range(n + 1))

rng = random.Random(11)
for n in (1, 2, 3, 4):
    res = [check(n, rng) for _ in range(4)]
    print(f"n={n}: closed form for all cuts {all(r[0] for r in res)}; chain saturation {all(r[1] for r in res)}; t_r nu_r = prod t / U {all(r[2] for r in res)}")
