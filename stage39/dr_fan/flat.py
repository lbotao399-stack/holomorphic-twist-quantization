"""Flatness of the fan integrand in Kirchhoff coordinates (Paper III, prop:sn-fan):
at tau = 1, t_r = 1/nu_r, u_r = mu_r/(nu_{r-1} nu_r), the common Ohm factor G = N_e/t_e
equals c_n * prod(nu) * <k,k'>^n, so G U^{-2} |Jac| = c_n <k,k'>^n (flat on R_n).
Exact rationals; reuses run_graph-style currents from cramer.py with fixed momenta."""
from fractions import Fraction as F
import random, sys
from forms import solve, det, wedge, add, scal

def fan_G(n, alpha, beta, k, kp):
    a = [sum(alpha[j] for j in range(r, n + 1)) for r in range(n + 2)]
    b = [sum(beta[j] for j in range(0, r)) for r in range(n + 2)]
    nu = [a[r] * b[r + 1] - b[r] * a[r + 1] for r in range(n + 1)]
    mu = [None] + [alpha[r - 1] * beta[r] - alpha[r] * beta[r - 1] for r in range(1, n + 1)]
    assert all(m > 0 for m in mu[1:]), "not in R_n"
    nodes = list(range(n + 1))
    lines = [('R', r) for r in range(n + 1)] + [(r - 1, r) for r in range(1, n + 1)]
    t = [1 / nu[r] for r in range(n + 1)] + [mu[r] / (nu[r - 1] * nu[r]) for r in range(1, n + 1)]
    m = len(nodes); idx = {v: i for i, v in enumerate(nodes)}
    L = [[F(0)] * m for _ in nodes]
    for (x0, y0), te in zip(lines, t):
        g = 1 / te
        for x, y in ((x0, y0), (y0, x0)):
            if x != 'R':
                L[idx[x]][idx[x]] += g
                if y != 'R': L[idx[x]][idx[y]] -= g
    q = [[F(0), F(0)] for _ in lines]
    for v, mom in ((0, k), (n, kp)):
        rhs = [F(0)] * m; rhs[idx[v]] = F(-1)
        phi = solve(L, rhs); pf = lambda w: F(0) if w == 'R' else phi[idx[w]]
        for j, ((x0, y0), te) in enumerate(zip(lines, t)):
            cur = (pf(x0) - pf(y0)) / te
            q[j][0] += cur * mom[0]; q[j][1] += cur * mom[1]
    # spoke currents should be +-(alpha_r k + beta_r k')
    for r in range(n + 1):
        exp = [alpha[r] * k[i] + beta[r] * kp[i] for i in range(2)]
        assert q[r] == exp or q[r] == [-e for e in exp], (r, q[r], exp)
    def dz(j, bd):
        x0, y0 = lines[j]; f = {}
        if y0 != 'R': f[((idx[y0], bd),)] = 1
        if x0 != 'R': f[((idx[x0], bd),)] = f.get(((idx[x0], bd),), 0) - 1
        return f
    om = [add(scal(dz(j, 2), q[j][0]), scal(dz(j, 1), -q[j][1])) for j in range(len(lines))]
    K = [wedge(dz(j, 1), dz(j, 2)) for j in range(len(lines))]
    top = tuple(sorted((v, bd) for v in range(m) for bd in (1, 2)))
    Gs = []
    for e in range(len(lines)):
        f = K[e]
        for j in range(len(lines)):
            if j != e: f = wedge(f, om[j])
        Gs.append(f.get(top, 0) * (-1) ** e / t[e])
    prodt = F(1)
    for te in t: prodt *= te
    U = prodt * det(L)
    pnu = F(1)
    for x in nu: pnu *= x
    return Gs, U, pnu

def rand_point(n, rng):
    while True:
        al = [F(rng.randint(1, 50)) for _ in range(n + 1)]; be = [F(rng.randint(1, 50)) for _ in range(n + 1)]
        sa, sb = sum(al), sum(be); al = [x / sa for x in al]; be = [x / sb for x in be]
        if all(al[r - 1] * be[r] - al[r] * be[r - 1] > 0 for r in range(1, n + 1)):
            return al, be

rng = random.Random(3)
k, kp = (F(1), F(0)), (F(0), F(1))      # <k,k'> = k^1 k'^2 - k^2 k'^1 = 1
for n in (1, 2, 3, 4):
    for trial in range(3):
        al, be = rand_point(n, rng)
        Gs, U, pnu = fan_G(n, al, be, k, kp)
        print(f"n={n} trial {trial}: G common {len(set(Gs)) == 1}; U*prod(nu) = {U * pnu}; G/prod(nu) = {Gs[0] / pnu}")
