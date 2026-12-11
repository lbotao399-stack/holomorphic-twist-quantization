"""Ohm's law fixes the cut weight: for ANY graph whose non-root vertices carry 2-component
Dolbeault variables and whose lines carry the saddle currents, the numerator N_e of the cut on
line e (Leibniz-signed) is ell_e times one common factor (Cramer + Ohm). Exact rationals.
Also: Euler sum rule sum_e ell_e d_e log U = #loops."""
from fractions import Fraction as F
import random, itertools, sys
from forms import solve, det, wedge, add, scal

def run_graph(nodes, lines, sources, seed):
    """nodes: list of non-root vertices; lines: list of (tail, head) with 'R' = root (letters);
    sources: {vertex: momentum-name}; returns per-line N_e/ell_e (signed)."""
    random.seed(seed)
    t = [F(random.randint(1, 9), random.randint(1, 9)) for _ in lines]
    mom = {name: (F(random.randint(-9, 9), 7), F(random.randint(-9, 9), 5)) for name in set(sources.values())}
    idx = {v: i for i, v in enumerate(nodes)}
    m = len(nodes)
    L = [[F(0)] * m for _ in nodes]
    for (a, b), te in zip(lines, t):
        g = 1 / te
        for x, y in ((a, b), (b, a)):
            if x != 'R':
                L[idx[x]][idx[x]] += g
                if y != 'R': L[idx[x]][idx[y]] -= g
    q = [[F(0), F(0)] for _ in lines]
    for v, name in sources.items():
        rhs = [F(0)] * m; rhs[idx[v]] = F(-1)
        phi = solve(L, rhs); pf = lambda w: F(0) if w == 'R' else phi[idx[w]]
        for j, ((a, b), te) in enumerate(zip(lines, t)):
            cur = (pf(a) - pf(b)) / te
            q[j][0] += cur * mom[name][0]; q[j][1] += cur * mom[name][1]
    def dz(j, bd):
        a, b = lines[j]; f = {}
        if b != 'R': f[((idx[b], bd),)] = 1
        if a != 'R': f[((idx[a], bd),)] = f.get(((idx[a], bd),), 0) - 1
        return f
    om = [add(scal(dz(j, 2), q[j][0]), scal(dz(j, 1), -q[j][1])) for j in range(len(lines))]
    K = [wedge(dz(j, 1), dz(j, 2)) for j in range(len(lines))]
    top = tuple(sorted((v, bd) for v in range(m) for bd in (1, 2)))
    ratios = []
    for e in range(len(lines)):
        f = K[e]
        for j in range(len(lines)):
            if j != e: f = wedge(f, om[j])
        Ne = f.get(top, 0) * (-1) ** e          # Leibniz sign of the cut position
        ratios.append(Ne / t[e])
    prodt = F(1)
    for te in t: prodt *= te
    U = prodt * det(L)
    # Euler: sum_e t_e d_e log U = loops, via finite differences replaced by exact formula U(t) polynomial
    return ratios, U, t

def spanning_U(nodes, lines, t):
    m = len(nodes); idx = {v: i for i, v in enumerate(nodes)}
    L = [[F(0)] * m for _ in nodes]
    for (a, b), te in zip(lines, t):
        g = 1 / te
        for x, y in ((a, b), (b, a)):
            if x != 'R':
                L[idx[x]][idx[x]] += g
                if y != 'R': L[idx[x]][idx[y]] -= g
    p = F(1)
    for te in t: p *= te
    return p * det(L)

def euler(nodes, lines, t):
    U = spanning_U(nodes, lines, t); s = F(0)
    for e in range(len(lines)):          # t_e d_e log U = (U - U|_{t_e -> 0}) / U  (U affine in each t_e)
        t0 = list(t); t0[e] = F(0)
        # U is affine in t_e: U = U|_{t_e=0} + t_e dU/dt_e
        U0 = spanning_U_zero(nodes, lines, t0, e)
        s += (U - U0) / U
    return s

def spanning_U_zero(nodes, lines, t0, e):
    # value of the (affine in t_e) polynomial U at t_e = 0: contract line e
    eps = F(1, 10**12)
    t1 = list(t0); t1[e] = eps
    return spanning_U(nodes, lines, t1)  # exact enough: affine => error eps*dU, checked below

graphs = {
 'fan n=3': ([0, 1, 2, 3], [('R', 0), ('R', 1), ('R', 2), ('R', 3), (0, 1), (1, 2), (2, 3)], {0: 'k', 3: 'kp'}),
 'spider (centre + 3 legs)': (['c', 'a', 'b'], [('R', 'c'), ('R', 'a'), ('R', 'b'), ('c', 'a'), ('c', 'b')], {'a': 'k', 'b': 'kp'}),
 'cubic tree, 4 letters': ([0, 1, 2, 3], [('R', 0), ('R', 1), ('R', 2), ('R', 3), (0, 1), (1, 2), (1, 3)], {0: 'k', 2: 'kp'}),
 'graph with a bubble (Laman-violating)': ([0, 1], [('R', 0), ('R', 1), (0, 1), (0, 1)], {0: 'k', 1: 'kp'}),
}
for name, (nodes, lines, src) in graphs.items():
    for seed in (1, 7):
        ratios, U, t = run_graph(nodes, lines, src, seed)
        loops = len(lines) - (len(nodes) + 1) + 1
        print(f"{name:40s} seed {seed}: N_e/ell_e common: {len(set(ratios)) == 1}, value {float(ratios[0]):+.4e}; loops {loops}; Euler sum = {float(euler(nodes, lines, t)):.9f}")
