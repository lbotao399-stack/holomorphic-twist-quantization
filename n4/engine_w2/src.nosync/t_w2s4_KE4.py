"""check of the (quad_rs, x^mu-block) extraction of w2s4_KE with NONZERO values: second block = S(xi) carrying x^mu (a test block, not
a symmetry); w2s4_KE six-point stencil + rule versus an independent exact polynomial fit on the 5 x 5 grid j, j' in -2..2
(degree <= 4), for (r,s,mu) = (0,0,2), (0,1,2), (1,1,3); every canonical component, eps^0 and eps^-1."""
import json, os, time, itertools
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import w2eng as WE, w2s4_KE as KE, w2_run_eng1 as R1, hk2_tasks2 as T2
SA = H.SA
OUT = os.path.join(H.OUTD, 'w2')
R = WE.Rng(52)
p = np.asarray(R1.MOMS[0])
L = [WE.leg('AV', R.pol('AV'), p), WE.leg('lamsP', R.pol('lamsP'), -p)]
b = np.array([1, -1, 2, 1])
gK = T2.gens_K(b)
G = SA.gen_odd(np.asarray(R1.XI['P1']), name='xiKX')
I4 = np.eye(4, dtype=int)
F = Fraction
def tofr(v):
    return [complex(float(x[0][0]) , float(x[0][1])) for x in [v]]
out = {}
for (r_, s_, mu) in [(0, 0, 2), (0, 1, 2), (1, 1, 3)]:
    gen = gK['quad'][(r_, s_)]
    # (A) w2s4_KE: only this term
    acc = KE.zacc()
    gE = {'0': G, mu: G}
    pts = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1)]
    vals = {}
    for (j, jp) in pts:
        vals[(j, jp)] = KE.cyc(L, gen, G, injK=(None if j == 0 else (j * I4[s_]).astype(complex), I4[r_]),
                              injE=(None if jp == 0 else (jp * I4[mu]).astype(complex), None))
    # (B) exact polynomial fit on the 5 x 5 grid
    grid = [(j, jp) for j in range(-2, 3) for jp in range(-2, 3)]
    gv = {}
    for (j, jp) in grid:
        gv[(j, jp)] = vals.get((j, jp)) or KE.cyc(L, gen, G, injK=(None if j == 0 else (j * I4[s_]).astype(complex), I4[r_]),
                                                 injE=(None if jp == 0 else (jp * I4[mu]).astype(complex), None))
    mons = [(a, c) for a in range(5) for c in range(5) if a + c <= 4]
    A = sp.Matrix([[sp.Integer(j) ** a * sp.Integer(jp) ** c for (a, c) in mons] for (j, jp) in grid])
    res = {}
    for w in KE.WHAT:
        for tt in (0, 1):
            for comp in range(5):
                for part in (0, 1):
                    Y = sp.Matrix([sp.Rational(gv[g][w][tt][comp][part]) for g in grid])
                    sol = (A.T * A).LUsolve(A.T * Y)
                    assert (A * sol - Y).is_zero_matrix, 'fit not exact'
                    coef = dict(zip(mons, sol))
                    res[(w, tt, comp, part)] = coef
    # compare the needed derivatives: V, d_s V (j), d_mu V (j'), d_s d_mu V, and the t^1 analogues
    dmax = 0; vmax = 0
    for w in KE.WHAT:
        V = {k: vals[k][w][0] for k in vals}; T = {k: vals[k][w][1] for k in vals}
        a_ = KE.half_diff(V[(1, 0)], V[(-1, 0)]); b_ = KE.half_diff(V[(0, 1)], V[(0, -1)])
        c_ = SA.vadd(SA.vscale(SA.vadd(V[(1, 0)], V[(-1, 0)]), (F(1, 2), F(0))), SA.vscale(V[(0, 0)], (F(-1), F(0))))
        d_ = SA.vadd(SA.vscale(SA.vadd(V[(0, 1)], V[(0, -1)]), (F(1, 2), F(0))), SA.vscale(V[(0, 0)], (F(-1), F(0))))
        e_ = V[(1, 1)]
        for xx in (V[(0, 0)], a_, b_, c_, d_):
            e_ = SA.vadd(e_, SA.vscale(xx, (F(-1), F(0))))
        mine = {'V': V[(0, 0)], 'ds': a_, 'dmu': b_, 'dsdmu': e_, 'T': T[(0, 0)], 'Tds': KE.half_diff(T[(1, 0)], T[(-1, 0)]),
                'Tdmu': KE.half_diff(T[(0, 1)], T[(0, -1)])}
        ref = {'V': ((0, 0), 0), 'ds': ((1, 0), 0), 'dmu': ((0, 1), 0), 'dsdmu': ((1, 1), 0), 'T': ((0, 0), 1), 'Tds': ((1, 0), 1),
               'Tdmu': ((0, 1), 1)}
        for nm, ((a, c), tt) in ref.items():
            for comp in range(5):
                for part in (0, 1):
                    x = sp.Rational(mine[nm][comp][part]); y = res[(w, tt, comp, part)][(a, c)] * sp.factorial(a) * sp.factorial(c)
                    dmax = max(dmax, abs(float(x - y))); vmax = max(vmax, abs(float(y)))
        # cubic and higher coefficients of the fit (must vanish for the degree <= 2 claim)
    hi = max(abs(float(cf)) for key, co in res.items() for (a, c), cf in co.items() if a + c >= (3 if key[1] == 0 else 2))
    out['%d%d|%d' % (r_, s_, mu)] = {'max |six-point - exact fit|': dmax, 'max |value|': vmax, 'max |coefficient of degree > 2 (t^0), > 1 (t^1)|': hi}
    print(out, flush=True)
out['pass'] = all(v['max |six-point - exact fit|'] == 0 and v['max |value|'] > 0 and v['max |coefficient of degree > 2 (t^0), > 1 (t^1)|'] == 0
                  for v in out.values() if isinstance(v, dict))
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(OUT, 't_w2s4_KE4.json'), 'w'), indent=1)
