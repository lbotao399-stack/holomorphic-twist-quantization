"""Theorem c3-unique (i): on the minimal complex, is H=|p|^2 alone (without adjointness) enough for uniqueness?
Also: with the extra chirality structure in the spinor sector. Own realisation (mycx)."""
import json, sympy as sp
from mycx import *
g = sp.symbols('h1:7')
c0, cs0 = r('c')[0], r('cs')[0]
G32 = MC.gammas(); chi32 = G32[0]*G32[1]*G32[2]*G32[3]; plus, minus = MC.chiral_bases()
chiS = sp.Matrix(16, 16, lambda a, b: chi32[plus[a], plus[b]])
keep = [i for i in range(N56) if i not in (r('cb')[0], r('cbs')[0])]
prj = sp.zeros(54, N56)
for a, i in enumerate(keep): prj[a, i] = 1
def ans(q):
    G = sp.zeros(N56, N56)
    for m, l in enumerate(r('AV')): G[c0, l] = g[0]*(-I*q[m])
    for k, l in zip(r('AV'), r('AsV')): G[k, l] = g[1]
    for k, l in zip(r('AW'), r('AsW')): G[k, l] = g[2]
    for m, k in enumerate(r('AsV')): G[k, cs0] = g[3]*(I*q[m])
    blk = (g[4]*sp.eye(16) + g[5]*chiS)*(-I)*rho_p(q, star=True)
    for a, k in enumerate(r('lam')):
        for b, l in enumerate(r('lams')): G[k, l] = blk[a, b]
    return prj*G*prj.T
Qm = prj*Qmin_on56(p)*prj.T
G = ans(p)
eqs = []
for x in (Qm*G + G*Qm - P2*sp.eye(54)).applyfunc(sp.expand):
    if x != 0: eqs += sp.Poly(x, *p).coeffs()
sol = sp.solve(eqs, g, dict=True)
print('minimal complex, H=|p|^2 only (no adjointness), incl. chirality structure:', sol)
json.dump({'minimal_H_only_solutions': str(sol)}, open('item2b_minimal.json', 'w'), indent=1)
