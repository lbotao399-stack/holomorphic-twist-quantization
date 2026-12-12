#!/usr/bin/env python3
"""Test which local action variations are visible in the ghost–gluino packet."""
import json
import sympy as sp
from covariant_bb_g3_quadratic_source_box import E,MC,EXT_COLORS,EXTERNAL
from step13_s0ct import SModes

md=SModes({'p1':(0,1,0),'p2':(0,0,1),'p3':(0,-1,-1)})
S=md.S
for p,col in zip(EXTERNAL,EXT_COLORS):
    md.set_colour(p,col)
names=('c','lambda_-','bar_lambda_dot-')
sig=tuple(md.gen(f,p) for f,p in zip(names,EXTERNAL))
V=E.vertex(md,EXTERNAL,('pure_gauge',))
M=E.free_derivation(md,EXTERNAL)
d={}
for label,selector in {
    'V_lambda_bar_lambda':lambda names:any(f.startswith('V') and '^' not in f for f in names)
                            and 'lambda_-' in names and 'bar_lambda_dot-' in names,
    'c_left_antifield_lambda':lambda names:'c' in names and 'lambda_-' in names
                                     and any(f.startswith('lambda_') and '^' in f for f in names),
    'c_right_antifield_bar_lambda':lambda names:'c' in names and 'bar_lambda_dot-' in names
                                      and any(f.startswith('bar_lambda_') and '^' in f for f in names),
}.items():
    piece={m:a for m,a in V.items() if selector([MC.NAMES[v%MC.NP] for v in m])}
    d[label]=M(piece).get(sig,E.Exact.const(0)).sym()
print('basis derivatives:',d)
target=sp.sympify(json.loads((E.OUT/'physical_bulk_g3_ghost_gaugino_defect.json').read_text())['sum_finite'])
c=sp.symbols('a:3')
res=sp.expand(sum(a*b*E.GSYM**2 for a,b in zip(c,d.values()))-target)
sol=sp.solve(sp.Poly(res,*(tuple(E.BSYM)+tuple(E.CSYM))).coeffs(),c)
assert sol=={c[0]:c[2]-8*sp.Symbol('log3_2'),c[1]:c[2]}
print('rank-restricted fit:',sol)
E.dump(E.OUT/'physical_bulk_g3_ghost_gaugino_local_variations.json',
       {'basis_variations':d,'target':target,'solution':{str(k):v for k,v in sol.items()},
        'warning':'One ghost component does not fix a finite BV restoration scheme.'})
