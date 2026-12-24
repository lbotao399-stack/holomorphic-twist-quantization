#!/usr/bin/env python3
"""Test classical cubic sector variations against one local rigid-ghost bulk packet."""
import json
import sys
import sympy as sp
from covariant_bb_g3_quadratic_source_box import E, MC, EXT_COLORS, EXTERNAL
from step13_s0ct import SModes

md=SModes({'p1':(0,1,0),'p2':(0,0,1),'p3':(0,-1,-1)})
for p,k in zip(EXTERNAL,EXT_COLORS):
    md.set_colour(p,k)
V=E.vertex(md,EXTERNAL,('pure_gauge',))
M=E.free_derivation(md,EXTERNAL)
sig=tuple(md.gen(f,p) for f,p in zip(('V1','bar_lambda_dot-','V0'),EXTERNAL))

def family(f):
    v=sum(x in ['V0','V1','V2','V3'] for x in f)
    if v==3:return 'VVV'
    if v==1 and any(x.startswith('lambda_') and '^' not in x for x in f) and any(x.startswith('bar_lambda_') and '^' not in x for x in f):return 'V_lambda_bar_lambda'
    if v==2 and any(x.startswith('lambda_') and '^' in x for x in f):return 'VV_left_antifield'
    return 'other'

pieces={s:{} for s in ('VVV','V_lambda_bar_lambda','VV_left_antifield','other')}
for m,c in V.items():
    f=[MC.NAMES[g%MC.NP] for g in m]
    pieces[family(f)][m]=c
d={k:M(m).get(sig,E.Exact.const(0)).sym() for k,m in pieces.items()}
print('classical variation basis:',d)
assert sp.expand(sum(d.values()))==0
# The lower F2 is purely a VV form. A bracket onto this V/V/gluino
# packet would demand a V^ddagger/V/bar-lambda coefficient in S3.
for f in ([MC.NAMES[v%MC.NP] for v in m] for m in V):
    assert not (any(x.startswith('V') and '^' in x for x in f)
        and any(x[0]=='V' and '^' not in x for x in f)
        and any(x.startswith('bar_lambda_') and '^' not in x for x in f))
r=lambda s:json.loads((E.OUT/s).read_text())
tri=r('physical_bulk_g3_rigid_packet_defect.json')
bub=r('physical_bulk_g3_rigid_bubble_defect.json')
target=sp.expand(sp.sympify(tri['sum_finite'])+sum(sp.sympify(x['finite']) for x in bub.values()))
z=sp.expand(sp.sympify(tri['sum_power'])+sum(sp.sympify(x['power']) for x in bub.values()))
a=sp.symbols('a:3')
res=sp.expand(sum(s*t*E.GSYM**2 for s,t in zip(a,list(d.values())[:3]))-target)
sol=sp.solve(sp.Poly(res,*E.BASE[:12]).coeffs(),a)
print('marked bulk rigid sum:',target,'power:',z)
print('fit to tree tensors only:',sol)
E.dump(E.OUT/'physical_bulk_g3_rigid_variations.json',{'tree_variations':d,'finite':target,'power':z,
       'fit_to_tree_tensors':{str(k):v for k,v in sol.items()} if isinstance(sol,dict) else sol,
       'scope':'No assertion that the three tree pieces span all gauge-fixed BV finite primitives.'})
