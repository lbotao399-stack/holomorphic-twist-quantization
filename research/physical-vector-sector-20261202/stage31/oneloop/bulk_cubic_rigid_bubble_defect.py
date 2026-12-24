#!/usr/bin/env python3
"""The marked bulk cubic/quartic bubble on the physical V1/bar-lambda/V0 component."""
import itertools
import sympy as sp
from covariant_bb_g3_quadratic_source_box import E,MC,EXT_COLORS,EXTERNAL,COLORS,C
from covariant_bb_g3_cubic_source_quartic_bulk import quartic_expanded
from step13_s0ct import SModes

md=SModes({'k1':(1,0,0),'k2':(1,0,-1),'p1':(0,1,0),'p2':(0,0,1),'p3':(0,-1,-1)})
S=md.S
for p,col in zip(EXTERNAL,EXT_COLORS):
    md.set_colour(p,col)
labels=('V1','bar_lambda_dot-','V0')
sig=tuple(md.gen(f,p) for f,p in zip(labels,EXTERNAL))
edges={j:E.edge_space(md,[f'k{j}',f'-k{j}']) for j in (1,2)}
dg={j:E.gf_derivation(md,f'k{j}','G0') for j in edges}
values={j:{} for j in (1,2)}
for color1,color2 in itertools.product(COLORS,repeat=2):
    md.set_colour('k1',color1)
    md.set_colour('k2',color2)
    V=E.vertex(md,('-k1','k2','p2'),('pure_gauge',))
    W=quartic_expanded(md,('k1','-k2','p1','p3'))
    V={m:c for m,c in V.items() if sig[1] in m}
    W={m:c for m,c in W.items() if sig[0] in m and sig[2] in m}
    for j in edges:
        k=3-j
        h=MC.physical_heat(md,edges[j],V,W)
        a=E.propagate(md,f'k{k}','G0',h)
        assert a==S.scale(-1,MC.physical_propagator(md,edges[k],dg[k],h))
        # One cubic and one quartic insertion in the BV bracket give
        # multiplicity two, cancelling its 1/2. Parallel-edge symmetry 1/2.
        b=S.scale(E.Exact.const(sp.Rational(1,2)),E.keep_external(md,a,EXTERNAL))
        assert not set(b)-{sig}
        values[j]=S.add(values[j],b)
m=E.Integrator([[0]*4,list(C)])
res={}
for j,n in values.items():
    a=n.get(sig,E.Exact.const(0))
    res[j]={'numerator':a.sym(),'finite':m.cut_fin(a,j),'power':m.cut_div(a,j)}
E.dump(E.OUT/'physical_bulk_g3_rigid_bubble_defect.json',res)
print(res)
