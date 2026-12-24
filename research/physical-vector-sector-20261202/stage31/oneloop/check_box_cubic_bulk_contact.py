#!/usr/bin/env python3
"""Apply the independent cubic bulk UV result to the quadratic source."""
import json
import sympy as sp
from covariant_bb_g3_quadratic_source_box import E,EXTERNAL,EXT_COLORS,B,C,R,BoxModes

md=BoxModes()
S=md.S
for p,c in zip(EXTERNAL,EXT_COLORS):
    md.set_colour(p,c)
md.set_colour('k1',(1,0))
for m,sgn in [('k1',1),('-k1',-1)]:
    md.momS[m]=tuple(sgn*(c+r) for c,r in zip(C,R))
    md.mom[m]=tuple(sgn*(E.Poly.var(j+8)+E.Poly.var(j+16)) for j in range(4))
O=S.scale(2,S.mul(md.letter('b','p1',''),md.letter('b','k1','')))
bulk=E.vertex(md,('-k1','p2','p3'),('pure_gauge',))
target=('V1(p1)','bar_lambda_dot-(p2)','V0(p3)')
answer=E.cut(md,'k1',bulk,O)
value=sp.expand(sum(sp.sympify(row['coefficient']) for row in E.show(md,answer) if tuple(row['fields'])==target))
d1=sp.I*B[0]-B[3]
assert sp.expand(value+E.GSYM*d1)==0
one=json.loads((E.OUT/'physical_bulk_cubic_gaugino_uv.json').read_text())
d={k:sp.expand(sp.sympify(x)*E.GSYM**2*value) for k,x in one['ratios'].items()}
previous=json.loads((E.OUT/'physical_bb_g3_bulk_bilinear_log_contact.json').read_text())
verified_bilinear=sp.sympify(previous['sum'])
total=sp.expand(sum(d.values())+verified_bilinear)
assert total==sp.expand(4*E.GSYM**3*d1)
E.dump(E.OUT/'physical_bb_g3_bulk_log_lock.json',
       {'tree_cubic_contact':value,'triangle_contacts':d,'bilinear_contact':verified_bilinear,
        'total_bulk_contact':total,'independent_input_variation':4*E.GSYM**3*d1,
        'difference':sp.expand(total-4*E.GSYM**3*d1)})
print('cubic tree',value,'bulk triangles',d,'bilinear',verified_bilinear,'bulk sum',total)
