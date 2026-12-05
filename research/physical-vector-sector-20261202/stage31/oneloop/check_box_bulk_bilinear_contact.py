#!/usr/bin/env python3
"""Place the independently integrated bilinear bulk UV logarithm on the cubic source."""
import json
import sympy as sp
from covariant_bb_g3_quadratic_source_box import BoxModes,E,EXT_COLORS,B,EXTERNAL
from covariant_bb_g2_bubble import source
from analysis_ops import parse_poly

md=BoxModes()
for p,col in zip(EXTERNAL,EXT_COLORS):
    md.set_colour(p,col)
S=md.S
entries=json.loads((E.OUT/'bulk_bilinear_log_pinned.json').read_text())
O=source(md,EXTERNAL)
fields=('V1(p1)','bar_lambda_dot-(p2)','V0(p3)')
terms={}
by_source={}
for p in EXTERNAL:
    G=parse_poly(md,entries,{'p1':p,'-p1':'-'+p},
                 dict(zip(B,md.momS[p])))
    raw=E.cut(md,p,G,O)
    by_source[p]={}
    for uses_antifield in (False,True):
        op={m:c for m,c in O.items() if (any('^ddagger' in f for f in md.describe(m)))==uses_antifield}
        diag=E.cut(md,p,G,op)
        by_source[p]['antifield' if uses_antifield else 'vector']=sp.expand(
            sum(sp.sympify(r['coefficient']) for r in E.show(md,diag) if tuple(r['fields'])==fields))
    terms[p]=sp.expand(sum(sp.sympify(r['coefficient']) for r in E.show(md,raw) if tuple(r['fields'])==fields))
E.dump(E.OUT/'physical_bb_g3_bulk_bilinear_log_contact.json',
       {'ordinary_bulk_bilinear_source_contact':terms,'by_source':by_source,'sum':sp.expand(sum(terms.values()))})
print(terms,by_source)
