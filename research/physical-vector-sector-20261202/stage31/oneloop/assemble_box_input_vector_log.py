#!/usr/bin/env python3
"""Ordinary three-vector input log for one precursor of the physical bb Ward packet."""
import json
import sys
import re
from fractions import Fraction
import sympy as sp
from covariant_bb_g3_quadratic_source_box import Q,B,C,R,E,relabel,rowsym,BoxModes

from box_uv_log_sparse import sparse_log
from superpoly import GQ

TARGET=('V1(p1)','V1(p2)','V0(p3)')
P=(B,C,R)


def read(stem):
    return json.loads((E.OUT/(stem+'.json')).read_text())


def box_numerator(rows):
    out=[]
    centroid=dict(zip(Q,((3*b+2*c+r)/4 for b,c,r in zip(B,C,R))))
    for row in rows:
        # The engine serialises an expanded polynomial. Filter by loop
        # degree before constructing a huge symbolic Add.
        top=[]
        for item in re.split(r" \+ ",row['coefficient'].replace(' - ',' + -')):
            powers=re.findall(r"(?<![A-Za-z_0-9])q[0-3](?:\*\*(\d+))?(?![A-Za-z_0-9])",item)
            deg=sum(int(e) if e else 1 for e in powers)
            assert deg<=5
            if deg>=4:
                term=sp.sympify(item)
                assert sum(term.as_powers_dict().get(q,0) for q in Q)==deg
                top.append(term)
        alpha=sp.Add(*top)
        exact={}
        for term in top:
            exps=tuple(int(term.as_powers_dict().get(q,0)) for q in E.BASE)
            a=sp.cancel(term/sp.prod(q**i for q,i in zip(E.BASE,exps) if i))
            r,i=a.as_real_imag()
            val=GQ(Fraction(int(r.p),int(r.q)),Fraction(int(i.p),int(i.q)))
            exact[exps]=exact[exps]+val if exps in exact else val
        lap=sum(sp.diff(alpha,q,2) for q in Q)
        v=sp.expand(sum(sp.diff(lap,q,2) for q in Q).xreplace(centroid)/192)
        assert sp.expand(v-sparse_log(E.Exact(E.Poly(exact)),E.BASE,tuple(centroid.values())))==0
        if v:
            out.append({'fields':row['fields'],'coefficient':str(v)})
    return out


def run():
    orders=((0,1,2),(0,2,1),(1,0,2))
    values={}
    for order in orders:
        packet='_'.join(TARGET[j][:-4] for j in order)
        d=read('physical_box_partial_ordinary_'+packet)
        values[str(order)]=relabel(box_numerator(d),order).get(TARGET,0)
    pieces={'box':values}
    tri3=read('covariant_bb_g3_cubic_source_triangle')['ordinary_log']
    pieces['cubic_source_triangle']={str(o):relabel(tri3,o).get(TARGET,0)
              for o in ((0,1,2),(0,2,1),(1,2,0))}
    tri2=rowsym(read('covariant_bb_g3_quadratic_source_triangle')['forward']['ordinary_log'])
    pieces['quadratic_source_triangle']={}
    for o in ((0,1,2),(1,0,2),(2,0,1)):
        key=tuple(TARGET[j][:-4]+f'(p{i+1})' for i,j in enumerate(o))
        v=tri2.get(key,sp.Integer(0))
        rule={**dict(zip(B,P[o[0]])),**dict(zip(C,(a+b for a,b in zip(P[o[1]],P[o[2]]))))}
        s=(-1)**sum(o[i]>o[j] for i in range(3) for j in range(i+1,3))
        pieces['quadratic_source_triangle'][str(o)]=sp.expand(s*v.xreplace(rule))
    bubble4=read('covariant_bb_g3_quartic_source')['per_bulk_attachment']
    pieces['quartic_source_bubble']={}
    for i,(k,d) in enumerate(sorted(bubble4.items())):
        v=rowsym(d['ordinary_log']).get(TARGET,sp.Integer(0))
        pieces['quartic_source_bubble'][k]=sp.expand(v.xreplace(dict(zip(B,P[i]))))
    bubble3=read('covariant_bb_g3_cubic_source_quartic_bulk')['per_source_spectator']
    pieces['cubic_source_bubble']={}
    for i,(k,d) in enumerate(sorted(bubble3.items())):
        # Stored vector-field order puts the spectator first; all are even.
        v=sum(x for fields,x in rowsym(d['ordinary_log']).items() if set(fields)==set(TARGET))
        bulk=[p for j,p in enumerate(P) if j!=i]
        pieces['cubic_source_bubble'][k]=sp.expand(sp.sympify(v).xreplace({
            **dict(zip(B,(a+b for a,b in zip(*bulk)))),**dict(zip(C,P[i]))}))
    s=sp.expand(sum(v for family in pieces.values() for v in family.values()))
    md=BoxModes()
    col,_=md.lifted(E.DATA,'M',['p2'])
    mid=TARGET[1][:-4]
    m=col[md.gen(mid,'p2')][md.gen('bar_lambda_dot-','p2')].sym()
    assert m=={'V1':-1,'V2':-sp.I,'lambda_-^ddagger':sp.I*C[0]-C[3],
                 'lambda_+^ddagger':C[1]+sp.I*C[2],'D':C[1]+sp.I*C[2]}[mid]
    out={'input_fields':TARGET,'topology_coefficients':pieces,'input_log_sum':s,
         'free_BV_variation_from_this_precursor':m*s,
         'scope':f'Only predecessor {mid}(p2) -> bar_lambda_dot-(p2), not full input renormalization.'}
    E.dump(E.OUT/f'physical_bb_g3_V1_{mid}_V0_input_log.json',out)
    print(json.dumps(out,default=str,indent=1))

if __name__=='__main__':
    if '--rotated' in sys.argv:
        TARGET=('V1(p1)','V2(p2)','V0(p3)')
    for a in sys.argv[1:]:
        if a.startswith('--middle='):
            TARGET=('V1(p1)',a.split('=',1)[1]+'(p2)','V0(p3)')
    run()
