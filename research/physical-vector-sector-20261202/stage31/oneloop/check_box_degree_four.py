#!/usr/bin/env python3
"""Direct Gaussian Laplacian integration of a marked physical box of loop degree <= 4."""
from functools import lru_cache
from pathlib import Path
import json
import sys

import sympy as sp
from covariant_bb_g3_quadratic_source_box import E, Q, B, C, R, compare, relabel, rowsym

T=sp.symbols('t0:4')
U=sp.Symbol('u')
LOG=E.OI.LOG[3]


@lru_cache(None)
def moment(i, m, j):
    free=i[:j]+i[j+1:]
    a,l=E.OI.F_param(1,free,m)
    if i[j]:
        assert not l
        return a
    b,k=E.OI.F_param(0,free,m)
    assert k==l
    return a-b-l*LOG


def integrate(numerator, shifts, mark):
    assert sp.Poly(numerator,*Q).total_degree()<=4
    lap=sum(sp.diff(numerator,q,2) for q in Q)
    lap2=sp.expand(sum(sp.diff(lap,q,2) for q in Q))
    assert not set(Q).intersection(lap2.free_symbols)
    beta=[sum(T[j]*shifts[j][d] for j in range(4)) for d in range(4)]
    gamma=sum(T[j]*sum(x*x for x in shifts[j]) for j in range(4))
    mean=dict(zip(Q,[U*x for x in beta]))
    finite=U**3*lap.xreplace(mean)/4
    finite+=U**4*lap2*(U*sum(b*b for b in beta)-gamma)/32
    power=U**4*lap2/32
    def app(expr, fin):
        terms=sp.Poly(expr,*T,U).terms()
        assert all(not a or sum(i)-m==(-3 if fin else -4) for (*i,m),a in terms)
        return sp.expand(sum(a*moment(tuple(i),m,mark-1) for (*i,m),a in terms if a))
    return app(finite,True),app(power,False)


def run(path):
    raw=json.loads(path.read_text())
    nums=raw['numerators']
    shifts=[[0]*4,B,[a+b for a,b in zip(B,C)],[a+b+c for a,b,c in zip(B,C,R)]]
    checks=0
    sample=dict(zip((*B,*C,*R),(1,0,0,0,0,2,0,0,0,0,3,0)))
    numeric_shifts=[[sp.sympify(x).subs(sample) for x in p] for p in shifts]
    data={}
    for mark in range(1,5):
        assert len(nums[f'mark{mark}'])==1
        row=nums[f'mark{mark}'][0]
        n=sp.sympify(row['coefficient'])
        f,p=integrate(n,shifts,mark)
        ref_f=ref_p=0
        for alpha,c in sp.Poly(n.subs(sample),*Q).terms():
            ref_f+=c*E.OI.local_parts(alpha,numeric_shifts)[mark]
            ref_p+=c*E.OI.local_parts(alpha,numeric_shifts,divergent=True)[mark]
        assert sp.expand(f.subs(sample)-ref_f)==0
        assert sp.expand(p.subs(sample)-ref_p)==0
        checks+=2
        for name,k in [('finite',f),('power',p)]:
            data.setdefault(name,{})[str(mark)]=[{'fields':row['fields'],'coefficient':str(k)}] if k else []
        print(mark,'finite:',f, 'power:',p,flush=True)
    for d in data.values():
        for mark in range(1,5):
            compare(relabel(d[str(mark)],(2,1,0)),rowsym(d[str(5-mark)]))
    total=sp.expand(sum(sp.sympify(row['coefficient']) for rows in data['finite'].values() for row in rows))
    if nums['mark1'][0]['fields']==['V0(p1)','c(p2)','V0(p3)']:
        want=E.GSYM**3*(sp.Rational(5,108)-LOG/6)*(B[1]-sp.I*B[2]-R[1]+sp.I*R[2])*(C[1]-sp.I*C[2])
        assert sp.expand(total-want)==0
        assert not nums['ordinary'] and not any(data['power'].values())
    out={'raw':raw,'marked':data,'ordinary':[],'fixed_order_only':True,
         'four_mark_sum':str(sp.factor(total)),'independent_numeric_checks':checks}

    op=path.with_name(path.name.replace('_numerators','_integrated'))
    E.dump(op,out)


if __name__=='__main__':
    run(Path(sys.argv[1]))
