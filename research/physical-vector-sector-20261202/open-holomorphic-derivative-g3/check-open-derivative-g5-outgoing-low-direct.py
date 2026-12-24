#!/usr/bin/env python3
"""Direct Laurent integration of original outgoing bubbles and triangles."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import combinations, permutations
from math import factorial, fsum, prod
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
P=load('check-open-derivative-g5-ordinary-vector-pentagon-parameter')
W=load('census-open-derivative-g5-ordinary-outgoing')
T=load('check-open-derivative-g5-transfer-master-labels')

def sumc(x):
    x=list(x)
    return complex(fsum(z.real for z in x),fsum(z.imag for z in x))

def integrate(route,poly,order,*,max_distinct=4):
    """No inverse-propagator algebra, no scalar recurrence, no counterterm fit."""
    cn=Counter(route)
    r=np.array(tuple(cn),float)
    pw=tuple(cn.values())
    m=len(pw);total=sum(pw)
    assert 2<=m<=max_distinct<=5 and sum(k==2 for k in pw)<=1 and max(pw)<=2
    p,f=[],[]
    x,w=P.nodes(order,m-1)
    heat=P.heat_powers({e:complex(z) for e,z in poly.items() if z})
    if not heat:return 0j,0j
    exps=[max(e[k] for q in heat for e in q) for k in range(4)]
    for perm in permutations(range(m)):
        v=r[list(perm)]
        ds=((v[:,None]-v[None,:])**2).sum(axis=-1)
        mass=sum(ds[i,j]*x[i]*x[j] for i,j in combinations(range(m),2))
        assert np.all(mass>0)
        y=-v.T@x
        yp=tuple([z**d for d in range(e+1)] for z,e in zip(y,exps))
        weight=w*prod(x[j]**(pw[k]-1)/factorial(pw[k]-1) for j,k in enumerate(perm))
        ln=np.log(mass)
        for j,term in enumerate(heat):
            z=total-2-j
            q=sum(c*prod(yp[i][d] for i,d in enumerate(e)) for e,c in term.items())
            if z>0:f.append(complex(np.sum(weight*q*factorial(z-1)/mass**z)))
            else:
                k=-z
                coeff=(-1)**k/factorial(k)*weight*q*mass**k
                p.append(complex(np.sum(coeff)))
                f.append(complex(np.sum(coeff*(sum(1/j for j in range(1,k+1))-ln))))
    return sumc(p),sumc(f)

def main():
    a=ArgumentParser()
    for n in ('raw','reduced','dest'):a.add_argument(n,type=Path)
    a.add_argument('--orders',nargs='+',type=int,default=(32,64,104))
    p=a.parse_args()
    raw=json.loads(p.raw.read_text());red=json.loads(p.reduced.read_text())
    assert (raw['order'],raw['family'],raw['flip'])==(red['order'],red['family'],red['flip'])
    A=W.R if raw['family']=='rigid' else W.G
    groups=A.grouped(raw['rows'])
    rows={tuple(map(tuple,row[0])):row for row in red['rows']}
    assert rows.keys()<=groups.keys()
    assert not any(q[0] or q[1] or q[2] for r,q in groups.items() if r not in rows)
    repre={}
    for r in rows:
        for pts in combinations(sorted(set(r)),3):repre[T.label(pts)]=pts
    mu=S.Symbol('log_mu2')
    h=sum(S.sympify(r[3]) for r in rows.values())
    v={}
    for order in p.orders:
        out=[];ref=[];errs=[];poles=[]
        for r,row in sorted(rows.items()):
            poly,exactpole,*_=groups[r]
            expr=S.sympify(row[2]).subs(mu,0)
            u=complex(expr.subs(dict.fromkeys(expr.free_symbols,0)))
            u+=sumc(complex(expr.coeff(s))*P.scalar(repre[s.name],max(64,order)) for s in expr.free_symbols)
            q,f=integrate(r,poly,order)
            poles.append(abs(q-complex(exactpole)))
            out.append(f);ref.append(u);errs.append(abs(f-u))
        d={"max_individual_pole_error":max(poles),"max_individual_finite_error":max(errs),
           "literal_direct":str(-(sumc(out)+complex(h))/4),"literal_reduced":str(-(sumc(ref)+complex(h))/4),
           "absolute_difference":abs(sumc(out)-sumc(ref))/4}
        v[order]=d
        print(order,d,flush=True)
    last=v[p.orders[-1]]
    assert last["absolute_difference"]<5e-7 and last["max_individual_finite_error"]<3e-6 and last["max_individual_pole_error"]<1e-11,last
    p.dest.write_text(json.dumps({"family":raw["family"],"routes":len(rows),"checks":v},indent=1)+"\n")

if __name__=='__main__':main()
