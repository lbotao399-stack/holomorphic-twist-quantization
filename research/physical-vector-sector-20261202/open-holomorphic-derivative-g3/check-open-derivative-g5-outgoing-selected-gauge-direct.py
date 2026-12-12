#!/usr/bin/env python3
"""Validate original Feynman-parameter integration of representative selected-color gauge and ghost routes."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
D=load('check-open-derivative-g5-outgoing-low-direct')
R=load('check-open-derivative-g5-bulk-middle-direct')
def routekey(r):return tuple(map(tuple,r))

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('raw','reduced','output'):p.add_argument(n,type=Path)
    p.add_argument('--orders',nargs='+',type=int,default=(16,24))
    a=p.parse_args()
    raw,red=[json.loads(x.read_text()) for x in (a.raw,a.reduced)]
    assert raw['family']==red['family']=='gauge' and raw['order']==red['order']==5
    assert tuple(raw['physical_colors'])!=D.W.settings(5,False)[2]
    original=D.W.G.grouped(raw['rows'])
    reduced={routekey(r[0]):[S.sympify(r[j]) for j in (1,2,3)] for r in red['rows']}
    assert reduced.keys()=={r for r,w in original.items() if any(w)}
    groups={}
    reps={}
    for r,(p,f,h) in sorted(reduced.items()):
        n=len(set(r))
        assert p==original[r][1] and h==original[r][2]
        for m in (3,4):
            for rr in combinations(sorted(set(r)),m):reps[D.T.label(rr)]=rr
        if not original[r][0]:continue
        groups.setdefault((n,bool(p)),[]).append(r)
    assert {k for k,_ in groups}=={2,3,4,5}, groups.keys()
    out=[]
    for (n,live),routes in sorted(groups.items()):
        r=min(routes,key=lambda q:(len(original[q][0]),q))
        poly,p,h=original[r][:3]
        expr=reduced[r][1].subs(S.Symbol('log_mu2'),0)
        num=R.reduce_numeric(expr,reps,32)
        vals=[]
        orders=(48,88,128) if n==2 else (36,60,90) if n==3 else a.orders
        for k in orders:
            pp,f=D.integrate(r,poly,k,max_distinct=5)
            vals.append([k,abs(pp-complex(p)),abs(f-num)])
        assert vals[-1][1]<1e-8 and vals[-1][2]<3e-7,(r,vals)
        out.append({'distinct_denominators':n,'propagator_power':len(r),'nonzero_pole':live,'route':r,
                    'literal_route_pole':str(-p/4),'numerical_barred_finite_checks':vals})
        print(n,live,vals[-1],flush=True)
    a.output.write_text(json.dumps({'scope':'Original Feynman-parameter checks of representative selected-color gauge and ghost outgoing routes.',
        'physical_colors':raw['physical_colors'],'original_sha256':sha256(a.raw.read_bytes()).hexdigest(),
        'reduced_sha256':sha256(a.reduced.read_bytes()).hexdigest(),'rows':out},indent=2)+'\n')
if __name__=='__main__':main()
