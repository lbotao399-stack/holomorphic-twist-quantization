#!/usr/bin/env python3
"""Collect disjoint valence-five bulk packets; verify an original pentagon."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def mod(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
A=mod('check-open-derivative-g5-bulk-middle-direct')
P=mod('check-open-derivative-g5-ordinary-vector-pentagon-parameter')

def main():
    p=ArgumentParser()
    for k in ('journal','output'):p.add_argument(k,type=Path)
    p.add_argument('--orders',type=int,nargs='+',default=(18,24,32))
    p.add_argument('--direct-repeated',action='store_true')
    p.add_argument('--spectators',nargs='+',choices=('1','3','4'))
    a=p.parse_args()
    rows=[json.loads(l)[2] for l in a.journal.read_text().splitlines()]
    if a.spectators:rows=[x for x in rows if x['spectator'] in a.spectators]
    keys={(x['which'],x['spectator']) for x in rows}
    assert rows and len(rows)==len(keys) and all(x['bulk_valence']==5 for x in rows)
    support=A.T.census(A.T.PRIMARY)['scalar_labels']
    banned=set().union(*(set(t['true_only']) for t in support.values()))
    mu=S.Symbol('log_mu2')
    A.R.library()
    out=[]
    for x in rows:
        pole,bar,hat=map(S.sympify,x['total'])
        assert bar.coeff(mu)==pole==hat==0
        reps={};cnt=Counter(); candidates=[]; repeated=[]
        for rr,p,f,h,c,n in x['routes']:
            r=tuple(map(tuple,rr));u=tuple(sorted(set(r)))
            assert p==h=='0'
            cnt[len(r),len(u),c is not None]+=1
            for k in (3,4):
                for v in combinations(u,k):reps[A.T.label(v)]=v
            if len(r)==len(u)==5 and n and max(sum(e) for e,_ in n)<=5:
                candidates.append((len(n),r,n,f))
            if len(r)==6 and len(u)==5 and n:
                repeated.append((len(n),r,n,f))
        assert not banned&{s.name for s in bar.free_symbols}
        nums=[[k,str(-A.reduce_numeric(bar,reps,k)/4)] for k in a.orders]
        check=None
        if candidates:
            _,r,nt,f=min(candidates)
            poly={tuple(e):complex(S.sympify(z)) for e,z in nt}
            values=[]
            for k in a.orders:
                p,v=A.R.rule(P,r,poly,k,radial=True)
                ref=A.reduce_numeric(S.sympify(f),reps,k)
                values.append(dict(order=k,difference=abs(v-ref),pole=abs(p)))
            check=dict(original_route=r,values=values)
            assert values[-1]['difference']<2e-7,check
        check_repeated=None
        if a.direct_repeated and repeated:
            _,r,nt,f=min(repeated)
            poly={tuple(e):S.sympify(z) for e,z in nt}
            values=[]
            for k in (10,16,24):
                p,v=A.D.integrate(r,poly,k,max_distinct=5)
                ref=A.reduce_numeric(S.sympify(f),reps,k)
                values.append(dict(order=k,difference=abs(v-ref),pole=abs(p)))
                print(x['which'],x['spectator'],'direct squared pentagon',values[-1],flush=True)
            check_repeated=dict(original_route=r,values=values)
            assert values[-1]['difference']<2e-7 and values[-1]['pole']<1e-11,check_repeated
        assert abs(complex(nums[-1][1])-complex(nums[-2][1]))<2e-7,nums
        out.append(dict(channel=x['which'],spectator=x['spectator'],routes=[[m,n,c,k] for (m,n,c),k in sorted(cnt.items())],
                        literal_pole='0',literal_explicit_hat_finite='0',literal_finite_mu2_1=nums,
                        direct_original_pentagon=check,direct_original_squared_pentagon=check_repeated,signed_exact_mu2_1_including_hat=A.F.export(bar,reps)))
        print(x['which'],x['spectator'],nums[-1],check,flush=True)
    a.output.write_text(json.dumps({'packets':out},indent=1)+'\n')
if __name__=='__main__':main()
