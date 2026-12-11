#!/usr/bin/env python3
"""Independently integrate representative original high-valence outgoing rows."""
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
T=D.T

def main():
    p=ArgumentParser()
    for k in ('low','high','reduced','output'):p.add_argument(k,type=Path)
    p.add_argument('--orders',nargs='+',type=int,default=(12,18,22))
    p.add_argument('--journal',type=Path)
    a=p.parse_args()
    blobs={k:getattr(a,k).read_bytes() for k in ('low','high','reduced')}
    low,high,red=map(json.loads,blobs.values())
    fam=red['family']
    assert fam==low['family']==high['family']
    A=D.W.R if fam=='rigid' else D.W.G
    groups=A.grouped(low['rows']+high['rows'])
    rows={tuple(map(tuple,row[0])):row for row in red['rows']}
    assert rows.keys()=={r for r,p in groups.items() if any(p)}
    rep={};best={}
    for r,row in rows.items():
        poly,pole,*_=groups[r]
        assert S.expand(S.sympify(row[1])-pole)==0
        u=tuple(sorted(set(r)))
        for m in (3,4):
            for rr in combinations(u,m):rep[T.label(rr)]=rr
        if len(r)<(4 if fam=='rigid' else 5) or not poly:continue
        cat=len(r),bool(pole)
        key=(len(poly),r)
        if cat not in best or key<best[cat]:
            best[cat]=key
    assert best.keys()==({(4,True),(4,False),(5,True),(5,False)} if fam=='rigid'
                         else {(n,l) for n in (5,6) for l in (True,False)})
    mu=S.Symbol('log_mu2')
    hh={k:sha256(blob).hexdigest() for k,blob in blobs.items()}
    sig=sha256(json.dumps([hh,a.orders],sort_keys=True).encode()).hexdigest()
    seen={}
    if a.journal and a.journal.exists():
        for line in a.journal.read_text().splitlines():
            h,rr,k,v=json.loads(line)
            key=tuple(map(tuple,rr)),k
            assert h==sig and key not in seen
            seen[key]=v
    out=[]
    for (nd,haspole),(_,r) in sorted(best.items()):
        poly,epole,*_=groups[r]
        expr=S.expand(S.sympify(rows[r][2]).subs(mu,0))
        vals=[]
        for n in a.orders:
            key=r,n
            if key not in seen:
                pp,ff=D.integrate(r,poly,n,max_distinct=5)
                exact=R.reduce_numeric(expr,rep,max(26,n))
                seen[key]=dict(order=n,absolute_pole_error=abs(pp-complex(epole)),absolute_finite_difference=abs(ff-exact))
                if a.journal:
                    with a.journal.open('a',buffering=1) as fp:
                        fp.write(json.dumps([sig,r,n,seen[key]],separators=(',',':'))+'\n')
            vals.append(seen[key])
            print(fam,nd,haspole,vals[-1],flush=True)
        assert vals[-1]['absolute_pole_error']<1e-9 and vals[-1]['absolute_finite_difference']<3e-7,vals[-1]
        out.append(dict(denominators=nd,nonzero_pole=haspole,original_route=r,expected_pole=str(epole),
                        original_direct_checks=vals))
    a.output.write_text(json.dumps(dict(family=fam,
        source_sha256=hh,checks=out),indent=2)+'\n')

if __name__=='__main__':
    main()
