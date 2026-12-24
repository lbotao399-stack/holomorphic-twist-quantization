#!/usr/bin/env python3
"""Four nonexceptional samples for spectator-shape cancellation."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import math
import itertools
import sys
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
P=SourceFileLoader("partners",str(d/"check-open-derivative-barred-partners.py")).load_module()
W=SourceFileLoader("walk",str(d/"replay-open-derivative-barred-partners.py")).load_module()
I,G=P.I,P.G

def numerator_shards(root,node,mom):
    for part,ext,src,seq,mode in W.work():
        if len(seq)+1 not in (3,4) or sum(v.order for v in seq)>(2 if part in ("rigid","gauge") else 3):
            continue
        key="-".join([part,str(node),*(v.name for v in seq)])
        dest=root/(key+".json")
        if not dest.exists():
            ring=W.G.Ring(ext,mom,mode)
            ring.run(src,seq,ext,order=3)
            data=[]
            for routing,graphs in sorted(ring.data.items()):
                for (names,placement),tensor in sorted(graphs.items()):
                    terms=[[list(k),str(W.G.L.num(v))] for k,v in sorted(tensor.items()) if abs(v)>1e-12]
                    if terms:
                        data.append([routing,names,placement,terms])
            tmp=dest.with_suffix(".tmp")
            tmp.write_text(json.dumps(data,indent=0)+"\n")
            tmp.replace(dest)
        yield part,json.loads(dest.read_text())

def exact_numerator_affinity(root):
    degree=0
    for part,ext,src,seq,mode in W.work():
        if len(seq)+1 not in (3,4) or sum(v.order for v in seq)>(2 if part in ("rigid","gauge") else 3):
            continue
        # Each propagator carries at most one numerator momentum. The
        # bound counts even fixed momenta and hat slots for safety.
        degree=max(degree,len(seq)+1+sum(max((len(t.mom_slots)+len(t.hat_mom)
                                           for t in v.terms),default=0) for v in (src,*seq)))
    def table(k):
        mom=np.array(((1,0,2,0),(0,1,0,2),(1+k,-1,1,k)))
        rows={}
        for i,(_,tab) in enumerate(numerator_shards(root,k,mom)):
            for rt,names,placement,terms in tab:
                key=(i,tuple(map(tuple,rt)),tuple(names),tuple(map(tuple,placement)))
                assert key not in rows
                rows[key]={tuple(e):S.sympify(v) for e,v in terms}
        return rows
    lo,hi=table(0),table(1)
    keys=set(lo)|set(hi)
    for k in range(-1,degree):
        found=table(k)
        assert len(found)==len(keys)==26
        for key in set(found)|keys:
            assert all(r[2]==0 for r in key[1])
            a,b,c=lo.get(key,{}),hi.get(key,{}),found.get(key,{})
            for e in set(a)|set(b)|set(c):
                assert c.get(e,0)==(1-k)*a.get(e,0)+k*b.get(e,0),(k,key,e)
    print("Exact affine numerator identity on all rows; interpolation degree bound",degree,flush=True)

def run(out,root):
    root.mkdir(parents=True,exist_ok=True)
    pools=[[],[],[]]
    poles=[]
    for s in (-1,0,1,2):
        mom=np.array(((1,0,2,0),(0,1,0,2),(1+s,-1,1,s)))
        mat=S.Matrix(mom)
        assert (mat*mat.T).det()==25*s*s+40*s+25
        invariants=[]
        for k in (1,2,3):
            for t in itertools.combinations(range(3),k):
                p=mom[list(t)].sum(axis=0)
                invariants.append(int(p@p))
        assert all(invariants)
        pole=S.Integer(0)
        fin=[0j,0j,0j]
        rows=0
        for part,tab in numerator_shards(root,s,mom):
            sign=-1 if part in ("rigid","gauge") else 1
            for rt,_,_,terms in tab:
                rows+=1
                routes=tuple(tuple(map(int,p)) for p in np.array(rt)@mom)
                fam=I.moments(terms,len(routes))
                pole+=sign*I.exact_pole(routes,fam)
                _,z=I.integrate(routes,fam,38,1)
                _,z2=I.integrate(routes,fam,42,2)
                zD=I.duffy(routes,fam,300,1)
                for j,v in enumerate((z,z2,zD)):
                    fin[j]+=sign*sum(v.values())
        named=sum(sign*P.reference(out,mode,m,mom.tolist())
                  for mode,sign in zip(("plain","connection","anti","rigid","gauge"),(1,1,1,-1,-1))
                  for m in (3,4))
        assert S.simplify(pole-named)==0
        assert abs(fin[1]-fin[0]-complex(pole)*math.log(2))<1e-7
        assert abs(fin[0]-fin[2])<1e-6
        assert rows>0
        if s==0:
            assert abs(fin[0]-(-8.323356328060012+8.003487883963153j))<1e-7
        for t,v in zip(pools,fin):
            t.append(v)
        poles.append(pole)
        print(s,invariants,rows,pole,*fin,flush=True)
    def d3(x):
        a,b,c,d=x
        return d-3*c+3*b-a
    assert S.simplify(d3(poles))==0
    values=list(map(d3,pools))
    assert abs(values[0]-values[1])<1e-7
    assert abs(values[0]-values[2])<2e-6
    assert max(map(abs,values))<1e-10
    print("third differences:",*values,flush=True)
    print("second differences:",*(x[2]-2*x[1]+x[0] for x in pools),flush=True)
    exact_numerator_affinity(root)

if __name__=="__main__":
    run(*map(Path,sys.argv[1:3]))
