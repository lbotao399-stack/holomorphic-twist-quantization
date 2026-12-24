#!/usr/bin/env python3
"""Check formal barred numerators for additional contracted bb antifield terms."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path
from importlib.machinery import SourceFileLoader
import argparse,json
import numpy as np

d=Path(__file__).resolve().parent
A=SourceFileLoader("bb_audit",str(d/"audit-bb-plus-and-gauge-antifields.py")).load_module()
B=A.B

class Numerator(B.Engine):
    def inv_sq(self,mom):
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.)})
    def uv(self,tensor,hat_rank):
        return {} if hat_rank else {(m,k,e):v for (m,k,e),v in tensor.t.items()}

@lru_cache(None)
def canonical(routes):
    options=[]
    for sense in (1,-1):
        for o in set(routes):
            q=tuple(sorted(tuple(sense*(a-b) for a,b in zip(r,o)) for r in routes))
            options.append((q,sense,o))
    return min(options)

def allocations(n,k):
    if k==1:
        yield (n,)
    else:
        for a in range(n+1):
            for tail in allocations(n-a,k-1):
                yield a,*tail

@lru_cache(None)
def substitute(k,origin,sense):
    # New momentum is sense*(old momentum + origin); expand old momentum.
    dim=len(origin)
    by_component=[]
    for mu,rank in enumerate(k):
        values=(sense,*(-x for x in origin))
        allowed=[i for i,v in enumerate(values) if v]
        terms=[]
        for parts in allocations(rank,len(allowed)):
            full=[0]*(dim+1)
            for i,n in zip(allowed,parts):
                full[i]=n
            w=factorial(rank)//prod(factorial(n) for n in parts)
            w*=prod(values[i]**n for i,n in zip(allowed,parts))
            terms.append((full,w))
        by_component.append(terms)
    for_cache=[]
    for ways in product(*by_component):
        vec=[a for a,_ in ways]
        for_cache.append((tuple(v[0] for v in vec),
                          tuple(vec[mu][j+1] for j in range(dim) for mu in range(4)),
                          prod(w for _,w in ways)))
    return for_cache

class Check(A.Ring):
    def __init__(self,ext):
        super().__init__(ext,4)
        self.E=Numerator(len(ext),4)
        self.data=defaultdict(dict)
    def evaluate(self,terms,legs,lines,assign,externals,results):
        key=self.colour(terms,lines,assign,externals)
        if key is None:
            return
        ck=key[1]
        if ck not in self.weights:
            self.weights[ck]=A.contraction(ck,self.ext)
        color=self.weights[ck]
        if not color:
            return
        route=np.zeros((len(terms),len(self.ext)),dtype=int)
        for (v,_),j in assign.items():
            if v:
                route[v:,j]+=1
        q,sense,origin=canonical(tuple(tuple(map(int,t)) for t in route))
        if len(set(q))==1:
            return
        data=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,externals,data)
        dest=self.data[q]
        for (m,k,e),vals in data.get(ck,{}).items():
            assert m==len(terms)
            if 0 not in vals:
                continue
            val=color*np.asarray(vals[0])
            if not np.any(val):continue
            for kk,ee,w in substitute(k,origin,sense):
                index=kk,tuple(a+b for a,b in zip(e,ee))
                dest[index]=dest.get(index,0)+w*val

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("destination",type=Path)
    parser.add_argument("--order",type=int,choices=(2,3),required=True)
    args=parser.parse_args()
    data=defaultdict(lambda:defaultdict(dict))
    for name,src,seq,ext in A.work(args.order):
        if not name.startswith("rigid-plus"): continue
        ring=Check(ext)
        ring.run(src,seq,ext,order=args.order)
        print(name,[v.name for v in seq],sum(np.any(a) for q in ring.data.values() for a in q.values()),flush=True)
        for q,poly in ring.data.items():
            for ix,v in poly.items():
                dst=data[name][q]
                dst[ix]=dst.get(ix,0)+v
    out={}
    for name,routes in data.items():
        out[name]=[
            (q,[(k,e,[[ix,str(A.L.num(a[ix]))] for ix in np.ndindex(a.shape) if a[ix]!=0])
                for (k,e),a in sorted(poly.items()) if np.any(a)])
            for q,poly in sorted(routes.items()) if any(np.any(a) for a in poly.values())]
    args.destination.write_text(json.dumps(out,indent=0)+"\n")
    print({name:[(q,len(terms)) for q,terms in rows] for name,rows in out.items()},flush=True)
if __name__=="__main__":
    main()
