#!/usr/bin/env python3
"""Direct ordinary pole and explicit-hat audit of additional exterior gluino antifields in bb."""
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path
from importlib.machinery import SourceFileLoader
import argparse, json
import sympy as S
import numpy as np

d=Path(__file__).resolve().parent
U=SourceFileLoader("audit_additional",str(d/"check-open-derivative-additional-antifields.py")).load_module()
L,B,M=U.G.L,U.B,U.M
B.HAS_AXIS["S"]=False
B.PARITY["S"]=B.PARITY["D"]

def contract_source(X):
    # The two curvature colors are one internal summation, before expanding invariant tensors.
    for term in X.terms:
        term.colour=[tuple("_source" if x in ("A","B") else x for x in word)
                     for word in term.colour]
    return X

def contraction(ck,ext):
    fs,ds=ck
    # At two/three exterior colors, adjoint trace reduction gives a single universal tensor.
    # Use a nonzero component of that tensor; all integer structure constants here.
    fixed=dict(zip("CDE",(0,0) if len(ext)==2 else (0,1,2)))
    flags=Counter(sum(fs+ds,()))
    assert all(flags[k]==1 for k in fixed),(ck,fixed)
    names=sorted(flags.keys()-fixed.keys())
    assert all(flags[k]==2 for k in names),(ck,fixed)
    # Require every incidence in a single connected color network.
    seen={next(iter(fixed))}
    links=tuple(map(set,fs+ds))
    for _ in links:
        for link in links:
            if link&seen:
                seen.update(link)
    assert seen==set(flags) and len(names)==len(links),(ck,fixed)
    def eps(a,b,c):
        return (b-a)*(c-a)*(c-b)//2
    ans=0
    from itertools import product
    from math import prod
    for vals in product(range(3),repeat=len(names)):
        ix=fixed|dict(zip(names,vals))
        if all(ix[a]==ix[b] for a,b in ds):
            ans+=prod(eps(*(ix[v] for v in w)) for w in fs)
    return ans

class Ring(L.P.PDRing):
    def __init__(self,ext,degree):
        super().__init__(M.Model,B.Engine(len(ext),degree))
        self.ext=ext
        self.weights={}
        self.visited=0
    def evaluate(self,terms,legs,lines,assign,externals,results):
        key=self.colour(terms,lines,assign,externals)
        if key is None:
            return
        ck=key[1]
        if ck not in self.weights:
            self.weights[ck]=contraction(ck,self.ext)
        if not self.weights[ck]:
            return
        self.visited+=1
        super().evaluate(terms,legs,lines,assign,externals,results)

def work(order):
    gs=U.G.A.R.R.g3,U.G.A.R.R.g4
    gg,gh=U.G.A.R.R.gg,U.G.A.R.R.gh
    ff=contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    spectator=B.Term([B.Slot("D","r")],np.array(1),colour=[("d","r","B")],name="source_minus_antifield")
    ffdd=contract_source(M.product(M.f_part("A"),[spectator],"curvature_times_antifield"))
    mix=M.mixing()
    plus,minus=(U.jrigid(j) for j in (0,1))
    # Mark two distinct spin components by different inert slot tags only in the double channel.
    def alt(v):
        old=v.terms[0]
        term=B.Term([B.Slot("S",s.col,s.hat,s.label) if s.f=="D" else s for s in old.slots],
                    old.tensor,old.mom_slots,old.hat_mom,old.bilinears,old.colour,
                    name=old.name,order=old.order)
        return B.Vertex(v.name,[term],v.order)
    def seqs(ordinary, mandatory):
        available=order-sum(v.order for v in mandatory)
        for raw in L.sequences(ordinary,available):
            if sum(v.order for v in raw)>available:
                continue
            yield from sorted(set(permutations(mandatory+tuple(raw))),key=lambda x:tuple(v.name for v in x))
    for name,tag,mandatory,ordinary in (("rigid-plus",plus,(),gs),
                                        ("gauge-plus",U.jgauge(0),(mix,),(gg,gh,*gs)),
                                        ("gauge-minus",U.jgauge(1),(mix,),(gg,gh,*gs))):
        ext=[("D",0,"C")]+[("V",j,"DE"[j-1]) for j in range(1,order)]
        for seq in seqs(ordinary,(tag,*mandatory)):
            yield name,ff,seq,ext
        if order==2:
            for seq in seqs(ordinary,(tag,*mandatory)):
                yield name+"-source-minus",ffdd,seq,[("D",0,"C"),("D",1,"D")]
            for seq in seqs(ordinary,(tag,alt(minus),*mandatory)):
                yield name+"-bulk-minus",ff,seq,[("D",0,"C"),("S",1,"D")]
    if order==2:
        for name,tag,mandatory in (("rigid-plus",plus,()),("gauge-plus",U.jgauge(0),(mix,)),
                                   ("gauge-minus",U.jgauge(1),(mix,))):
            for seq in seqs((gg,gh,*gs),(tag,alt(plus),*mandatory)):
                yield name+"-bulk-plus",ff,seq,[("D",0,"C"),("S",1,"D")]
        for i in (0,1):
            for j in range(i,2):
                for seq in seqs((gg,gh,*gs),(U.jgauge(i),alt(U.jgauge(j)),mix,mix)):
                    yield f"gauge-{i}-gauge-{j}",ff,seq,[("D",0,"C"),("S",1,"D")]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("destination",type=Path)
    parser.add_argument("--order",type=int,choices=(2,3),required=True)
    args=parser.parse_args()
    tally=defaultdict(lambda:[0,0])
    sums=defaultdict(lambda:[S.Integer(0),S.Integer(0)])
    rows=[]
    for name,src,seq,ext in work(args.order):
        ring=Ring(ext,max(0,3-args.order) if len(ext)!=2 or ext[1][0]=="V" else 0)
        ring.run(src,seq,ext,order=args.order)
        tally[name][0]+=1
        tally[name][1]+=ring.visited
        for label, data in L.store_to_polys(ring.store,ext).items():
            pol=[S.expand(sum(ring.weights[L.ck_load(k)]*S.sympify(v[channel]) for k,v in data.items())) for channel in ("pole","fin")]
            if any(pol):
                rows.append((name,[v.name for v in seq],label,*map(str,pol)))
                for i,u in enumerate(pol):
                    sums[name][i]+=u
    data={"tallies":dict(tally),"sums":{k:list(map(str,map(S.expand,sums[k]))) for k in tally},"nonzero_rows":rows}
    args.destination.parent.mkdir(parents=True,exist_ok=True)
    args.destination.write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data["tallies"],indent=2))
    print(json.dumps(data["sums"],indent=2))
    print("nonzero rows",len(rows))

if __name__=="__main__":
    main()
