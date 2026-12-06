#!/usr/bin/env python3
"""Direct hatted check of the previously omitted lower antifield sources."""
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from pathlib import Path
import sympy as S
d=Path(__file__).resolve().parent
H=SourceFileLoader("hats",str(d/"replay-open-derivative-plus-hat-local.py")).load_module()
U,L,A,C=H.U,H.L,H.A,H.C
ext=[("D",0,"C"),("V",1,"D")]

@lru_cache(None)
def weight(c):
    f,ds=c
    vals={"A":3,"B":8,"C":3,"D":8}
    extra=sorted({i for p in (*f,*ds) for i in p}-vals.keys())
    wt=0
    for v in product(range(1,9),repeat=len(extra)):
        z=vals|dict(zip(extra,v))
        if not all(z[a]==z[b] for a,b in ds):continue
        w=S.Integer(1)
        for a in ds:
            if z[a[0]]==8:w*=3
        for t in f:
            w*=U.G.SU.R.SU3.get(tuple(z[i] for i in t),0)
        wt+=w/3**(v.count(8)+1)
    return wt

class Ring(L.P.PDRing):
    def evaluate(self,terms,legs,lines,assign,externals,results):
        ck=self.colour(terms,lines,assign,externals)
        if ck is not None and weight(ck[1]):
            super().evaluate(terms,legs,lines,assign,externals,results)

def run():
    vs=(U.G.A.R.R.g3,U.G.A.R.R.g4)
    v3=tuple(U.G.A.R.R.ORD)
    for label,j in (("plus",0),("gauge",0),("gauge",1)):
        tag=U.jrigid(j) if label=="plus" else U.jgauge(j)
        if label=="plus":
            seqs=[x for x in L.sequences(vs,1,extra=tag) if sum(v.order for v in x)<=2]
        else:
            mix=U.M.mixing()
            seqs=set()
            for raw in L.sequences(v3,1):
                if sum(v.order for v in (tag,mix,*raw))<=2:
                    seqs.update(permutations((tag,mix,*raw)))
            seqs=sorted(seqs,key=lambda xs:tuple(v.name for v in xs))
        result=0
        for name,src in U.F.relative_sources(False).items():
            for seq in seqs:
                r=Ring(A.MD.Model,L.B.Engine(2,2))
                r.run(src,seq,ext,order=2)
                raw=L.store_to_polys(r.store,ext)
                for tab in raw.values():
                    for c,v in tab.items():
                        result+=weight(L.ck_load(c))*S.sympify(v["fin"])
        print(label,j,"explicit hatted result",S.expand(result),flush=True)
        assert S.expand(result)==0

if __name__=="__main__":
    run()
