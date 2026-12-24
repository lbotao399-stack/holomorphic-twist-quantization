#!/usr/bin/env python3
"""Audit projected explicit hatted gauge-antifield source terms."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

d=Path(__file__).resolve().parent
U=SourceFileLoader("plus",str(d/"check-open-derivative-additional-antifields.py")).load_module()
C=U.C.A.C
L=U.G.L
A=C.A

class ColorRing(L.P.PDRing):
    def evaluate(self,terms,legs,lines,assign,externals,results):
        key=self.colour(terms,lines,assign,externals)
        if key is None or not U.G.SU.R.contract(key[1],U.G.COLOR,3):
            return
        super().evaluate(terms,legs,lines,assign,externals,results)

def run(root):
    from itertools import permutations
    root.mkdir(parents=True,exist_ok=True)
    vertices=tuple(U.G.A.R.R.ORD)
    for j in (0,1):
        tag=U.jgauge(j)
        mix=U.M.mixing()
        data={}
        sequences=set()
        for raw in L.sequences(vertices,2):
            if sum(v.order for v in (tag,mix,*raw))<=3:
                sequences.update(permutations((tag,mix,*raw)))
        for name,src in U.F.relative_sources(False).items():
            for seq in sorted(sequences,key=lambda vs:tuple(x.name for x in vs)):
                key="-".join([str(j),name,*(v.name for v in seq)])
                p=root/(key+".json")
                if not p.exists():
                    ring=ColorRing(A.MD.Model,L.B.Engine(3,2))
                    ring.run(src,seq,U.ext,order=3)
                    raw=L.store_to_polys(ring.store,U.ext)
                    tab={k:{c:t["fin"] for c,t in v.items() if t["fin"]!="0"} for k,v in raw.items()}
                    tab={k:v for k,v in tab.items() if v}
                    tmp=p.with_suffix(".tmp")
                    tmp.write_text(json.dumps(tab,indent=0)+"\n")
                    tmp.replace(p)
                tab=json.loads(p.read_text())
                if tab:
                    data[key]=tab
        print("gauge antifield",j,"nonzero explicitly hatted families",len(data),flush=True)
        assert not data

if __name__=="__main__":
    run(d/"out/open-relative-gauge-antifield-hat-local")
