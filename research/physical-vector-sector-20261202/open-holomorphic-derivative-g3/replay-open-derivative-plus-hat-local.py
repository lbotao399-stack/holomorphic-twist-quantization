#!/usr/bin/env python3
"""Checkpoint projected explicit hatted plus-antifield source terms."""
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
    root.mkdir(parents=True,exist_ok=True)
    q=L.vec_mu(0,"p")
    cv=A.MD.CV
    e=S.expand(S.I*sum(q[i]*(cv.C4*cv.GAMMA[i])[0,j]*A.LEGS[0]["L"][j]
                       for i in range(4) for j in range(4)))
    assert e==-A.LEGS[0]["L"][2]*A.LEGS[0]["p"][3]+A.LEGS[0]["L"][3]*A.LEGS[0]["p"][2]
    data={}
    vertices=(U.G.A.R.R.g3,U.G.A.R.R.g4)
    for name,src in U.F.relative_sources(False).items():
        for seq in L.sequences(vertices,2,extra=U.jrigid(0)):
            if sum(v.order for v in seq)>3:
                continue
            key="-".join([name,*(v.name for v in seq)])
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
            print(key,len(tab),sum(map(len,tab.values())),flush=True)
            for k,v in tab.items():
                data[key+" "+k]=v
    pol=C.U.evaluate(C.O.unpack_table(data),U.G.COLOR).xreplace({A.LEGS[0]["D"]:e})
    for s in (-1,0,1,2):
        k=((1,s,2,2*s),(0,1,0,2),(1,-1,1,0))
        subs,_=C.P.substitutions(k)
        new=S.nsimplify(pol.xreplace(subs))
        print("s",s,"new source hat",new,flush=True)

if __name__=="__main__":
    run(d/"out/open-relative-plus-hat-local")
