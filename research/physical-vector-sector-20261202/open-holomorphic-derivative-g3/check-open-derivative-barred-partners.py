#!/usr/bin/env python3
"""Compare all sampled higher-propagator source-partner poles to independent tables."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sys
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
I=SourceFileLoader("sectors",str(d/"integrate-open-derivative-barred-sectors.py")).load_module()
G=I.T.G
U,A,L,O=G.SU,G.SU.A,G.L,G.SU.O

def substitutions(sample):
    q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
    l,v1,v2=[A.LEGS[j][k] for j,k in enumerate(("L","V","V"))]
    subs=dict(zip(l,map(S.Integer,G.LS.real)))
    a4=S.Matrix(L.A4)
    for i,p in enumerate((q,p1,p2)):
        subs.update(zip(p,a4*S.Matrix(sample[i])))
    subs.update(zip(v1,a4*S.Matrix(sample[1])))
    subs.update(zip(v2,a4*S.Matrix(tuple(map(int,G.VS.real)))))
    return subs,dict(zip(A.LEGS[0]["V"],(l[2],l[3],0,0)))

def reference(out,mode,m,sample):
    files={
        "plain":"open-relative-vvv/simplex-partial.json",
        "connection":"open-relative-vvv/simplex-connection.json",
        "anti":"open-relative-incoming-antifield-simplex.json",
        "rigid":"open-relative-outgoing-rigid-simplex.json",
        "gauge":"open-relative-outgoing-gauge-simplex.json"}
    raw=U.U.read(out/files[mode])
    raw={k:v for k,v in raw.items() if len(k.split(" :: ")[1].split(","))==m}
    a=U.evaluate(O.unpack_table(raw),G.COLOR)
    subs,var=substitutions(sample)
    if mode in ("plain","connection"):
        a=-2*a.xreplace(var)
    if mode=="anti":
        a=a.xreplace({A.LEGS[0]["D"]:A.equation()})
    return S.nsimplify(a.xreplace(subs))

def main():
    out,series=map(Path,sys.argv[1:3])
    tab={}
    for s,sample in enumerate(G.SAMPLES):
        acc=defaultdict(lambda:S.Integer(0)); fin=defaultdict(complex); by_rank=defaultdict(complex)
        counts=defaultdict(int)
        error=0.; independent=0.
        for f in sorted(series.glob(f"*-{s}-*.json")):
            mode=f.name.split("-")[0]
            data=json.loads(f.read_text())
            for rt,_,_,terms in data:
                routes=tuple(tuple(map(int,p)) for p in np.array(rt)@sample)
                if len(set(routes))==1:
                    continue
                m=len(routes)
                fam=I.moments(terms,m)
                pole=I.exact_pole(routes,fam)
                p36,z36=I.integrate(routes,fam,36,1)
                p22,z22=I.integrate(routes,fam,22,1)
                assert abs(p36-complex(pole))<1e-9*max(1,abs(p36))
                _,z72=I.integrate(routes,fam,48,2)
                assert abs(sum(z72.values())-sum(z36.values())-complex(pole)*np.log(2))<1e-7
                zD=I.duffy(routes,fam,240,1)
                independent=max(independent,*(abs(v-zD[r]) for r,v in z36.items()))
                acc[mode,m]+=pole
                fin[mode,m]+=sum(z36.values())
                counts[mode,m]+=1
                for r,v in z36.items():
                    by_rank[mode,m,r]+=v
                error=max(error,*(abs(v-z22[r]) for r,v in z36.items()))
        for m in (3,4):
            for mode in ("plain","connection","anti","rigid","gauge"):
                expected=reference(out,mode,m,sample)
                assert S.simplify(acc[mode,m]-expected)==0,(s,mode,m,acc[mode,m],expected)
                print(s,mode,m,counts[mode,m],acc[mode,m],fin[mode,m],flush=True)
        assert error<1e-7,error
        assert independent<1e-7,independent
        print("maximum observed 22-vs-36 node deviation",error)
        print("maximum observed sector-vs-Duffy deviation",independent)
        tab[s]=(counts,acc,fin,by_rank)
    return tab

if __name__=="__main__":
    main()
