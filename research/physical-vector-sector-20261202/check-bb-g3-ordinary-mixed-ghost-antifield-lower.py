#!/usr/bin/env python3
"""Compute two-field ordinary source graphs sewn into the mixed g^3 Ward row."""
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
T=SourceFileLoader("mixed_upper",str(H/"check-bb-g3-ordinary-mixed-ghost-antifield-upper.py")).load_module()
U,B,L,F=T.U,T.B,T.L,T.F
Q=U.W.Q


def cases(mom,polarization):
    p,q,r=map(np.array,mom)
    v=np.array(polarization)
    c=-2*U.J(1).terms[0].tensor@v
    yield "gauge_vector","VDV",("V","D"),(p+r,q),v
    yield "gauge_gluino_antifield","VDV",("V","D"),(r,p+q),-v
    yield "rigid_vector_antifield","cVdV",("c","Vd"),(p,q+r),c


def run(sample):
    rows={}
    mm,vv=T.PROBES[sample]
    for label,kind,fields,mom,pol in cases(mm,vv):
        ext=[(f,j,"CD"[j]) for j,f in enumerate(fields)]
        probe=tuple(map(int,np.array(mom).ravel()))
        data=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:S.S.Zero)))
        local=defaultdict(lambda:[S.S.Zero,S.S.Zero])
        count=defaultdict(int)
        for mode,src,seq in T.enumerate_packets(kind,2):
            for islocal in (False,True):
                z=Q.Symbolic(ext,islocal)
                if islocal:z.E=B.Engine(2,2)
                sv,vs=(src,seq) if islocal else (T.barred(src),tuple(map(T.barred,seq)))
                if not sv.terms or not all(v.terms for v in vs):continue
                z.run(sv,vs,ext,order=2)
                if islocal:count[mode]+=z.count
                for rt,a in z.values.items():
                    route=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mom))
                    for (k,e),v in a.items():
                        t=sum(L.num(x)*L.num(y) for x,y in zip(v,pol) if x and y)
                        t*=S.prod(x**j for x,j in zip(probe,e))
                        if islocal:
                            if k in (0,1):local[mode][k]+=t
                        elif t:data[mode][route][k]+=t
        rows[label]={}
        for mode,c in count.items():
            if not c:continue
            p=b=S.S.Zero
            for rt,a in data[mode].items():
                pp,ff=F.reduce(rt,[(k,x) for k,x in sorted(a.items()) if x])
                p+=pp
                b+=ff
            p,b=S.expand(p),S.expand(b)
            assert p==local[mode][0],(label,mode,p,local[mode][0])
            values=[p,b,-2*local[mode][1]]
            rows[label][mode]={"pole_barred_finite_hat":list(map(str,values)),"wick":c}
        print(label,rows[label],flush=True)
    total=[S.expand(sum(S.sympify(r["pole_barred_finite_hat"][i]) for v in rows.values() for r in v.values())) for i in range(3)]
    upper=json.loads(T.output("upper",sample).read_text())
    assert tuple(map(tuple,upper["momenta"]))==mm and tuple(upper["vector_polarization"])==vv
    combined=[S.expand(a+S.sympify(b)) for a,b in zip(total,upper["upper_pole_barred_finite_hat"])]
    triangles=lambda expr:{str(x) for x in expr.free_symbols if str(x).startswith("triangle_")}
    cancelled=sorted(triangles(total[1]))
    assert len(cancelled)==3 and not (set(cancelled)&triangles(combined[1]))
    p,q,r=map(np.array,mm)
    def name(a,b):
        return "triangle_"+"_".join(map(str,sorted((a@a,b@b,(a+b)@(a+b)))))
    assert triangles(combined[1])=={name(p,q),name(p,r)}
    if sample==0:assert combined[0]==2+6*S.I
    print("ordinary lower sum",total,flush=True)
    print("ordinary source subtotal",combined,flush=True)
    T.output("lower",sample).write_text(json.dumps({
        "marked_used_as_input":False,"momenta":mm,"vector_polarization":vv,"exterior_colors":[1,2,3],
        "packets":rows,"lower_pole_barred_finite_hat":list(map(str,total)),
        "cancelled_triangle_tags":cancelled,
        "source_subtotal_pole_barred_finite_hat":list(map(str,combined))},indent=2)+"\n")

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--sample",type=int,choices=range(len(T.PROBES)),default=0)
    run(cli.parse_args().sample)
