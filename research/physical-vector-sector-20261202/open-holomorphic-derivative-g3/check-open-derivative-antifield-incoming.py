#!/usr/bin/env python3
"""Exact checks of the ordinary incoming antifield row, retaining source transfer."""
import argparse
import importlib.util
import json
from pathlib import Path
import sympy as S
from lib36 import LEGS, MD, vec_mu

d=Path(__file__).resolve().parent
f=importlib.util.spec_from_file_location("outgoing_check",d/"check-open-derivative-outgoing-pole.py")
O=importlib.util.module_from_spec(f)
f.loader.exec_module(O)

def equation():
    cv=MD.CV
    momenta=vec_mu(0,"p")
    return S.expand(S.I*sum(momenta[mu]*(cv.C4*cv.GAMMA[mu])[cv.L_MINUS,j]*LEGS[0]["L"][j]
                           for mu in range(4) for j in range(4)))

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("taylor",type=Path)
    arg.add_argument("simplex",type=Path)
    arg.add_argument("--export",type=Path)
    a=arg.parse_args()
    t=json.loads(a.taylor.read_text())
    s=json.loads(a.simplex.read_text())
    assert t==s
    v1,p1=LEGS[1]["V"],LEGS[1]["p"]
    v2,p2=LEGS[2]["V"],LEGS[2]["p"]
    q=LEGS[0]["p"]
    L=LEGS[0]["L"]
    spectator=LEGS[0]["D"]
    vecswap=dict(zip((*v1,*p1,*v2,*p2),(*v2,*p2,*v1,*p1)))
    variables=(spectator,*v1,*v2,*q,*p1,*p2)
    neutral=(1,2,3,3,3)
    f1=p1[1]*v1[0]-p1[0]*v1[1]
    f2=p2[1]*v2[0]-p2[0]*v2[1]
    b=q[1]*L[2]-q[0]*L[3]
    eom=equation()
    assert eom==b
    print("EOM:",eom)
    derived={}
    for mode in ("source","bulk","sum"):
        dat={k:row for k,row in t.items() if mode=="sum" or k.split()[0]==mode}
        out=O.unpack_table(dat)
        tr=O.trace(out)
        assert O.trace(O.crossed(out,{"A":"B","B":"A"},{}))=={k:-v for k,v in tr.items()}
        assert O.trace(O.crossed(out,{"D":"E","E":"D"},vecswap))==tr
        for val in out.values():
            for mon in S.Poly(val,*variables).monoms():
                assert [mon[0],sum(mon[1:5]),sum(mon[5:9]),sum(mon[9:])]==[1,1,1,1]
        z=O.su2(out,neutral)
        coef={"source":S.Rational(3,4),"bulk":S.S.One,"sum":S.Rational(7,4)}[mode]
        assert z==S.expand(coef*spectator*(v1[0]*f2+v2[0]*f1))
        eq=S.expand(z.xreplace({spectator:eom}))
        longitudinal=S.factor(eq.xreplace(dict(zip(v1,p1))))
        assert S.expand(longitudinal-coef*p1[0]*b*f2)==0
        print(mode,len(dat),sum(map(len,dat.values())),len(out),len(tr))
        print("neutral raw pole:",S.factor(z))
        print("induced longitudinal pole:",longitudinal)
        if mode=="sum" and a.export:
            a.export.write_text(json.dumps([[c,str(p)] for c,p in sorted(out.items())],indent=0)+"\n")
        derived[mode]=S.expand(longitudinal)
    assert S.expand(derived["source"]+derived["bulk"]-derived["sum"])==0

if __name__=="__main__":
    main()
