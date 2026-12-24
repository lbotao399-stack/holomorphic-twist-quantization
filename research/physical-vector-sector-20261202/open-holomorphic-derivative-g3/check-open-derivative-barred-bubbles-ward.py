#!/usr/bin/env python3
"""Keep independently routed barred bubble logarithms on the SU(3) Ward witness."""
import argparse
from ast import literal_eval
from collections import defaultdict
import importlib.util
import json
from pathlib import Path

d=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location("su3",d/"check-open-derivative-su3-single-longitudinal.py")
U=importlib.util.module_from_spec(s)
s.loader.exec_module(U)
A,O,S=U.A,U.O,U.S

def read(p):
    return json.loads(p.read_text())

def main():
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    args=p.parse_args()
    d=args.out
    bdir=d/"open-relative-all-finite-bubbles"
    q,p1,p2=[A.LEGS[i]["p"] for i in range(3)]
    l,v1,v2=[A.LEGS[i][k] for i,k in enumerate(("L","V","V"))]
    vary=dict(zip(A.LEGS[0]["V"],(l[2],l[3],0,0)))
    long=dict(zip(v1,p1))
    configs={
        "partial":read(d/"open-relative-vvv/simplex-partial.json"),
        "connection":read(d/"open-relative-vvv/simplex-connection.json"),
        "rigid":read(d/"open-relative-outgoing-rigid-simplex.json"),
        "gauge":read(d/"open-relative-outgoing-gauge-simplex.json"),
        "antifield":read(d/"open-relative-incoming-antifield-simplex.json"),
    }
    chosen=(3,8,2,1,8)
    combined=defaultdict(lambda:S.S.Zero)
    for mode,temp in configs.items():
        finite=read(bdir/f"{mode}.json")
        other=read(bdir/f"interior-{mode}.json")
        assert finite==other
        ordinary={}
        for k,r in temp.items():
            terms=k.split(" :: ")[1].split(",")
            if len(terms)==2:
                ordinary[k]=r
        assert ordinary.keys() <= finite.keys(),mode
        def contraction(key,row):
            v=U.evaluate(O.unpack_table({key:row}),chosen)
            if mode in ("partial","connection"):
                v=-2*v.xreplace(vary)
            if mode=="antifield":
                v=v.xreplace({A.LEGS[0]["D"]:A.equation()})
            if mode in ("rigid","gauge"):
                v=-v
            return v.xreplace(long)
        logs=defaultdict(lambda:S.S.Zero)
        const=S.S.Zero
        for k,r in finite.items():
            subset=tuple(sorted(int(leg[1:]) for leg,pos in literal_eval(k.split(" :: ")[-1]) if pos==1))
            assert subset and len(subset)==len(set(subset))
            const+=contraction(k,r)
            if k in ordinary:
                logs[subset]+=contraction(k,ordinary[k])
        for key,value in logs.items():
            combined[key]+=value
        combined["finite"]+=const
        nz={key:S.factor(value) for key,value in logs.items() if S.expand(value)}
        print(mode, len(finite),sum(map(len,finite.values())),sorted(nz.items()),"constant",S.factor(const),flush=True)
    print("Total upper bubbles")
    for k,v in combined.items():
        if S.expand(v):
            print(k,S.factor(v))
    a=(q[0]+p1[0])
    b=p2[0]
    E1=p1[1]*l[2]-p1[0]*l[3]
    F2=p2[1]*v2[0]-p2[0]*v2[1]
    combined[2,]+=(-9*a+14*b)*E1*F2/4
    combined[0,1]+=(-18*a+12*b)*E1*F2/4
    combined["finite"]+=(-162*a+157*b)*E1*F2/12
    Eq=q[1]*l[2]-q[0]*l[3]
    expected = {
        (0,): 3*F2*(2*q[0]*E1-3*p1[0]*Eq)/8,
        (0,1): -3*F2*(3*a-2*b)*E1/8,
        "finite": -3*F2*((q[0]+3*p1[0]-2*b)*E1+3*p1[0]*Eq)/4,
    }
    assert all(S.expand(combined[k]-expected.get(k,0))==0
               for k in set(combined)|set(expected))
    print("Total with the lower source bubble; spectator scale cancels exactly.")
    for k,v in combined.items():
        if S.expand(v):
            print(k,S.factor(v))

if __name__=="__main__":
    main()
