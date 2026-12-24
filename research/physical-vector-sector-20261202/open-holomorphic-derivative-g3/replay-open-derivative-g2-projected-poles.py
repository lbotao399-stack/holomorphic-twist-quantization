#!/usr/bin/env python3
"""Symbolic physical pole numerators before sewing; no comparison input."""
import argparse
from itertools import permutations
import json
from pathlib import Path

BULK = __import__("check-open-derivative-g2-two-point-bulk-sewing")
G,R = BULK.G,BULK.G.W.W.R
B,L,M = G.B,G.W.L,G.M
ROOT = Path(__file__).resolve().parent
OUT = ROOT/"out"/"open-relative-g2-projected-poles.json"


def families():
    ff=G.W.coupled_source
    gg,ym,gh,ym4=R.R.ORD
    ext2v=[("V",0,"C"),("V",1,"D")]
    ext2l=[("L",0,"C"),("L",1,"D")]
    yield "vector vector",[ff(0),[ym,ym],ext2v,3]
    yield "vector vector quartic",[ff(0),[ym4],ext2v,3]
    yield "vector vector nonlinear",[ff(1),[ym],ext2v,3]
    yield "gluino gluino",[ff(0),[gg,gg],ext2l,2]
    for field,v in (("Vd",L.v_dd_vertex()),("cb",gh)):
        # The opposite four cycle orders do not connect the two
        # vectors at the source to the species at the quadratic mixing.
        ext=[("L",0,"C"),(field,1,"D")]
        for seq in permutations((gg,v,M.mixing())):
            yield field+" "+"|".join(x.name for x in seq),[ff(0),seq,ext,2 if field=="cb" else 1]
    for j in (0,1):
        curv=G.vertex(j)
        ext=[("D",0,"C"),("V",1,"D")]
        if j==1:
            for kind in ("connection","partial"):
                yield str(j)+" source "+kind,[G.src(True,1,kind),[ym],ext,2]
        for kind in ("connection","partial"):
            yield str(j)+" rigid "+kind,[G.src(False,1,kind),[curv],ext,2]
        for seq in ([ym,curv],[curv,ym]):
            yield str(j)+" triangle "+"|".join(x.name for x in seq),[G.src(False,0,"partial"),seq,ext,2]


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=OUT)
    a=ap.parse_args()
    R.enable_scaled_angular()
    data={}
    for name,(src,seq,ext,emax) in families():
        val=L.run_family(src,[seq],ext,2,emax)
        vals={k:{c:x["pole"] for c,x in row.items() if x["pole"]!="0"} for k,row in val.items()}
        data[name]={k:row for k,row in vals.items() if row}
        print(name,len(data[name]),flush=True)
        a.output.write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    main()
