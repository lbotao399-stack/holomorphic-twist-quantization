#!/usr/bin/env python3
"""Integrate the remaining linear incoming open-source operators in barred BMHV."""
import argparse
import json
from pathlib import Path
from importlib.machinery import SourceFileLoader
from collections import defaultdict
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
C=SourceFileLoader("boxes",str(H/"check-open-derivative-g3-complete-box-cuts.py")).load_module()
G,L,M=C.G,C.L,C.MASTER
FAMILIES=("gluino-pair","bulk-plus","vector-antifield","antighost","gauge-plus","gauge-minus")

def collect(name):
    mom=np.array(G.MOM)
    pol=tuple(map(np.array,G.POL))
    ext_colors=G.COLOR
    raw=defaultdict(lambda:defaultdict(complex))
    layout=[]
    for tag,src,seq,ext in C.census(box_only=False):
        if tag!=name:
            continue
        mapping=name.replace("gauge-","bulk-")
        for j,(mm,pp,sgn) in enumerate(C.X.partners(mapping,mom,pol[1:],pol[0])):
            colors=ext_colors if not j else (*ext_colors[:3],ext_colors[4],ext_colors[3])
            ring=C.CutRing(ext,mm,pp,sgn*(-1)**j,colors,box_only=False)
            ring.run(src,seq,ext,order=3)
            graph=[]
            for rt,ts in sorted(ring.rows.items()):
                rt=tuple(sorted(tuple(map(int,v)) for v in np.array(rt)@mm))
                for k,z in ts.items():
                    if z:
                        raw[rt][k]+=z
                if any(ts.values()):
                    graph.append(rt)
            if graph:
                layout.append(dict(source=src.name,sequence=[t.name for t in seq],
                                   exchanged=bool(j),routes=graph))
    print(name,"ordered nonzero graph-route records",sum(len(q["routes"]) for q in layout),flush=True)
    return {r:tuple((k,str(L.num(v))) for k,v in sorted(ts.items()) if v)
            for r,ts in raw.items() if any(ts.values())},layout

def run(name,receipt):
    raw,layout=collect(name)
    total=[S.S.Zero,S.S.Zero]
    saved=[]
    cuts={}
    for rt,row in sorted(raw.items()):
        p,f=M.reduce(rt,row)
        if len(set(rt))==4:
            master=M.scalar_symbol(tuple(dict.fromkeys(rt)))
            # C.X.cut fixes an ordered zero shift; sorting may move zero.
            ordered=((0,0,0,0),)+tuple(r for j,r in enumerate(rt) if j!=rt.index((0,0,0,0)))
            cut=C.X.cut(ordered,row)
            assert S.expand(f).coeff(master)==cut,(name,master,cut)
            cuts[str(master)]=cuts.get(str(master),0)+cut
        total[0]+=p
        total[1]+=f
        saved.append(dict(routes=rt,pole=str(p),finite=str(f),numerator=row))
    vals=list(map(S.expand,total))
    if receipt is not None:
        for box,byfamily in receipt["masters"].items():
            assert S.expand(cuts.get(box,0))==S.sympify(byfamily["rows"].get(name,"0")),(name,box,cuts)
    assert vals[1].coeff(M.LOG)==vals[0]
    print(name,"routes",len(saved),"pole",vals[0],"finite",vals[1],flush=True)
    return {"pole":str(vals[0]),"barred_finite":str(vals[1]),"records":saved,"wick_layout":layout,
            "scalar_master_routes":{str(k):v for k,v in sorted(M.MASTER.items(),key=lambda q:str(q[0]))}}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("family",choices=FAMILIES)
    p.add_argument("dest",type=Path)
    p.add_argument("--amplitudes",type=Path)
    p.add_argument("--box-receipt",type=Path,default=H/"out/open-relative-g3-box-corrected-validated.json")
    a=p.parse_args()
    receipt=json.loads(a.box_receipt.read_text())
    payload=run(a.family,receipt)
    a.dest.write_text(json.dumps(payload,indent=1)+"\n")
    if a.amplitudes:
        for row in payload["records"]:
            row.pop("numerator")
        a.amplitudes.write_text(json.dumps(payload,separators=(",",":"))+"\n")

if __name__=="__main__":
    main()
