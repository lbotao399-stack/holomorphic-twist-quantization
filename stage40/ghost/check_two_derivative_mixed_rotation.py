#!/usr/bin/env python3
"""Direct mixed-direction check of the dotted-spin rotation on bare Wick words."""
from argparse import ArgumentParser
from collections import defaultdict
import json
from multiprocessing import Pool
from pathlib import Path
import re
import sympy as S

import graphs_two_derivatives as G

EXT = [("L",0,"C"), ("L",1,"D"), ("V",2,"E"), ("V",3,"F")]
TIME = S.Symbol("rotation_parameter")
ROT = {}
for kind, inds in (("Lb",(0,1)), ("Vp",(2,3))):
    for j in inds:
        x,y = (S.Symbol(f"{kind}{j}_{k}") for k in range(2))
        ROT[x], ROT[y] = x + TIME*y, y - TIME*x

def group(records):
    out = defaultdict(lambda: S.S.Zero)
    for path, colors in records.items():
        stripped = re.sub(r"d[01]s[0-9]+", "", path)
        for color, data in colors.items():
            for key in ("fin","pole"):
                out[stripped,color,key] += S.sympify(data[key])
    return {k:S.expand(G.L.bps_part(v,EXT)) for k,v in out.items()}

def entry(job):
    index, channel, words, first = job
    ch,_,seq,sign = G.tasks(0)[index]
    assert ch==channel and words==[v.name for v in seq]
    ghost = G.MD.ghost_c("A")
    f = (G.MD.E_f if channel=="operator" else G.MD.f_part)("B")
    src = G.MD.product(ghost,G.T.dletter(f,(0,1)),"E" if channel=="operator" else "O")
    if channel=="operator":
        src=G.MD.scaled(src,-1)
    mixed = G.graphs(src,[seq],sign)
    a,b=map(group,(first,mixed))
    mismatches=[]
    nonzero=0
    for key in sorted(a.keys()|b.keys()):
        predicted=S.expand(a.get(key,S.S.Zero).xreplace(ROT)).coeff(TIME)/2
        actual=b.get(key,S.S.Zero)
        if actual or predicted:
            nonzero+=1
        if S.expand(predicted-actual)!=0:
            mismatches.append([key,str(predicted),str(actual)])
    return [index,channel,words,len(a.keys()|b.keys()),nonzero,mismatches]

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("first",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--words",nargs="+",type=int,default=(326,333,1648,1677))
    a=p.parse_args()
    tasks=json.loads(a.first.read_text())["rows"]
    with Pool(min(4,len(a.words))) as pool:
        rows=list(pool.map(entry,[tasks[j] for j in a.words]))
    a.output.write_text(json.dumps({"scope":"Direct mixed derivative in selected bare Wick words, compared before color evaluation.", "rows":rows},indent=2)+"\n")
    print([(r[:5], len(r[-1])) for r in rows],flush=True)
    assert not any(r[-1] for r in rows)
    assert all(r[-2]>0 for r in rows)
if __name__=="__main__":
    main()
