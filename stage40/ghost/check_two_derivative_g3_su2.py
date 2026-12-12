#!/usr/bin/env python3
"""Verify the barred three-field g^3 bare sum at arbitrary projected jets."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json

import sympy as S

from check_two_derivative_su2 import eps
from graphs_two_derivatives import L

COLORS=range(1,4)
EXTERIORS=list(product(COLORS,repeat=5))
EXT=[("L",0,"C"),("L",1,"D"),("V",2,"E")]

def value(key, labels):
    f,d=json.loads(key)
    names=sorted({x for row in f+d for x in row}-set("ABCDE"))
    fixed=dict(zip("ABCDE",labels))
    answer=0
    for c in product(COLORS,repeat=len(names)):
        ix=fixed|dict(zip(names,c))
        answer+=prod(eps(*(ix[k] for k in row)) for row in f)*prod(ix[x]==ix[y] for x,y in d)
    return answer

def evaluate(raw):
    parsed={k:[S.expand(S.sympify(q)) for q in z] for k,z in raw.items()}
    sum_by_color={}
    for colors in EXTERIORS:
        out=[S.S.Zero,S.S.Zero]
        for key,z in parsed.items():
            w=value(key,colors)
            if w:
                for i in range(2):
                    out[i]+=w*z[i]
        sum_by_color[colors]=list(map(S.expand,out))
    return sum_by_color

def main():
    p=ArgumentParser(description=__doc__)
    for n in ("input","output"):
        p.add_argument(n,type=Path)
    a=p.parse_args()
    raw=a.input.read_bytes()
    data=json.loads(raw)
    cut={}
    open_checks=0
    for part,t in data["independent_engine_operator_and_bulk"].items():
        proj={k:[S.expand(2*S.I*L.bps_part(S.sympify(q),EXT)) for q in row] for k,row in t.items()}
        assert all(z[0]==0 for z in proj.values())
        open_checks+=len(proj)
        if part=='bulk':
            assert all(z[1]==0 for z in proj.values())
            open_checks+=len(proj)
        cut[part]=evaluate(proj)
    total=evaluate(data["physical_projected_sum"])
    perm={}
    for field in ("Lb","pp"):
        for j in range(2):
            for k in range(2):
                perm[S.Symbol(f"{field}{j}_{k}")]=S.Symbol(f"{field}{1-j}_{k}")
    probes=[]
    for c,(p,f) in total.items():
        swap=(c[0],c[1],c[3],c[2],c[4])
        for k,x in enumerate((p,f)):
            assert S.expand(x+total[swap][k].xreplace(perm))==0,(c,k,x)
            assert S.expand(x-cut['operator'][c][k]-cut['bulk'][c][k])==0,(c,k,x)
        if p or f:
            probes.append([c,[str(p),str(f)]])
    out={"scope":"Bare projected g^3 mixed ghost row of two ordinary derivatives, with no finite pair counterterm.",
         "input_sha256":sha256(raw).hexdigest(),
         "projected_open_color_zero_checks":open_checks,
         "number_of_su2_color_tuples":len(EXTERIORS),
         "coupled_color_and_exterior_exchange_checks":4*len(EXTERIORS),
         "total_nonzero_poles":sum(bool(p) for p,f in total.values()),
         "total_nonzero_finite":sum(bool(f) for p,f in total.values()),
         "separate_cut_nonzero_counts":{k:[sum(bool(q[i]) for q in t.values()) for i in range(2)] for k,t in cut.items()},
         "rows":probes}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print({k:v for k,v in out.items() if k!="rows"},probes[:1],flush=True)

if __name__=="__main__":
    main()
