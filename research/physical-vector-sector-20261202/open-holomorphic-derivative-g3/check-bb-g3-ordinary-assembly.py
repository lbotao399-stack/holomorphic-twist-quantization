#!/usr/bin/env python3
"""Compare the fully sewn ordinary and directly marked g^3 bb projections."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
from run_ff import RS, ORD
root=Path(__file__).resolve().parent
P0=SourceFileLoader("bb_g3_inputs",str(root/"bb-g3-probe-data.py")).load_module()
H=SourceFileLoader("upper_taylor",str(root/"check-bb-g3-ordinary-upper-hats.py")).load_module()
A,B,L,M=H.A,H.B,H.L,H.M

def marked(sample,spin):
    m,pol,l=P0.probe(sample,spin)
    v=(l,*pol)
    ex=[(x,j,"CDE"[j]) for j,x in enumerate(("L","V","V"))]
    E=A.contract_source(RS.operators()["ff"]["E"])
    FF=A.contract_source(RS.operators()["ff"]["O"])
    D0=M.delta0()
    a,b=0j,0j
    for seq in L.sequences(ORD,3):
        if sum(v.order for v in seq)>3:continue
        r=H.Check(m,v,1)
        r.run(E,seq,ex,order=3)
        assert r.pole==0
        a+=r.hat_finite
    for seq in L.sequences(ORD,2,extra=D0):
        if sum(v.order for v in seq)>3:continue
        r=H.Check(m,v,1)
        r.run(FF,seq,ex,order=3)
        assert r.pole==0
        b+=r.hat_finite
    return L.num(a),L.num(b)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--sample",type=int,default=0,choices=(0,1))
    p.add_argument("--spin",type=int,default=0,choices=(0,1))
    args=p.parse_args()
    suffix=P0.suffix(args.sample,args.spin)
    def read(stem):
        return json.loads((root/"out"/("bb-g3-ordinary-"+stem+f"-{suffix}.json")).read_text())
    u_all=read("upper-finite")
    h_all=read("upper-hats")
    assert all(S.sympify(u_all[name]["pole"])==S.sympify(row[0])
               for name,row in h_all.items())
    u=u_all["total"]
    h=h_all["total"]
    b=read("bulk-sewing")["total"]
    r=read("lower-source")["total"]
    pole=sum(map(S.sympify,(u["pole"],b[0],r[0])))
    barred=S.expand(S.expand_log(S.expand(sum(map(S.sympify,(u["finite"],b[1],r[1])))),force=True))
    hat=sum(map(S.sympify,(h[1],b[2],r[2])))
    assert pole==0 and not barred.free_symbols and not barred.has(S.log),(pole,barred)
    finite=S.expand(barred+hat)
    print("ordinary pole",pole,"barred finite",barred,"explicit hats",hat,"total",finite,flush=True)
    mm=marked(args.sample,args.spin)
    print("direct marked per cut",mm,"total",sum(mm),"literal bb",S.expand(-finite/4),flush=True)
    assert S.expand(sum(mm)-finite)==0
if __name__=="__main__":
    main()
