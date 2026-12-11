#!/usr/bin/env python3
"""Replay a non-calibration color tuple in the original scalar Wick evaluator."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
P=SourceFileLoader('legacy_primitive',str(H/'replay-open-derivative-g4-complete-marked.py')).load_module()

def main():
    p=ArgumentParser()
    p.add_argument('infile',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--input-color-probe',nargs=7,type=int,default=(1,2,1,1,2,2,3))
    a=p.parse_args()
    d=json.loads(a.infile.read_text())
    k=list(a.input_color_probe)
    j=d["probes"].index(k)
    old=P.settings
    def settings(n):
        m,pol,_=old(n)
        return m,pol,tuple(k)
    P.settings=settings
    rows=[]
    for key,v,_ in d['rows']:
        s,q,*r=key.split('/')
        row=(s,int(q),tuple(r))
        vals={}
        for m in ("taylor","simplex"):
            k1,z=P.compute_row((5,m,True,row))
            assert k1==key and S.sympify(z["finite"])==S.sympify(v[j]),(key,m,z,v[j])
            vals[m]=z
        assert vals["taylor"]==vals["simplex"]
        rows.append([key,vals["taylor"]])
    o={"independent_fixed_color_probe":k,"direct_scalar_agreement":rows,"checked":len(rows)}
    a.out.write_text(json.dumps(o,indent=2)+'\n')
    print(o,flush=True)
if __name__=="__main__":main()
