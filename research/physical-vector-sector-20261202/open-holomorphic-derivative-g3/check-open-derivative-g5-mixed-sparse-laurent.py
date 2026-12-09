#!/usr/bin/env python3
"""Exact comparison of sparse Laurent accumulation to independently saved results."""
import argparse
import json
from importlib.machinery import SourceFileLoader
from pathlib import Path
from time import monotonic
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader("sparse",str(H/"fast-open-derivative-g5-mixed-upper-laurent.py")).load_module()
R=A.R

def compare(certificate):
    a=json.loads(certificate.read_bytes())
    r=tuple(map(tuple,a["route"]))
    terms=tuple((tuple(e),S.sympify(z)) for e,z in a["numerator"])
    p=S.sympify(a["pole"])
    t=monotonic()
    x=R.work((a["channel"],a["slot"],r),(terms,p,S.S.Zero,1))
    assert S.sympify(x[3])==p and S.expand(S.sympify(x[4])-S.sympify(a["finite"]))==0
    return {"case":certificate.name,"pinches":x[-1],"seconds":round(monotonic()-t,3),
            "uniform_master_coefficients":len(x[5])}

def main():
    p=argparse.ArgumentParser();p.add_argument("dest",type=Path);p.add_argument("samples",nargs="+",type=Path)
    p.add_argument("--dense",action="store_true")
    a=p.parse_args()
    if not a.dense:A.install()
    res=[]
    for c in a.samples:
        r=compare(c);print(r,flush=True);res.append(r)
    a.dest.write_text(json.dumps(res,indent=1)+"\n")
if __name__=="__main__":main()
