#!/usr/bin/env python3
"""Compare the parametrized engine to the pinned first probe and assemble the second linear subtotal."""
import argparse
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def read(path):
    return json.loads(Path(path).read_text())

def check_original(path):
    data=read(path)
    assert data["probe"]=="original"
    for direction in ("incoming","outgoing"):
        expected=read(H/f"out/open-relative-g3-{direction}-generic-probe-amplitudes.json")["family"]
        for name, ref in expected.items():
            r=data["family"][direction+"-"+name]
            for k in ("pole","barred_finite","explicit_hat_finite"):
                if k in ref:
                    assert S.sympify(r[k])==S.sympify(ref[k]),(name,k,r[k],ref[k])
    print("Parametrized engine reproduces every pinned pole and barred coefficient.")

def assemble(path,upper,dest):
    data=read(path)
    assert data["probe"]=="second"
    rows=data["family"]
    upper=read(upper)
    s={}
    for k in ("pole","barred_finite"):
        a=sum(S.sympify(v[k])*(-1 if n.startswith("outgoing") else 1) for n,v in rows.items())
        b=sum(S.sympify(v[k]) for v in upper.values())
        s[k]=str(S.expand(a+b))
    print(s)
    f=S.sympify(s["barred_finite"])
    assert all(not str(x).startswith("box_") for x in f.free_symbols)
    assert f.coeff(S.Symbol("log_mu2"))==S.sympify(s["pole"])
    if dest:
        dest.write_text(json.dumps(s,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--original",type=Path)
    a.add_argument("--second",type=Path)
    a.add_argument("--upper",type=Path)
    a.add_argument("--dest",type=Path)
    args=a.parse_args()
    if args.original: check_original(args.original)
    if args.second: assemble(args.second,args.upper,args.dest)
