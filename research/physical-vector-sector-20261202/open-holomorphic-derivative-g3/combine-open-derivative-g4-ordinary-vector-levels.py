#!/usr/bin/env python3
"""Combine vector levels and isolate what remains of the incoming projection."""
import argparse
import json
from pathlib import Path
import sympy as S

def numbers(d):
    return tuple(S.sympify(d[s]) for s in ("pole","barred_finite","explicit_hat_finite"))

def add(rows):
    p,f,h=map(lambda a:S.expand(sum(a)),zip(*rows))
    assert S.expand(f.coeff(S.Symbol("log_mu2"))-p)==0
    return dict(pole=str(p),barred_finite=str(f),explicit_hat_finite=str(h),
                boxes=sum(x.name.startswith("box_") for x in f.free_symbols),
                triangles=sum(x.name.startswith("triangle_") for x in f.free_symbols))

def main():
    a=argparse.ArgumentParser()
    a.add_argument("upper",type=Path)
    a.add_argument("lower",type=Path)
    a.add_argument("dest",type=Path)
    args=a.parse_args()
    upper=json.loads(args.upper.read_text())
    lower=json.loads(args.lower.read_text())
    low=add(numbers(v) for v in lower["topologies"].values())
    vector=add((numbers(upper["families"]["vector"]),numbers(low)))
    partial=add((numbers(upper["partial_upper_sum"]),numbers(low)))
    out=dict(vector_lower=low,pure_vector_full=vector,partial_incoming_with_vector_lower=partial)
    args.dest.write_text(json.dumps(out,indent=2)+"\n")
    for k,r in out.items():
        print(k,{k:v for k,v in r.items() if k!="barred_finite"})

if __name__=="__main__":main()
