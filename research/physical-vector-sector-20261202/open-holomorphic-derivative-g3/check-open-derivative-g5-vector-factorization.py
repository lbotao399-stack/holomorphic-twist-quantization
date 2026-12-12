#!/usr/bin/env python3
"""Reproduce the independent incoming six-denominator numerator and its local terms."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
H=Path(__file__).resolve().parent
r=SourceFileLoader("lower",str(H/"replay-open-derivative-g5-ordinary-vector-lower-local.py")).load_module()

def main():
    p=argparse.ArgumentParser();p.add_argument("reference",type=Path);a=p.parse_args()
    out=r.Payload(5).word("partial",0,"ccccc")
    base=json.loads(a.reference.read_bytes())
    data={tuple(map(tuple,s)):[(tuple(k),r.S.sympify(z)) for k,z in ro] for _,s,ro,*_ in base["rows"]}
    bar={p:[(k[:-1],z) for k,z in row if not k[-1]] for p,row in out.items()}
    assert {p:row for p,row in bar.items() if row}==data
    hp={tuple(map(tuple,s)):[r.S.sympify(x),r.S.sympify(y)] for _,s,_,x,y in base["rows"]
        if r.S.sympify(x) or r.S.sympify(y)}
    assert r.expected_local(out)==hp
    print("All",len(data),"hexagon orientations match every barred monomial and both local coefficients.")
if __name__=="__main__":main()
