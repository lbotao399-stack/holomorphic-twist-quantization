#!/usr/bin/env python3
"""Combine independently integrated intrinsic gaugino-antifield pieces."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json

H=Path(__file__).resolve().parent
V=SourceFileLoader("vector_levels",str(H/"combine-open-derivative-g4-ordinary-vector-levels.py")).load_module()
def read(p):return json.loads(p.read_text())

def main():
    a=argparse.ArgumentParser()
    a.add_argument("vector_levels",type=Path)
    a.add_argument("antifield_lower",type=Path)
    a.add_argument("dest",type=Path)
    args=a.parse_args()
    vector,anti=read(args.vector_levels),read(args.antifield_lower)
    chans={k:d["total"] for k,d in anti["channels"].items()}
    expected={"rigid-plus","rigid-minus","source-minus"}
    assert chans.keys()==expected
    all_lower=V.add([V.numbers(r) for r in chans.values()])
    partial=V.add([V.numbers(all_lower),V.numbers(vector["partial_incoming_with_vector_lower"])])
    out={"gaugino_antifield_lower_total":all_lower,
         "combined_incoming_partial":partial}
    args.dest.write_text(json.dumps(out,indent=2)+"\n")
    for k,r in out.items():
        print(k,{k:v for k,v in r.items() if k!="barred_finite"})

if __name__=="__main__":main()
