#!/usr/bin/env python3
"""Compare reflected sparse mixed reductions with the archived dense g4 replay."""
import argparse,json
from pathlib import Path
import sympy as S

def main():
    a=argparse.ArgumentParser()
    for x in ("new","old","dest"):a.add_argument(x,type=Path)
    b=a.parse_args()
    for_each=lambda r:(r[0],r[1],tuple(map(tuple,r[2])))
    old={for_each(x):x for x in map(json.loads,b.old.read_text().splitlines())}
    receipt=[]
    for _,r in map(json.loads,b.new.read_text().splitlines()):
        h=old[for_each(r)]
        assert S.expand(S.sympify(h[3])-S.sympify(r[3]))==0
        assert S.expand(S.sympify(h[4])-S.sympify(r[4]))==0
        receipt.append({"channel":r[0],"slot":r[1],"route":r[2],
                        "pole":r[3],"finite_master_count":len(r[5])})
    assert len(receipt)>=4
    b.dest.write_text(json.dumps(receipt,indent=1)+"\n")
    print("exact Laurent matches to dense g4:",len(receipt))
if __name__=="__main__":main()
