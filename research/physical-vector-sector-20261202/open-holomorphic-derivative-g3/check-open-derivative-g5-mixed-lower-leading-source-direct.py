#!/usr/bin/env python3
"""Direct full doubled-simplex check of the order-three source packet."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import groupby
from math import fsum
from pathlib import Path
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent
P=SourceFileLoader("direct",str(H/"check-open-derivative-g5-ordinary-mixed-lower-parameter.py")).load_module()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("packet",type=Path)
    ap.add_argument("dest",type=Path)
    a=ap.parse_args()
    d=json.loads(a.packet.read_text())
    combos=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for ch,j,w,h,n,rs in d["raw"]:
        assert h=="barred"
        for r,ts in rs:
            route=tuple(map(tuple,r))
            for e,rank,tag,z in ts:
                assert rank==tag==0
                combos[ch,route][tuple(e)]+=S.sympify(z)
    values=[]
    for ch, group in groupby(sorted(combos),lambda k:k[0]):
        group=list(group)
        src=next(row for row in d["full_channels"] if row["channel"]==ch)
        expected=complex(src["signed_numeric"])
        q=[]
        for n in (14,22,32):
            vals=[P.simplex(r,[(e,S.expand(z)) for e,z in combos[c,r].items() if S.expand(z)],n)
                  for c,r in group if any(S.expand(z) for z in combos[c,r].values())]
            x=complex(fsum(y.real for y in vals),fsum(y.imag for y in vals))
            q.append({"order":n,"direct":str(x),"absolute_difference":abs(x-expected)})
        assert q[-1]["absolute_difference"]<1e-8,(ch,q)
        values.append({"channel":ch,"direct_comparison":q,"nonzero_routes":len(vals)})
    assert values
    a.dest.write_text(json.dumps(values,indent=2)+"\n")
    print(values,flush=True)
if __name__=="__main__":main()
