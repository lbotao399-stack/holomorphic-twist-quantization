#!/usr/bin/env python3
"""Check four formerly spurious box labels in the full fixed-color rigid packet."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
U=SourceFileLoader("g5_cuts",str(H/"check-open-derivative-g5-gauge-repeated-pentagon-cuts.py")).load_module()

def main():
    p=ArgumentParser()
    for n in ("raw","target","output"):p.add_argument(n,type=Path)
    a=p.parse_args()
    raw=json.loads(a.raw.read_text())
    assert raw["family"]=="rigid" and raw["order"]==5
    assert len(raw["rows"])==33
    tags=json.loads(a.target.read_text())
    groups=U.I.R.grouped(raw["rows"])
    totals=defaultdict(lambda:S.S.Zero); rows=[]; n=0
    for r,(poly,_,_) in groups.items():
        assert len(r)==len(set(r))
        if not poly:continue
        for q in combinations(r,4):
            k=U.T.label(q)
            if k not in tags:continue
            z=-U.coefficient(r,q,poly)/4
            n+=1; totals[k]+=z
            rows.append([k,r,q,str(z)])
    ans={k:str(S.expand(totals[k])) for k in tags}
    a.output.write_text(json.dumps({"routes":len(groups),"checked_cuts":n,
                 "literal_rigid_outgoing_box_coefficients":ans,"rows":rows},indent=1)+"\n")
    print(ans,flush=True)
if __name__=="__main__":main()
