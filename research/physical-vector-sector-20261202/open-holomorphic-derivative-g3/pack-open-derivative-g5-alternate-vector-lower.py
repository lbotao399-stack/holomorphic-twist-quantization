#!/usr/bin/env python3
"""Prepare alternate-color raw lower pure-vector cycles for exact finite reduction."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
import json
from pathlib import Path
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader('vector_lower_pack',str(H/'replay-open-derivative-g5-ordinary-vector-lower-local.py')).load_module()
C=[2,3,1,1,1,2,2]

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('journal','uv','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    j=[row for _,row in map(json.loads,a.journal.read_text().splitlines())]
    assert len(j)==27 and len({tuple(r[:3]) for r in j})==27
    bank=json.loads(a.uv.read_text())
    expect={(k,g,w):z for col,k,g,w,_,z in bank['rows'] if col==C}
    result=[]
    for k,g,w,_,_,_,_,raw in sorted(j):
        poly={tuple(map(tuple,r)):[((*e,h),S.sympify(z)) for e,h,u,z in terms if not u or h]
              for r,terms in raw}
        # raw_payload multiplies the hatted terms by the formal radial
        # multiplicity; undo it before the independent local calculation.
        from math import factorial
        poly={r:[(e,z/(2**(e[-1]//2-1)*factorial(e[-1]//2-1)) if e[-1] else z)
                 for e,z in seq] for r,seq in poly.items()}
        uv=F.expected_local(poly)
        ph=[str(S.expand(sum((x[i] for x in uv.values()),S.S.Zero))) for i in (0,1)]
        assert ph==expect[k,g,w],(k,g,w,ph,expect[k,g,w])
        result.append([5,k,g,w,raw,*ph,{'independent_uv_hat':True}])
    a.output.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(len(result),2*len(result),flush=True)
if __name__=='__main__':
    main()
