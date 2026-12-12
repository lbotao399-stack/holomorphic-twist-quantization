#!/usr/bin/env python3
"""Replay the highest pure-vector incoming Wick word at the alternate colors."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader('vector_alt_top',str(H/'replay-open-derivative-g5-ordinary-vector-lower-local.py')).load_module()
C=(2,3,1,1,1,2,2)

def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('uv',type=Path)
    a.add_argument('output',type=Path)
    args=a.parse_args()
    p=F.Payload(5)
    p.cols=p.ct=C
    raw=p.word('partial',0,'ccccc')
    assert all(len(r)==6 for r in raw)
    uv=F.expected_local(raw)
    z=[str(S.expand(sum((x[i] for x in uv.values()),S.S.Zero))) for i in (0,1)]
    b=json.loads(args.uv.read_text())
    rows=[r for c,*r in b['rows'] if tuple(c)==C]
    assert len(rows)==1 and rows[0][:3]==['partial',0,'ccccc'] and rows[0][-1]==z
    args.output.write_text(json.dumps([[5,'partial',0,'ccccc',F.raw_payload(raw),*z,{'independent_uv_hat':True}]],separators=(',',':'))+'\n')
    print(len(raw),z,flush=True)
if __name__=='__main__':
    main()
