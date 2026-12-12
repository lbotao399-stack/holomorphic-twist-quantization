#!/usr/bin/env python3
"""Check incoming pure-vector coefficients by the original scalar Wick runner."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader('open_uv_verify',str(H/'replay-open-derivative-g5-incoming-vector-su2-uv.py')).load_module()
D=A.F.D

def work(row):
    c,k,g,w,n,expected=row
    old=D.X.settings
    def new(order):
        m,p,_=old(order)
        return m,p,tuple(c)
    D.X.settings=new
    try:
        raw=D.compute((5,k,g,w,'raw'))[-1]
        uv=D.compute((5,k,g,w,'uv'))[-1]
    finally:D.X.settings=old
    def fmt(d):return [S.expand(sum((r[i] for r in d.values()),S.S.Zero)) for i in (0,1)]
    rr=A.F.decode(raw)
    denom=A.F.expected_local({rt:[((*e,h),z/(2**(h//2-1)*S.factorial(h//2-1) if h else 1))
                                  for (e,h,t),z in pol.items()] for rt,pol in rr.items()})
    measured=A.F.observed_local(uv)
    assert denom==measured,(row,len(denom),len(measured))
    assert len(denom)==n and fmt(denom)==list(map(S.sympify,expected)),(row,fmt(denom))
    return [c,k,g,w,len(denom),expected]

def main():
    p=ArgumentParser()
    p.add_argument('receipt',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--only',choices=('cc','q'))
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    d=json.loads(a.receipt.read_text())
    fixed=D.X.settings(5)[2]
    cases=[]
    for q in (('connection',3,'cc'),('connection',3,'q')):
        if a.only and q[2]!=a.only:continue
        r=[r for r in d['rows'] if tuple(r[1:4])==q and tuple(r[0])!=fixed]
        cases.append(max(r,key=lambda v:(sum(x!='0' for x in v[-1]),v[-2],v[0])))
        assert cases[-1][-2]>0
    saved=a.out.with_suffix('.jsonl')
    got={}
    if saved.exists():
        for line in saved.read_text().splitlines():
            key,row=json.loads(line)
            assert key not in got
            got[key]=row
    with Pool(a.workers) as p,saved.open('a',buffering=1) as journal:
        for row in p.imap_unordered(work,[r for r in cases if r[3] not in got]):
            got[row[3]]=row
            journal.write(json.dumps([row[3],row],separators=(',',':'))+'\n')
    r=[got[c[3]] for c in cases]
    a.out.write_text(json.dumps({'exact_independent_color_word_checks':r},indent=1)+'\n')
    print(r,flush=True)
if __name__=='__main__':main()
