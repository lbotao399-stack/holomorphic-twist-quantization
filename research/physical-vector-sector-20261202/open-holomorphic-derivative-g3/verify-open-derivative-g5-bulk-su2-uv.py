#!/usr/bin/env python3
"""Repeat nonhistorical lower-bulk packets by raw denominator-first integration."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader('bulk_shared_check',str(H/'replay-open-derivative-g5-bulk-su2-uv.py')).load_module()

def calc(q):
    color,rec=q
    valence,ch,s,cols,p,h=rec
    target=[j for j in A.G.jobs(5,valence,color,(ch,)) if j[2]==s and list(j[3][3][2:])==cols]
    assert len(target)==1,q
    r=A.G.run(target[0])
    assert [S.sympify(r['total'][i]) for i in (0,2)]==[S.sympify(p),S.sympify(h)],(q,r['total'])
    return [color,rec,len(r['routes'])]

def main():
    p=ArgumentParser()
    p.add_argument('computed',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args()
    v=json.loads(a.computed.read_text())
    fixed=A.G.C.settings(5,False)[2]
    cases=[]
    for ch in ('Euler','rigid'):
        active=[(c,r) for c,rs in zip(v['probes'],v['signed_curvature_source_packets']) if tuple(c)!=fixed
                for r in rs if r[1]==ch and r[4]!='0' and r[5]!='0']
        assert active,ch
        cases.append(min(active,key=lambda q:(-q[1][0] if ch=='Euler' else q[1][0],q[0],q[1])))
    with Pool(2) as pp:
        result=pp.map(calc,cases)
    a.out.write_text(json.dumps({'scope':'nonhistorical colors; signed curvature source units',
                                'checks':result},indent=1)+'\n')
    print(result,flush=True)
if __name__=='__main__':main()
