#!/usr/bin/env python3
"""Independent all-barred and hatted matrix-chain replay of the four-cubic rigid word."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from importlib.machinery import SourceFileLoader
from itertools import permutations
import json
import numpy as np

H=Path(__file__).resolve().parent
E=SourceFileLoader('e',str(H/'replay-open-derivative-g5-endpoint-factorized-cuts.py')).load_module()

def main():
    p=ArgumentParser();p.add_argument('output',type=Path)
    p.add_argument('--wick-archive',type=Path)
    a=p.parse_args()
    P=E.Endpoint(hats=True)
    raw=defaultdict(lambda:defaultdict(complex))
    v=E.E.W.C.vertices_and_source("rigid")[1]
    ts=tuple(t for t in v.terms if t.order==1 and len(t.slots)==3)
    for perm in permutations((1,2,3,4)):
        r=[(0,0,0,0)]
        for i in perm:r.append(tuple(map(int,P.mom[i]+r[-1])))
        pol=P.local(ts,(0,),r[0],r[-1],True)
        for j,i in enumerate(perm):
            pol=E.F.poly_chain(pol,P.local(P.c,(i,),r[j],r[j+1],False))
        key=tuple(sorted(r,key=lambda q:(any(q),q)))
        for ex,z in pol.items():raw[key][ex]+=np.trace(z)/2
    exact={r:[(q,E.E.W.J.dyadic(v)) for q,v in sorted(w.items()) if v]
           for r,w in sorted(raw.items()) if any(w.values())}
    payload=E.F.raw_payload(exact)
    rows=[]
    for r,terms in payload:
        poly={(tuple(e),h,k):E.E.W.S.sympify(v) for e,h,k,v in terms}
        pole,hat=E.E.W.J.simplex_local(r,poly)
        rows.append([r,[[e,str(z)] for (e,h,k),z in sorted(poly.items()) if k==0],str(pole),str(hat)])
    out=dict(word=['3g']*4,route_count=len(rows),signed_pole=str(sum(E.E.W.S.sympify(r[2]) for r in rows)),
             signed_explicit_hat=str(sum(E.E.W.S.sympify(r[3]) for r in rows)),rows=rows)
    if a.wick_archive:
        data=json.loads(a.wick_archive.read_text())['rows']
        row,=[r for r in data if r[:3]==[['3g']*4,1,3]]
        assert json.loads(json.dumps(rows))==row[6]
        out["wick_archive_matches"]=True
    a.output.write_text(json.dumps(out,indent=1)+'\n')
    print({k:v for k,v in out.items() if k!='rows'},flush=True)
if __name__=="__main__":
    main()
