#!/usr/bin/env python3
"""Independently certify every grouped pole and the retained doubled-line soft zero."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
import json
from math import prod
from pathlib import Path
import sympy as S

H=Path(__file__).resolve().parent
X=SourceFileLoader("hexagon",str(H/"replay-open-derivative-g5-ordinary-vector-hexagons.py")).load_module()

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path);a.add_argument("dest",type=Path);a.add_argument("--journal",type=Path)
    p=a.parse_args()
    raw=p.raw.read_bytes();sig=sha256(raw).hexdigest()
    rows=json.loads(raw)["groups"]
    ps=defaultdict(dict);soft=Counter();total=defaultdict(lambda:S.S.Zero)
    for ch,r,d,terms in rows:
        r=tuple(map(tuple,r));n=len(r)
        if n!=len(set(r)):
            h=next(q for q,k in Counter(r).items() if k==2)
            a=b=0
            for e,x,y in terms:
                z=prod((-t)**j for t,j in zip(h,e));a+=x*z;b+=y*z
            assert a==b==0,(ch,r,a,b)
            soft[ch]+=1
        top=[(tuple(e),(S.Integer(x)+S.I*S.Integer(y))/d) for e,x,y in terms if sum(e)>=2*n-4]
        pole=X.combine_local({r:top},False)[r] if top else S.S.Zero
        total[ch]+=pole
        ps[ch][r]=pole
    assert all(S.expand(v)==0 for v in total.values())
    matched=0
    if p.journal and p.journal.exists():
        for line in p.journal.read_text().splitlines():
            h,r,vals=json.loads(line)
            assert h==sig
            r=tuple(map(tuple,r))
            for ch,pole,*_ in vals:
                assert ps[ch][r]==S.sympify(pole),(ch,r,ps[ch][r],pole)
                matched+=1
    out={"grouped_input_sha256":sig,"soft_checks":dict(soft),
         "exact_journal_comparisons":matched,"poles":[[ch,r,str(x)] for ch,v in sorted(ps.items()) for r,x in sorted(v.items())],
         "total_by_channel":{ch:str(S.expand(x)) for ch,x in sorted(total.items())}}
    p.dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    print({k:v for k,v in out.items() if k!="poles"},"groups",len(out["poles"]),flush=True)

if __name__=="__main__":main()
