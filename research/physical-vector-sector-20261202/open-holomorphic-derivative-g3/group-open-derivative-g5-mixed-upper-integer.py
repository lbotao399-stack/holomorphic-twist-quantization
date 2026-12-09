#!/usr/bin/env python3
"""Merge linear mixed upper pinches exactly before expensive tensor integration."""
from collections import Counter,defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import lcm
from pathlib import Path
import argparse
import json
import sympy as S
H=Path(__file__).resolve().parent
J=SourceFileLoader("integer",str(H/"check-open-derivative-g5-mixed-upper-integer.py")).load_module()
M=SourceFileLoader("route",str(H/"reduce-open-derivative-g5-ordinary-mixed-upper.py")).load_module()

def normalize(r):
    p=min(r)
    rr=tuple(sorted(tuple(x-y for x,y in zip(u,p)) for u in r))
    q=max(r)
    ss=tuple(sorted(tuple(x-y for x,y in zip(q,u)) for u in r))
    return (ss,q,-1) if ss<rr else (rr,p,1)

def shift_into(target,source,origin,sign,mult):
    v=tuple(-x for x in origin)
    powers=(1,1,1,1,1,1,1,1,1) if sign==1 else (1,-1,1,-1,1,-1,1,-1,1)
    for e,a,b in source:
        for j,w in J.expand(e,v):
            J.collect(target,j,a,b,mult*w*powers[sum(j)])

def rows(data):
    # First merge all placements at exactly the same translated/reflected
    # seven-factor product. Exterior colors remain in the numerator.
    out=defaultdict(dict)
    for ch,j,r,terms in data["groups"]:
        r=tuple(map(tuple,r))
        k,o,s=normalize(r)
        shift_into(out[ch,k],[(tuple(e),a,b) for e,a,b in terms],o,s,1)
    return out

def produce(data):
    source=rows(data)
    pinches=defaultdict(list)
    for (ch,r),terms in source.items():
        if not terms:continue
        for q,factor in M.pinches(r):
            key,origin,sgn=normalize(q)
            pinches[ch,key].append((r,origin,sgn,factor))
    grouped=[]
    for (ch,k),tasks in sorted(pinches.items()):
        den=lcm(*(int(q.q) for *_,q in tasks))
        target={}
        for r,origin,sgn,f in tasks:
            w=int(f*den)
            assert w==f*den
            n=source[ch,r]
            shift_into(target,[(e,a,b) for e,(a,b) in n.items()],origin,sgn,w)
        if target:
            grouped.append([ch,k,den*data["denominator"],[[e,a,b] for e,(a,b) in sorted(target.items())]])
    return source,grouped

def certificate_input(c):
    raw=[(e,J.parts(v)) for e,v in c["numerator"]]
    den=lcm(*(z.denominator for _,ab in raw for z in ab))
    data=[[e,*[int(den*z) for z in ab]] for e,ab in raw]
    return {"denominator":den,"groups":[[c["channel"],c["slot"],c["route"],data]]}

def main():
    a=argparse.ArgumentParser()
    a.add_argument("integer",type=Path);a.add_argument("dest",type=Path)
    a.add_argument("--certificate",action="store_true")
    v=a.parse_args()
    raw=v.integer.read_bytes()
    d=json.loads(raw)
    src,grouped=produce(certificate_input(d) if v.certificate else d)
    meta={"input_sha256":sha256(raw).hexdigest(),
          "source_equivalence_classes":sum(bool(p) for p in src.values()),
          "groups":grouped}
    print("source classes",meta["source_equivalence_classes"],
          "exact canonical affine pinch groups",sorted(Counter((c,len(set(map(tuple,r))),len(r)) for c,r,*_ in grouped).items()),
          flush=True)
    v.dest.write_text(json.dumps(meta,separators=(",",":"))+"\n")
if __name__=="__main__":main()
