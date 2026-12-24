#!/usr/bin/env python3
"""Integrate the endpoint-free pentagons without affine or tensor reduction."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import fsum
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
P=load("check-open-derivative-g5-ordinary-vector-pentagon-parameter")
D=load("finite-ordinary-simplex-sector")

def sumc(v):
    v=list(v)
    return complex(fsum(x.real for x in v),fsum(x.imag for x in v))

def main():
    p=ArgumentParser()
    for n in ("grouped","masters_numeric","journal","output"):p.add_argument(n,type=Path)
    p.add_argument("--orders",type=int,nargs="+",default=(12,18,22))
    p.add_argument('--expected-routes',type=int,default=68)
    p.add_argument('--channels',nargs='+',default=('rigid-minus','rigid-plus'))
    a=p.parse_args()
    B=a.grouped.read_bytes()
    rows=json.loads(B)["groups"]
    assert len(rows)==a.expected_routes and len({(ch,tuple(map(tuple,r))) for ch,r,_,_ in rows})==a.expected_routes
    assert {ch for ch,*_ in rows}==set(a.channels)
    sig=sha256(B+repr(a.orders).encode()).hexdigest()
    done={}
    if a.journal.exists():
        for line in a.journal.read_text().splitlines():
            h,ch,r,x=json.loads(line)
            assert h==sig
            k=ch,tuple(map(tuple,r))
            assert k not in done
            done[k]=list(map(complex,x))
    D.library()
    with a.journal.open("a",buffering=1) as fp:
        for ch,r,d,terms in rows:
            r=tuple(map(tuple,r))
            k=ch,r
            if k in done:continue
            assert len(r)==len(set(r))==5 and max(sum(e) for e,a,b in terms)<=5
            raw={tuple(e):complex(a,b)/d for e,a,b in terms}
            v=[D.rule(P,r,raw,n,radial=True)[1] for n in a.orders]
            fp.write(json.dumps([sig,ch,r,list(map(str,v))],separators=(",",":"))+"\n")
            done[k]=v
            if len(done)%10==0:print("direct routed integrals",len(done),flush=True)
    ref=json.loads(a.masters_numeric.read_text())["results"]
    families=set(a.channels)
    out={}
    for ch in sorted(families|{"finite_channel_total"}):
        s=[v for (f,_),v in sorted(done.items()) if f==ch or ch=="finite_channel_total"]
        reduced=complex(ref[ch][-1]["literal_finite"])
        nums=[]
        for i,n in enumerate(a.orders):
            x=-sumc(v[i] for v in s)/4
            nums.append(dict(order=n,literal_direct=str(x),absolute_difference=abs(x-reduced)))
        assert nums[-1]["absolute_difference"]<2e-7,(ch,nums)
        out[ch]=dict(literal_reduced=str(reduced),checks=nums,routes=len(s))
    a.output.write_text(json.dumps(out,indent=1)+"\n")
    print(out,flush=True)

if __name__=="__main__":main()
