#!/usr/bin/env python3
"""Independent dyadic-integer audit of the complete g5 upper mixed numerators."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import product
import json
from math import comb,lcm,prod
from pathlib import Path
import re
import sympy as S

H=Path(__file__).resolve().parent
U=SourceFileLoader("raw_mixed",str(H/"replay-open-derivative-g5-ordinary-mixed-upper.py")).load_module()

@lru_cache(maxsize=60000)
def parts(s):
    # The Wick export has real and imaginary rational parts and no
    # parentheses or other algebraic dependence. Parse independently.
    s=s.replace(" ","")
    assert re.fullmatch(r"[+\-0-9*/I]+",s),s
    a=b=Fraction(0)
    for x in re.findall(r"[+-]?[^+-]+",s):
        if "I" in x:
            y=x.replace("*I","").replace("I","")
            if y in ("","+","-") or y.lstrip("+-").startswith("/"):
                sign=-1 if y.startswith("-") else 1
                body=y.lstrip("+-")
                b+=sign*Fraction("1"+body)
            else:
                b+=Fraction(y)
        else:
            a+=Fraction(x)
    return a,b

@lru_cache(maxsize=20000)
def expand(k,origin):
    shifts=[[(j,comb(e,j)*u**(e-j)) for j in range(e+1) if u or j==e]
            for e,u in zip(k,origin)]
    return tuple((tuple(z[0] for z in xs),prod(z[1] for z in xs)) for xs in product(*shifts))

def collect(v,k,a,b,t=1):
    x,y=v.get(k,(0,0))
    z=x+t*a,y+t*b
    if z!=(0,0):v[k]=z
    elif k in v:del v[k]

def orient(r,num):
    p=r[-1]
    q=tuple(tuple(x-y for x,y in zip(p,u)) for u in reversed(r))
    out={}
    for e,(a,b) in num.items():
        z=(-1)**sum(e)
        for k,w in expand(e,p):
            collect(out,k,a,b,z*w)
    return q,out

def degree_and_soft(r,num,ch):
    assert len(r)==7 and len(set(r))==6
    p=next(x for x,n in Counter(r).items() if n==2)
    q=(-p[0],-p[1],-p[2],-p[3])
    a=b=0
    maxdeg=max(map(sum,num))
    assert maxdeg<= (8 if ch=="vector-antifield" else 9)
    for e,(x,y) in num.items():
        z=prod(t**j for t,j in zip(q,e))
        a+=x*z;b+=y*z
    assert (a,b)==(0,0),(ch,r,maxdeg,a,b)
    return maxdeg

@lru_cache(None)
def geometry(r):
    u=tuple(dict.fromkeys(r))
    M=S.Matrix([[1]*len(u),*map(list,zip(*u))])
    basis=M.nullspace()
    assert len(basis)==1
    square=S.Matrix([sum(x*x for x in t) for t in u])
    assert basis[0].dot(square)!=0,r
    return u

def verify(raw,polynomials=None):
    b=raw.read_bytes()
    packet=json.loads(b)
    todo={(ch,j,w,"hat" if h else "barred") for _,ch,j,h,w in U.job_keys(5,False)}
    observed={(ch,j,w,h) for ch,j,w,h,_,_ in packet}
    assert len(packet)==len(observed)==len(todo) and observed==todo
    seen={}
    grouped=defaultdict(dict)
    count=Counter()
    nonzero=Counter()
    den=1
    for ch,j,w,h,n,rs in packet:
        count[(h,"degree proof" if n==-1 else "Wick sites" if n>0 else "typed zero")]+=1
        if h=="hat":
            assert not rs
            if n==-1:assert U.admissible(ch,w)
            continue
        if not rs:continue
        nonzero[ch,j]+=1
        for r,num in rs:
            for _,s in num:
                den=lcm(den,*(x.denominator for x in parts(s)))
    assert (den & (den-1))==0
    print("typed job census and common dyadic denominator",len(todo),den,flush=True)
    for ch,j,w,h,n,rs in packet:
        if h=="hat" or not rs:continue
        for r,tn in rs:
            r=tuple(map(tuple,r))
            v={tuple(e):tuple(int(x*den) for x in parts(s)) for e,s in tn}
            assert len(v)==len(tn)
            seen[ch,j,w,r]=v
            target=grouped[ch,j,tuple(sorted(r))]
            for e,(x,y) in v.items():collect(target,e,x,y)
    print("routed records",len(seen),flush=True)
    stages=defaultdict(Counter)
    for ch,j,w,r in seen:
        num=seen[ch,j,w,r]
        q,v=orient(r,num)
        assert seen[ch,j,w[::-1],q]==v,(ch,j,w,r)
        deg=degree_and_soft(r,num,ch)
        stages[ch,j][deg]+=1
    gcount=Counter()
    gmon=Counter()
    geometries=set()
    for (ch,j,r),num in grouped.items():
        if not num:continue
        degree_and_soft(r,num,ch)
        geometries.add(geometry(r))
        gcount[ch,j]+=1;gmon[ch,j]+=len(num)
    if polynomials:
        body={"raw_sha256":sha256(b).hexdigest(),"denominator":den,
              "groups":[[ch,j,r,[[e,a,b] for e,(a,b) in sorted(f.items())]]
                        for (ch,j,r),f in sorted(grouped.items()) if f]}
        polynomials.write_text(json.dumps(body,separators=(",",":"))+"\n")
    receipt={
        "raw_sha256":sha256(b).hexdigest(),"common_dyadic_denominator":den,
        "typed_jobs":[[h,k,v] for (h,k),v in sorted(count.items())],
        "ordered_reflection_and_soft_checks":len(seen),
        "grouped_soft_and_degree_checks":sum(gcount.values()),
        "distinct_constant_affine_shift_sets":len(geometries),
        "placements":[[ch,j,nonzero[ch,j],gcount[ch,j],gmon[ch,j],dict(sorted(d.items()))]
                       for (ch,j),d in sorted(stages.items())]
    }
    return receipt

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path);a.add_argument("dest",type=Path)
    a.add_argument("--polynomials",type=Path)
    p=a.parse_args()
    x=verify(p.raw,p.polynomials)
    print(x,flush=True)
    p.dest.write_text(json.dumps(x,indent=1)+"\n")
if __name__=="__main__":main()
