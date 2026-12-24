#!/usr/bin/env python3
"""Finite collinear BMHV marked-loop replay with neutral SU(3) sources."""
from functools import lru_cache
from collections import Counter
from itertools import product
from fractions import Fraction
from pathlib import Path
import json
import sys
from replay_outgoing_finite_collinear import collect

def unit(i,j):
    return tuple(int(k==3*i+j) for k in range(9))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def mul(a,b):
    return tuple(sum(a[3*i+k]*b[3*k+j] for k in range(3))
                 for i in range(3) for j in range(3))

def bracket(a,b):
    return sub(mul(a,b),mul(b,a))

def trace_pair(a,b):
    return sum(a[3*i+j]*b[3*j+i] for i in range(3) for j in range(3))

@lru_cache(maxsize=None)
def vertex(a,b,c):
    return trace_pair(bracket(a,b),c)

H1=sub(unit(0,0),unit(1,1))
H2=sub(unit(1,1),unit(2,2))
H=add(H1,H2)
E={(i,j):unit(i,j) for i in range(3) for j in range(3) if i!=j}
# Nonzero entries of the inverse trace metric, multiplied by three.
DUAL=((H1,H1,2),(H1,H2,1),(H2,H1,1),(H2,H2,2),
      *((v,E[j,i],3) for (i,j),v in E.items()))
SOURCE=((E[0,1],E[1,0],1),(E[1,2],E[2,1],1),(E[0,2],E[2,0],-1))
assert sub(add(bracket(*SOURCE[0][:2]),bracket(*SOURCE[1][:2])),
           bracket(*SOURCE[2][:2]))==(0,)*9
for vec in (H1,H2,*E.values()):
    assert all(sum(w*trace_pair(vec,b)*a[k] for a,b,w in DUAL)==3*vec[k]
               for k in range(9))
for a,b,_ in SOURCE:
    da,db=bracket(H,a),bracket(H,b)
    assert all(da[i]*b[j]+a[i]*db[j]==0 for i in range(9) for j in range(9))

def contraction(key, values):
    fs,ds=key
    words=tuple(fs)+tuple(ds)
    counts=Counter(x for w in words for x in w if x not in values)
    if any(n!=2 for n in counts.values()):
        raise ValueError((key,counts))
    ans=0
    for options in product(DUAL,repeat=len(counts)):
        remaining={k:[b,a] for k,(a,b,_) in zip(counts,options)}
        term=1
        for _,_,factor in options:
            term*=factor
        for w in words:
            args=tuple(values[x] if x in values else remaining[x].pop() for x in w)
            term*=(vertex(*args) if len(w)==3 else trace_pair(*args))
        ans+=term
    return Fraction(ans,3**len(counts))

@lru_cache(maxsize=None)
def neutral(key):
    return sum(s*contraction(key,dict(A=a,B=b,C=H,D=H,E=H)) for a,b,s in SOURCE)

# Ordered exchange tensors in finite-output-matching.md.
FIRST=((('A','x0','x1'),('x0','C','x2'),('x1','D','x2')),(('B','E'),))
SECOND=((('A','x0','D'),('x0','C','x2'),('x1','E','x2')),(('B','x1'),))

def exchange_check():
    for i,(a,b,_) in enumerate(SOURCE):
        values=dict(A=a,B=b,C=H,D=H,E=H)
        swap=dict(values,A=b,B=a)
        diff=[contraction(key,values)-contraction(key,swap) for key in (FIRST,SECOND)]
        assert diff==[0,(-2,-2,-16)[i]]
    sites=[sum(s*(contraction(key,dict(A=a,B=b,C=H,D=H,E=H))
                  -contraction(key,dict(A=b,B=a,C=H,D=H,E=H)))
               for a,b,s in SOURCE) for key in (FIRST,SECOND)]
    # Classical factor 1/2, two vector attachments, and (-i)^2.
    assert sites==[0,12]
    return -sum(sites)

def compare_records():
    out=Path(__file__).resolve().parent/'out'
    for shape in ('1-2-4','1-3-8'):
        for kind in ('partial','connection'):
            a,b,ref=(json.loads((out/name).read_text()) for name in (
                f'finite-collinear-marked-A-{kind}-su3-neutral-{shape}.json',
                f'finite-collinear-marked-B-{kind}-su3-neutral-{shape}.json',
                f'finite-collinear-marked-A-{kind}-{shape}.json'))
            assert len(a)==len(b)==len(ref)==47
            for (la,va),(lb,vb),(lr,vr) in zip(a,b,ref):
                assert la==lb==lr and va.keys()==vb.keys()==vr.keys()
                for k in va:
                    assert Fraction(va[k])==-Fraction(vb[k])==6*Fraction(vr[k])
            for sign,records in ((1,a),(-1,b)):
                terms=Counter()
                for _,values in records:
                    for k,v in values.items():
                        terms[k]+=Fraction(v)
                assert {k:v for k,v in terms.items() if v}=={'evanescent':12*sign}
            print(shape,kind,'47 sequences matched')

if __name__=="__main__":
    assert exchange_check()==-12
    if sys.argv[1:]==['--check']:
        compare_records()
        raise SystemExit(0)
    site,kind=sys.argv[1:3]
    shape=tuple(map(int,sys.argv[3:])) or (1,2,4)
    collect(shape,f"marked-{site}-{kind}",color_function=neutral,
            output_suffix="-su3-neutral",expected_marked=12 if site=="A" else -12)
