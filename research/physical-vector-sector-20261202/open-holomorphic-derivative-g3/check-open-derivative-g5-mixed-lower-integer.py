#!/usr/bin/env python3
"""Independent exact integer rank, soft, and reversal checks for lower mixed cycles."""
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations
from math import lcm,prod
from pathlib import Path
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
J=load("check-open-derivative-g5-mixed-upper-integer")
L=load("replay-open-derivative-g5-ordinary-mixed-lower")
M=load("reduce-open-derivative-g5-ordinary-mixed-upper")

def expected_words(channel):
    # Independent finite multiset census by source/quartic coupling count.
    import itertools
    base='dfm' if channel=='vector-antifield' else 'cfm'
    for p in range(4):
        for q in range(2):
            n=3-p-2*q
            if n<0 or (p,q)==(0,0):continue
            for ex in itertools.combinations_with_replacement('fcv',n):
                for w in {''.join(z) for z in permutations(base+''.join(ex)+'q'*q)}:
                    yield w+'/partial'
                    if p:yield w+'/connection'

@lru_cache(None)
def geom(r):
    rs=tuple(dict.fromkeys(r))
    assert len(rs)==len(r)-1
    return len(M.pinches(r)),S.Matrix([[1]*len(rs),*map(list,zip(*rs))]).rank()

def check(r,n,ch):
    c=Counter(r)
    assert len(r) in (4,5,6) and sorted(c.values())==[1]*(len(r)-2)+[2],r
    j=next(k for k,v in c.items() if v==2)
    d=max(map(sum,n))
    assert d<=2*len(r)-5-(ch=='vector-antifield'),(r,ch,d)
    a=b=0
    for e,(x,y) in n.items():
        k=prod((-p)**i for p,i in zip(j,e))
        a+=k*x;b+=k*y
    assert not (a or b),(r,ch,a,b)
    return d

def verify(raw):
    data=json.loads(raw)
    mom,pol,_=L.X.P.R.settings(5)
    for k in range(1,6):
        assert all(any(sum(mom[j,d] for j in ix) for d in range(4))
                   for ix in combinations(range(5),k))
    todo={(ch,j,w,'barred') for ch in ('antighost','vector-antifield')
          for j in range(1,5) if ch!='antighost' or mom[j]@pol[j]!=0
          for w in expected_words(ch)}
    assert len(todo)==len(data) and todo=={tuple(row[:4]) for row in data}
    den=1
    for ch,j,w,h,sites,rs in data:
        assert L.admissible(5,ch,w) or not (sites or rs)
        for r,ts in rs:
            for e,u,t,z in ts:
                assert u==t==0 and len(e)==4 and all(x>=0 for x in e)
                den=lcm(den,*(v.denominator for v in J.parts(z)))
    assert (den & (den-1))==0
    got={}
    gp=defaultdict(dict)
    hist=Counter()
    for ch,j,w,h,sites,rs in data:
        if not rs:continue
        assert sites>0
        seq,kind=w.split('/')
        p=5-(len(seq)-1+seq.count('q'))
        for r,ts in rs:
            rr=tuple(map(tuple,r))
            assert rr[0]==(0,0,0,0) and len(rr)==7-p-seq.count('q')
            n={tuple(e):tuple(int(x*den) for x in J.parts(z)) for e,u,t,z in ts}
            assert len(n)==len(ts)
            got[ch,j,w,rr]=n
            d=check(rr,n,ch)
            hist[ch,j,p,seq.count('q'),kind,len(rr),d]+=1
            tgt=gp[ch,j,tuple(sorted(rr))]
            for e,(a,b) in n.items():J.collect(tgt,e,a,b)
    for (ch,j,w,r),f in got.items():
        seq,kind=w.split('/')
        rr,g=J.orient(r,f)
        assert got[ch,j,seq[::-1]+'/'+kind,rr]==g,(ch,j,w,r,rr)
    grouped=[[ch,j,r,[[e,a,b] for e,(a,b) in sorted(g.items())]]
             for (ch,j,r),g in sorted(gp.items()) if g]
    methods=Counter()
    for ch,j,r,terms in grouped:
        check(r,{e:(a,b) for e,a,b in terms},ch)
        methods[ch,len(r),*geom(r)]+=1
    source=sha256(raw).hexdigest()
    return {"raw_sha256":source,"typed_jobs":len(data),"species_allowed":sum(L.admissible(5,a,c) for a,b,c,*_ in data),
            "nonzero_ordered_words":sum(bool(row[5]) for row in data),"common_dyadic_denominator":den,
            "ordered_rank_soft_reversal_checks":len(got),"grouped_rank_and_soft_checks":len(grouped),
            "routed_census":[[*key,n] for key,n in sorted(hist.items())],
            "geometry_census":[[*key,n] for key,n in sorted(methods.items())]}, {"raw_sha256":source,"denominator":den,"groups":grouped}

def main():
    a=argparse.ArgumentParser()
    for name in ('raw','audit','polynomials'):a.add_argument(name,type=Path)
    x=a.parse_args()
    stats,p=verify(x.raw.read_bytes())
    x.polynomials.write_text(json.dumps(p,separators=(',',':'))+'\n')
    x.audit.write_text(json.dumps(stats,indent=2)+'\n')
    print({k:v for k,v in stats.items() if k!='routed_census'},flush=True)

if __name__=='__main__':main()
