#!/usr/bin/env python3
"""Independent exact audit/reduction of all lower ordinary two-gluino cycles."""
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import permutations
from math import lcm
from pathlib import Path
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=load("replay-open-derivative-g5-ordinary-gluino-pair-lower")
J=load("check-open-derivative-g5-mixed-upper-integer")
G=load("group-open-derivative-g5-mixed-upper-integer")

def checklist():
    out=set()
    for p,f,c,q,n,rank in L.U.check_degree():
        if n==6:continue
        for chars in set(permutations("f"*f+"c"*c+"q"*q)):
            for j in range(1,5):
                for src in ('partial','connection') if p else ('partial',):
                    out.add((5,f"slot-{j}/{src}",p,''.join(chars),'raw'))
    return out

@lru_cache(None)
def check_route(r):
    assert 3<=len(r)<=5 and len(set(r))==len(r)
    assert r[0]==(0,0,0,0)
    mat=S.Matrix(r[1:])
    assert (mat*mat.T).det()>0
    assert G.M.pinches(r)==((r,S.S.One),)

def verify(raw):
    d=json.loads(raw)
    keys=checklist()
    assert len(d)==len(keys) and keys=={tuple(r[:5]) for r in d}
    den=1
    for o,f,p,w,h,n,rows in d:
        if not L.admissible(w):assert not(n or rows)
        for r,num in rows:
            for e,t,u,z in num:
                assert t==u==0
                den=lcm(den,*(x.denominator for x in J.parts(z)))
    assert not (den & (den-1))
    hist=Counter()
    got={}
    g=defaultdict(dict)
    for o,f,p,w,h,n,rows in d:
        for r,num in rows:
            r=tuple(map(tuple,r))
            check_route(r)
            assert p+len(w)+w.count('q')==5 and len(r)==1+len(w)
            num={tuple(e):tuple(int(den*x) for x in J.parts(z)) for e,ht,u,z in num}
            dg=max(map(sum,num))
            assert dg<=2*len(r)-5
            hist[f,p,w.count('q'),len(r),dg]+=1
            got[f,p,w,r]=num
            key=int(f.split('/')[0].split('-')[-1])
            target=g[key,tuple(sorted(r))]
            for e,(a,b) in num.items():J.collect(target,e,a,b)
    for (f,p,w,r),x in got.items():
        q,y=J.orient(r,x)
        assert got[f,p,w[::-1],q]==y,(f,p,w,r,q)
    grouped={"denominator":den,"groups":[["gluino-pair",j,r,[[e,a,b] for e,(a,b) in sorted(x.items())]]
                                     for (j,r),x in sorted(g.items()) if x]}
    src,groups=G.produce(grouped)
    for ch,r,den,ps in groups:
        assert max(sum(e) for e,a,b in ps)<=2*len(r)-5
    assert len(groups)==sum(bool(x) for x in src.values())
    n=sha256(raw).hexdigest()
    meta={"raw_sha256":n,"all_typed_rows":len(d),"compatible":sum(L.admissible(r[3]) for r in d),
          "nonzero_words":sum(bool(r[6]) for r in d),"ordered_rank_and_reversal_checks":len(got),
          "routed_census":[[*key,i] for key,i in sorted(hist.items())],
          "grouped_affine_independent":len(groups),"grouped_by_number_of_factors":dict(Counter(len(r) for ch,r,*_ in groups))}
    return meta,{"groups":groups,"raw_sha256":n},grouped

def main():
    p=argparse.ArgumentParser()
    for f in ("raw","audit","grouped","integer"):p.add_argument(f,type=Path)
    a=p.parse_args()
    meta,g,p=verify(a.raw.read_bytes())
    for path,d in ((a.audit,meta),(a.grouped,g),(a.integer,p)):path.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print({k:v for k,v in meta.items() if k!='routed_census'},flush=True)

if __name__=='__main__':main()
