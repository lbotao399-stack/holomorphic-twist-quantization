#!/usr/bin/env python3
"""Exact two-gluino upper Wick audit, rank check and canonical affine grouping."""
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import lcm
from itertools import permutations
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
U=load("replay-open-derivative-g5-ordinary-gluino-pair-upper")
J=load("check-open-derivative-g5-mixed-upper-integer")
G=load("group-open-derivative-g5-mixed-upper-integer")

@lru_cache(None)
def geometry(r):
    m=S.Matrix([[1]*6,*map(list,zip(*r))])
    basis=m.nullspace()
    assert len(basis)==1
    cof=tuple((-1)**i*m[:,[j for j in range(6) if j!=i]].det() for i in range(6))
    assert any(cof)
    sq=[sum(x*x for x in q) for q in r]
    c=sum(x*y for x,y in zip(sq,cof))
    if not c:return None,tuple(int(v) for v in cof)
    back=tuple(x/c for x in cof)
    affine=dict(G.M.affine(r))
    assert tuple(affine.get(i,0) for i in range(6))==back
    return tuple(map(str,back)),None

def geometry_census():
    mm,_,colors=U.X.P.R.settings(5)
    exceptions=[]
    for order in permutations(range(5)):
        r=((0,0,0,0),*(tuple(map(int,sum((mm[j] for j in order[:i]),0))) for i in range(1,6)))
        a,hom=geometry(r)
        if hom:
            ec=[int(colors[2+j]) for j in order]
            # The two curvature source legs carry A and B individually.
            # All five cubic color factors are f tensors. At either
            # orientation the endpoint adjacent to A has exterior color A.
            assert ec[0]==ec[-1]==int(colors[0])
            exceptions.append([order,ec,hom])
        else: assert a
    assert [tuple(row[0]) for row in exceptions]==[(0,2,4,1,3),(3,1,4,2,0)]
    return exceptions

def verify(raw_bytes):
    z=json.loads(raw_bytes)
    keys={(j,w,'barred') for w in U.words(5) for j in range(1,5)}
    assert len(z)==len(keys)==104 and keys=={tuple(x[:3]) for x in z}
    d=1
    for j,w,h,n,rs in z:
        if not U.admissible(w):assert not (n or rs)
        for r,ts in rs:
            for e,t in ts:d=lcm(d,*(k.denominator for k in J.parts(t)))
    assert (d & (d-1))==0
    seen={}
    g=defaultdict(dict)
    hr=Counter()
    rseen=set()
    exceptional=defaultdict(dict)
    for j,w,h,n,rows in z:
        for r,ts in rows:
            r=tuple(map(tuple,r))
            assert r[0]==(0,0,0,0) and len(r)==len(set(r))==6
            f={tuple(e):tuple(int(x*d) for x in J.parts(t)) for e,t in ts}
            assert len(f)==len(ts) and f
            assert all(len(e)==4 and min(e)>=0 for e in f)
            degree=max(map(sum,f))
            assert degree<=7
            k=j,w,r
            assert k not in seen
            seen[k]=f
            _,hom=geometry(r)
            rseen.add(r)
            hr[j,degree]+=1
            tgt=(exceptional if hom else g)[j,tuple(sorted(r))]
            for e,(a,b) in f.items():J.collect(tgt,e,a,b)
    for (j,w,r),f in seen.items():
        q,h=J.orient(r,f)
        assert seen[j,w[::-1],q]==h,(j,w,r,q)
    packets={"denominator":d,"groups":[["gluino-pair",j,r,[[e,a,b] for e,(a,b) in sorted(f.items())]] for (j,r),f in sorted(g.items()) if f]}
    source,pinched=G.produce(packets)
    assert all(len(r)==len(set(r))==5 for _,r,_,_ in pinched)
    extra=[["gluino-pair",j,r,[[e,a,b] for e,(a,b) in sorted(f.items())]]
           for (j,r),f in sorted(exceptional.items()) if f]
    exceptions=geometry_census()
    assert not extra,('a homogeneous route unexpectedly survives endpoint color',len(extra))
    receipt={"raw_sha256":sha256(raw_bytes).hexdigest(),"all_typed_rows":len(z),
        "species_compatible":sum(U.admissible(w) for j,w,*_ in z),
        "nonzero_words":sum(bool(r[4]) for r in z),"integer_denominator":d,
        "ordered_reversal_and_degree_checks":len(seen),"exact_affine_cofactor_checks":len(rseen),
        "homogeneous_affine_canonical_groups_not_integrated":len(extra),
        "homogeneous_orderings_killed_by_endpoint_color":exceptions,
        "degree_census":[[*k,v] for k,v in sorted(hr.items())],
        "pre_pinch_canonical_classes":sum(bool(q) for q in source.values()),
        "post_pinch_canonical_classes":len(pinched)}
    return receipt,packets,{"groups":pinched,"source_equivalence_classes":receipt["pre_pinch_canonical_classes"],"raw_sha256":receipt["raw_sha256"],"homogeneous_unintegrated":extra,"homogeneous_denominator":d}

def main():
    p=argparse.ArgumentParser()
    for item in ("raw","receipt","prepinch","pinched"):p.add_argument(item,type=Path)
    a=p.parse_args()
    s,g,q=verify(a.raw.read_bytes())
    print(s,flush=True)
    for path,v in ((a.receipt,s),(a.prepinch,g),(a.pinched,q)):path.write_text(json.dumps(v,separators=(',',':'))+'\n')
if __name__=="__main__":main()
