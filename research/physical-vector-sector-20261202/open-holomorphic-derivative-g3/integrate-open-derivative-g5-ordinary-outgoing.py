#!/usr/bin/env python3
"""Reduce independently sewn ordinary outgoing packets in the common scalar basis."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from hashlib import sha256
from math import prod
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
W=load("replay-open-derivative-g5-ordinary-outgoing-wick")
L=load("fast-open-derivative-g5-mixed-upper-laurent")
S=W.S
R,G=W.C.R,W.C.G
F=R.F
J=R.J

def work(data):
    # The sparse Gaussian-rational implementation and exact affine geometry
    # handle the unsquared or singly squared pentagons without a soft fit.
    family,(r,poly,p,h,*tail)=data
    F.reduce_polys=G.F.reduce_polys=L.public_reduce
    if family=="rigid":
        assert len(set(r))==len(r)
        return R.reducer((r,poly,p,h))
    assert family=="gauge" and len(tail)==1
    cn=Counter(r)
    u=tuple(cn)
    assert len(u) in (2,3,4,5) and len(r)==len(u)+1 and max(cn.values())==2
    d=next(x for x,k in cn.items() if k==2)
    for terms in (poly,tail[0]):
        soft=S.expand(sum(z*prod((-a)**k for a,k in zip(d,e)) for e,z in terms.items()))
        assert soft==0,(r,soft)
    if len(u)<5:return G.reducer((r,poly,p,h,*tail))
    terms=tuple((e,str(z)) for e,z in sorted(poly.items()) if z)
    aa,bb=F.reduce(r,terms) if terms else (S.S.Zero,S.S.Zero)
    assert aa==S.expand(p)==bb.coeff(F.LOG),(r,aa,p,bb)
    return [r,str(aa),str(bb),str(S.expand(h)),None]

def main():
    p=ArgumentParser()
    p.add_argument("paths",type=Path,nargs="+")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--archive",type=Path)
    p.add_argument("--journal",type=Path,help="Checkpoint exact reduced routes with an input signature")
    a=p.parse_args()
    inp=[json.loads(path.read_text()) for path in a.paths]
    x=inp[0]
    assert all((y["order"],y["family"],y["flip"])==(x["order"],x["family"],x["flip"]) for y in inp)
    family=x["family"]
    rows=[r for v in inp for r in v["rows"]]
    assert len(rows)==len({(tuple(r[0]),r[1],r[2]) for r in rows})
    by_count=Counter(len(r[0])+1 for r in rows)
    vals=(R if family=="rigid" else G).grouped(rows)
    tasks=[(family,(r,dict(t[0]),t[1],t[2],*map(dict,t[3:]))) for r,t in sorted(vals.items()) if any(t)]
    sig=sha256(b"ordinary-outgoing-master-checkpoint-v1\0"+b"\0".join(
        sha256(q.read_bytes()).digest() for q in a.paths)).hexdigest()
    tag=lambda r:tuple(map(tuple,r))
    expected={tag(t[1][0]) for t in tasks}
    seen={}
    if a.journal and a.journal.exists():
        for line in a.journal.read_text().splitlines():
            signature,row=json.loads(line)
            k=tag(row[0])
            assert signature==sig and k in expected and k not in seen
            seen[k]=row
    active=[t for t in tasks if tag(t[1][0]) not in seen]
    if active:
        outstream=a.journal.open("a",buffering=1) if a.journal else None
        try:
            with Pool(a.workers) as pool:
                for row in pool.imap_unordered(work,active,chunksize=1):
                    k=tag(row[0])
                    assert k in expected and k not in seen
                    seen[k]=row
                    if outstream:
                        outstream.write(json.dumps([sig,row],separators=(",",":"))+"\n")
                        print("Reduced outgoing",family,len(seen),len(expected),k,flush=True)
        finally:
            if outstream:outstream.close()
    assert seen.keys()==expected
    got=[seen[tag(t[1][0])] for t in tasks]
    factor=-S.Rational(1,4)
    ss=[S.expand(sum(S.sympify(r[k]) for r in got)) for k in (1,2,3)]
    if a.archive:
        old=json.loads(a.archive.read_text())
        for v,key in zip(ss,("pole","barred_finite","explicit_hat_finite")):
            assert v==S.sympify(old[key]),(key,v,old[key])
    out={"order":x["order"],"family":family,"flip":x["flip"],"candidate_live_words":sorted(by_count.items()),
         "coverage":"Packet coverage only; no nonlinear outgoing, separate bulk, or counterterms.",
         "literal_relative_b_normalization":str(factor),
         "cut_checks":dict(sorted(Counter(len(set(tuple(t) for t in r[0])) for r in got if r[-1] is not None).items())),
         "route_count":len(got),"rows":got}
    for v,key in zip(ss,("pole","barred_finite","explicit_hat_finite")):out["literal_"+key]=str(S.expand(factor*v))
    a.out.write_text(json.dumps(out,indent=1)+"\n")
    print(family,by_count,len(got),out["literal_pole"],out["literal_explicit_hat_finite"],
          sorted(Counter(s.name.split("_")[0] for s in ss[1].free_symbols).items()),flush=True)

if __name__=="__main__":main()
