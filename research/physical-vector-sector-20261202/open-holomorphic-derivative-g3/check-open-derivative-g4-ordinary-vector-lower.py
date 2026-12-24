#!/usr/bin/env python3
"""Exact incoming lower vector amplitudes with independent UV and box checks."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from math import prod
from pathlib import Path
import argparse
import hashlib
import json
from multiprocessing import Pool
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
P=load("replay-open-derivative-g4-ordinary-vector-lower")
G=load("check-bb-g3-ordinary-box-cut")
F=P.V.F
ZERO=S.Integer(0)

def canonical(r):
    assert r[0]==[0,0,0,0]
    return tuple(sorted(map(tuple,r),key=lambda a:(any(a),a)))

@lru_cache(None)
def angular(e,h):
    assert h%2==0
    if any(v%2 for v in e):return ZERO
    return S.Rational(prod(P.B.dfact(v-1) for v in e),
                      prod(range(4,4+sum(e)+h,2)))

def local(route, num):
    n=len(route)
    mean=[S.Rational(sum(v),n) for v in zip(*route)]
    val=[ZERO,ZERO]
    for (e,h,k),z in num.items():
        rank=sum(e)+h
        assert rank<=2*n-3 and k in (0,1)
        if rank==2*n-4:
            x=angular(e,h)
        elif rank==2*n-3:
            # Denominator-first: shift the numerator by the simplex centroid.
            x=-sum(v*p*angular(tuple(t-(i==j) for i,t in enumerate(e)),h)
                   for j,(v,p) in enumerate(zip(e,mean)) if v)
        else:
            continue
        val[k]+=z*x*(1 if k==0 else -2)
    return list(map(S.expand,val))

def load_raw(path):
    tree=defaultdict(lambda:[defaultdict(lambda:defaultdict(lambda:ZERO)),
                            defaultdict(lambda:[ZERO,ZERO]),0,0])
    for order,kind,power,word,mode,sites,rows in json.loads(path.read_text()):
        key=kind,power,word
        raw,uv,_,_=tree[key]
        tree[key][2 if mode=="raw" else 3]+=sites
        for r,rec in rows:
            route=canonical(r)
            for e,h,k,z in rec:
                v=S.sympify(z)
                if mode=="raw":raw[route][tuple(e),h,k]+=v
                else:uv[route][k]+=v*(1 if k==0 else -2)/P.P.D.ANGULAR_SCALE
    return tree

def integrate_one(job):
    rt,row=job
    num=tuple((k,str(z)) for k,z in sorted(row.items()) if z)
    p,f=F.reduce(rt,num)
    assert S.expand(f.coeff(F.LOG)-p)==0,(rt,p,f)
    cut=None
    if len(rt)==4:
        key=F.scalar_symbol(rt)
        cut=G.cut(rt,num)
        assert S.expand(f.coeff(key)-cut)==0,(rt,key,f.coeff(key),cut)
    return [rt,str(p),str(f),None if cut is None else str(cut)]

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path)
    a.add_argument("dest",type=Path)
    a.add_argument("--workers",type=int,default=7)
    a.add_argument("--top",action="store_true")
    args=a.parse_args()
    tree=load_raw(args.raw)
    groups=[]
    source=defaultdict(lambda:defaultdict(lambda:ZERO))
    local_totals=defaultdict(lambda:[ZERO,ZERO])
    for (k,s,w),(raw,uv,sites,hatsites) in sorted(tree.items()):
        group=[ZERO,ZERO]
        for rt in sorted(raw.keys()|uv.keys()):
            terms={gen:z for gen,z in raw[rt].items() if z}
            p,h=local(rt, terms)
            assert (p,h)==tuple(map(S.expand,uv[rt])),(k,s,w,rt,p,h,uv[rt])
            for (e,hr,tag),z in terms.items():
                if tag==0:
                    assert hr==0
                    source[rt][e]+=z
            group[0]+=p
            group[1]+=h
            local_totals[rt][0]+=p
            local_totals[rt][1]+=h
        groups.append({"kind":k,"source_order":s,"ordinary_word":w,
                       "routes":len(raw),"colored_wick_sites":sites,
                       "colored_local_sites":hatsites,
                       "pole":str(S.expand(group[0])),"hat":str(S.expand(group[1]))})
        print("local",k,s,w,sites,hatsites,*group,flush=True)
    source={r:{e:z for e,z in row.items() if z} for r,row in source.items() if any(row.values())}
    if args.top:
        want=defaultdict(lambda:defaultdict(lambda:ZERO))
        for r,num in P.V.matrix_chain(4).items():
            for k,z in num:want[canonical([list(v) for v in r])][k]+=z
        assert {r:{e:z for e,z in row.items() if z} for r,row in want.items()}==source
        ref=P.V.hat_finite(P.V.matrix_chain(4,hat=True))
        assert S.expand(sum(x[1] for x in local_totals.values()))==S.sympify(ref["total"])
        print("Previously verified vector pentagon numerator and explicit hats match exactly.",flush=True)
        args.dest.write_text(json.dumps({"comparison":"exact","groups":groups},indent=2)+"\n")
        return
    journal=args.dest.with_suffix(".routes.jsonl")
    sig=hashlib.sha256(args.raw.read_bytes()).hexdigest()
    got={}
    if journal.exists():
        for l in journal.read_text().splitlines():
            h,row=json.loads(l)
            r=tuple(map(tuple,row[0]))
            assert h==sig and r in source and r not in got
            got[r]=row
    todo=[(r,num) for r,num in sorted(source.items()) if r not in got]
    if todo:
        with Pool(args.workers) as pool,journal.open("a",buffering=1) as fp:
            for row in pool.imap_unordered(integrate_one,todo):
                fp.write(json.dumps([sig,row])+"\n")
                r=tuple(map(tuple,row[0]))
                got[r]=row
                print("reduced",r,row[1],flush=True)
    for rt,(_,p,f,c) in got.items():
        assert S.expand(S.sympify(p)-local_totals[rt][0])==0,(rt,p,local_totals[rt])
    for rt,(p,h) in local_totals.items():
        if rt not in got:assert p==0,(rt,p)
    results={}
    for n in (2,3,4):
        rows=[x for r,x in sorted(got.items()) if len(r)==n]
        p,f=[S.expand(sum(S.sympify(row[j]) for row in rows)) for j in (1,2)]
        h=S.expand(sum(h for r,(_,h) in local_totals.items() if len(r)==n))
        results[str(n)]={"pole":str(p),"barred_finite":str(f),"explicit_hat_finite":str(h),
                         "routes":len(rows),"box_cut_checks":sum(x[3] is not None for x in rows)}
        print("topology",n,len(rows),"pole",p,"hat",h,flush=True)
    args.dest.write_text(json.dumps({"raw_sha256":sig,"groups":groups,"topologies":results,
                                     "routes":[row for _,row in sorted(got.items())]},indent=2)+"\n")

if __name__=="__main__":main()
