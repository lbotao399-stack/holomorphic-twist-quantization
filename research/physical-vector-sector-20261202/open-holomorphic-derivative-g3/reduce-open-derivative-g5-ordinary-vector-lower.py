#!/usr/bin/env python3
"""Exact lower vector tensor reduction with dimensional affine route checks."""
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
from multiprocessing import Pool
import argparse
import json
import sympy as S
H=Path(__file__).resolve().parent
def load(name):return SourceFileLoader(name,str(H/(name+".py"))).load_module()
L=load("replay-open-derivative-g5-ordinary-vector-lower-local")
A=load("check-open-derivative-g5-hexagon-fast-pentagon")
C=load("check-open-derivative-g5-ordinary-vector-hexagon-boxes")
X=L.X
F=A.F
F.angular=A.fast_angular
I=S.QQ_I

def source_groups(packet):
    orientations={}
    out=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    bysize=defaultdict(lambda:[0,S.S.Zero,S.S.Zero])
    source={}
    for n,k,g,w,raw,p,h,_ in packet:
        id=(k,g,w)
        assert id not in orientations
        rmap=L.decode(raw)
        orientations[id]=rmap
        deg=len(w)+1
        obs=bysize[deg]
        obs[0]+=len(rmap)
        obs[1]+=S.sympify(p);obs[2]+=S.sympify(h)
        for r,row in rmap.items():
            for (e,hr,k),v in row.items():
                if k:
                    continue
                assert hr==0
                out[r][e]+=v
    ncheck=0
    for (k,g,w),rows in orientations.items():
        alt=orientations.get((k,g,w[::-1]))
        if alt is None:
            continue
        assert len(rows)==len(alt)
        for r,n in rows.items():
            p=r[-1]
            rev=tuple(tuple(x-y for x,y in zip(p,u)) for u in r[::-1])
            target={(e,h,o):I.from_sympy(v) for (e,h,o),v in alt[rev].items()}
            obs=defaultdict(lambda:I.zero)
            for (e,h,o),v in n.items():
                z=I.from_sympy(v)*(-1)**sum(e)
                for q,t in X.translated_monomial(e,tuple(-z for z in p)):
                    obs[q,h,o]+=z*t
            assert {q:z for q,z in obs.items() if z}==target,(k,g,w,r)
            ncheck+=1
    print("exact orientation reversals",ncheck,flush=True)
    grouped=X.group({r:[(e,S.expand(w)) for e,w in n.items() if w] for r,n in out.items()},False)
    return grouped,bysize,ncheck

def box_sums(routes,num):
    if len(routes)<4:
        return {}
    terms=[(k,I.from_sympy(z)) for k,z in num]
    out=defaultdict(lambda:I.zero)
    for _,sym,c in C.route_cuts(routes,terms):
        out[sym]+=c
    return {k:I.to_sympy(c) for k,c in out.items() if c}

@lru_cache(None)
def affines(routes):
    d=len(routes)
    M=S.Matrix([[1]*d, *map(list,zip(*routes))])
    kernel=M.nullspace()
    if not kernel:return ("independent",())
    squares=[F.sq(r,(0,0,0,0)) for r in routes]
    for v in kernel:
        z=v.dot(squares)
        if z:
            return ("constant",tuple(v/z))
    return ("homogeneous",tuple(kernel[0]))

def expand_affine(routes,weight=S.S.One,depth=0):
    count=Counter(routes)
    live=tuple(count)
    if len(live)<2:
        return
    mode,c=affines(live)
    if mode=="independent":
        yield routes,weight
        return
    assert depth<4,(routes,mode)
    if mode=="constant":
        for r,w in zip(live,c):
            if w:
                j=routes.index(r)
                yield from expand_affine(routes[:j]+routes[j+1:],weight*w,depth+1)
    else:
        # With sum c_i D_i=0, divide by an additional D_anchor.
        # This keeps the number of powers while shortening the shift set.
        j=next(i for i,x in enumerate(c) if x)
        assert all(p==1 for p in count.values()),(routes,mode)
        for k,w in enumerate(c):
            if k!=j and w:
                yield from expand_affine(routes[:k]+routes[k+1:]+(live[j],),-weight*w/c[j],depth+1)

def contract(job):
    r,num,want=job
    p=f=S.S.Zero
    box=defaultdict(lambda:S.S.Zero)
    count=0
    for q,c in expand_affine(r):
        assert num
        pp,ff=F.reduce(q,num)
        p+=c*pp;f+=c*ff
        if len(q)==len(set(q)) and len(q)>=4:
            for key,z in box_sums(q,num).items():
                box[key]+=c*z
            count+=1
    p,f=map(S.expand,(p,f))
    assert p==want,(r,p,want)
    assert f.coeff(F.LOG)==p,(r,p,f.coeff(F.LOG))
    if count and affines(r)[0]!="homogeneous":
        keys={str(z) for z in f.free_symbols if z.name.startswith("box_")}|set(box)
        assert all(S.expand(f.coeff(S.Symbol(k))-box[k])==0 for k in keys),(r,keys)
    rec={str(k):F.MASTER[k] for k in f.free_symbols if k in F.MASTER}
    return r,str(p),str(f),rec,count

def main():
    p=argparse.ArgumentParser()
    p.add_argument("raw",type=Path);p.add_argument("dest",type=Path)
    p.add_argument("--journal",type=Path,required=True)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--limit",type=int)
    a=p.parse_args()
    data=a.raw.read_bytes()
    sig=sha256(data).hexdigest()
    src,declared,reversal=source_groups(json.loads(data))
    src={r:n for r,n in src.items() if n}
    for n,(_,p0,_) in declared.items():
        obs=S.expand(sum(X.combine_local({r:t for r,t in src.items() if len(r)==n},False).values()))
        assert obs==S.expand(p0),(n,obs,p0)
    jobs=[]
    mirrors={}
    seen={}
    if a.journal.exists():
        for l in a.journal.read_text().splitlines():
            s,r,*v=json.loads(l)
            assert s==sig
            seen[tuple(map(tuple,r))]=v
    for r,num in sorted(src.items()):
        key=tuple(sorted(tuple(x-y for x,y in zip(r[-1],u)) for u in r))
        mirrors[r]=min(r,key)
        assert key in src
        if r==mirrors[r] and r not in seen:
            p=X.combine_local({r:num},False)[r]
            jobs.append((r,num,p))
    mode=Counter((len(r),affines(r)[0]) for r in src)
    print("census",sorted(mode.items()),"journal",len(seen),"missing independent",len(jobs),flush=True)
    tasks=jobs[:a.limit]
    if tasks:
        with Pool(a.workers) as pool:
            for r,*ans in pool.imap_unordered(contract,tasks,chunksize=1):
                with a.journal.open("a") as fd:
                    fd.write(json.dumps([sig,r,*ans],separators=(",",":"))+"\n")
                seen[r]=ans
                print("reduced",len(seen),r,ans[0],flush=True)
    if len(seen)!=len(set(mirrors.values())):
        return
    summary={}
    for n,(_,p0,h) in declared.items():
        rows=[seen[mirrors[r]] for r in src if len(r)==n]
        pp=S.expand(sum(S.sympify(x[0]) for x in rows))
        assert pp==S.expand(p0)
        ff=S.expand(sum(S.sympify(x[1]) for x in rows))
        masters={}
        for _,_,m,_ in rows:masters.update(m)
        summary[str(n)]={"routes":len(rows),"pole":str(pp),"barred_finite":str(ff),
                         "explicit_hat_finite":str(S.expand(h)),
                         "regular_box_cut_checks":sum(x[3] for x in rows),
                         "scalar_masters":{k:v for k,v in masters.items() if S.Symbol(k) in ff.free_symbols}}
    a.dest.write_text(json.dumps({"input_sha256":sig,"raw_orientation_checks":reversal,
                                 "affine_geometry":[[n,s,c] for (n,s),c in sorted(mode.items())],
                                 "topologies":summary},separators=(",",":"))+"\n")
if __name__=="__main__":main()
