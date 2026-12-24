#!/usr/bin/env python3
"""Journal nonlinear raw/UV Wick words before grouping and master reduction."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import prod
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
W=SourceFileLoader("nonlinear5",str(H/"replay-open-derivative-g5-nonlinear-incoming.py")).load_module()
M=W.M
S=M.S
Z=S.S.Zero

def key(j):return j[0],j[1],tuple(j[-1])

def specs(j):
    _,family,mom,pol,*_=j
    assert len(mom)==4
    return [(src,seq,ext) for f,src,seq,ext in W.four_census() if f==family]

JOBS=[]
SPECS=[]
def worker(a):
    i,k=a
    j=JOBS[i]
    pair,family,mom,pol,coef,colors=j
    src,seq,ext=SPECS[i][k]
    assert len(pol)==sum(M.B.HAS_AXIS[f] for f,_,_ in ext)
    rows=[]
    counts=[]
    M.C.weight=W.weight
    for uv in (False,True):
        o=M.Ring(mom,pol,coef,colors,uv)
        o.run(src,seq,ext,order=4)
        counts.append(o.used)
        rows.append([[r,[[t,str(M.dyadic(z) if not uv else M.dyadic(z)*(1 if t==0 else -2)/M.M.P.D.ANGULAR_SCALE)]
                         for t,z in sorted(vals.items()) if z]] for r,vals in sorted(o.rows.items())])
    return [i,k,counts,rows]

def finish(j,wordrows):
    pair,family,mom,pol,coef,colors=j
    n=defaultdict(lambda:defaultdict(lambda:Z))
    u=defaultdict(lambda:[Z,Z])
    counts=Counter()
    for _,_,ct,(raw,uv) in wordrows:
        for lab,c in zip(("raw","uv"),ct):counts[lab]+=c
        for r,values in raw:
            r=tuple(map(tuple,r))
            for (e,h,t),z in values:n[r][tuple(e),h,t]+=S.sympify(z)
        for r,values in uv:
            r=tuple(map(tuple,r))
            for t,z in values:u[r][t]+=S.sympify(z)
    W.R.install()
    F=W.R.F
    check=0
    out=[]
    sums=[Z,Z,Z]
    for r in sorted(u.keys()|n.keys()):
        coeff={t:z for t,z in n[r].items() if z}
        local=M.simplex_local(r,coeff)
        assert local==list(map(S.expand,u[r])),(pair,family,r,local,u[r])
        check+=1
        terms=tuple((e,str(z)) for (e,h,t),z in sorted(coeff.items()) if t==0)
        assert all(h==0 for (e,h,t) in coeff if t==0)
        c=Counter(r)
        repeated=len(c)!=len(r)
        if repeated:
            assert len(c)==len(r)-1 and max(c.values())==2
            soft=next(q for q,p in c.items() if p==2)
            for t in (0,1):
                assert S.expand(sum(z*prod((-q)**k for q,k in zip(soft,e))
                                     for (e,h,w),z in coeff.items() if not h and t==w))==0,(pair,family,r,t)
        p,f=F.reduce(r,terms) if terms else (Z,Z)
        assert p==local[0]==f.coeff(F.LOG),(pair,family,r,p,local,f)
        cut=None
        if terms and len(c)==4:cut=M.M.G.cut(r,terms)
        if terms and len(c)==3:cut=M.M.triple_cut(r,terms) if repeated else M.triangle(r,terms)
        master=F.scalar_symbol(tuple(c)) if cut is not None else None
        if master is not None:assert S.expand(f.coeff(master)-cut)==0,(pair,family,r,master,f.coeff(master),cut)
        if terms or local[1]:
            out.append([r,str(p),str(f),str(local[1]),[str(master),str(cut)] if master is not None else None])
        for i,x in enumerate((p,f,local[1])):sums[i]+=x
    return dict(pair=pair,family=family,colors=colors,p=mom.tolist(),exterior_coefficient=str(M.dyadic(coef)),
                checks=check,counts=counts,routes=out,total=list(map(str,map(S.expand,sums))))

def main():
    a=ArgumentParser()
    a.add_argument("output",type=Path)
    a.add_argument("--journal",type=Path,required=True)
    a.add_argument("--workers",type=int,default=2)
    a.add_argument("--pairs",nargs="+")
    a.add_argument("--families",nargs="+",required=True)
    a.add_argument("--reference",type=Path,nargs="+")
    arg=a.parse_args()
    JOBS.extend(j for j in W.E.sewings(5) if len(j[2])==4 and not j[1].startswith("gauge")
                and (not arg.pairs or j[0] in arg.pairs) and j[1] in arg.families)
    assert JOBS
    allids=[]
    for i,j in enumerate(JOBS):
        sp=specs(j)
        assert sp
        SPECS.append(sp)
        for k,(src,seq,ext) in enumerate(sp):
            allids.append([i,k,src.name,src.terms[0].order,tuple(v.name for v in seq),ext])
    sig=sha256(json.dumps([list(map(W.E.exact,JOBS)),allids],sort_keys=True).encode()).hexdigest()
    allkeys={(r[0],r[1]) for r in allids}
    got={}
    if arg.journal.exists():
        for line in arg.journal.read_text().splitlines():
            h,r=json.loads(line)
            k=tuple(r[:2])
            assert h==sig and k in allkeys and k not in got
            got[k]=r
    todo=sorted(allkeys-got.keys(),key=lambda q:(len(SPECS[q[0]][q[1]][1]),q[0],q[1]))
    print("Word journal",len(got),len(allkeys),"job counts",[(key(j),len(s)) for j,s in zip(JOBS,SPECS)],flush=True)
    if todo:
        with Pool(arg.workers) as pool,arg.journal.open("a",buffering=1) as fh:
            for r in pool.imap_unordered(worker,todo,chunksize=1):
                rr=json.dumps(r,separators=(",",":"))
                fh.write("["+json.dumps(sig)+","+rr+"]\n")
                got[tuple(r[:2])]=json.loads(rr)
                if any(r[2]):print(*r[:3],len(r[3][0]),len(r[3][1]),flush=True)
    out=[finish(j,(got[(i,k)] for k in range(len(SPECS[i])))) for i,j in enumerate(JOBS)]
    if arg.reference:
        refs=[r for p in arg.reference for r in json.loads(p.read_text())]
        old={(r["pair"],r["family"],tuple(r["colors"])):r for r in refs}
        for r in out:
            k=r["pair"],r["family"],tuple(r["colors"])
            assert json.loads(json.dumps(r))==old[k],(k,r["total"],old[k]["total"])
    arg.output.write_text(json.dumps(out,separators=(",",":"))+"\n")
    for r in out:print(r["pair"],r["family"],r["total"][0],r["total"][2],flush=True)

if __name__=="__main__":main()
