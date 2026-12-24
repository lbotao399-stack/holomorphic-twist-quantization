#!/usr/bin/env python3
"""Bare BMHV ghost-curvature graph census for the lower coupling powers."""
from argparse import ArgumentParser
from hashlib import sha256
from multiprocessing import Pool
from pathlib import Path
import json
import math

import numpy as np
import sympy as S

import graphs_two_derivatives as G

L, MD, T = G.L, G.MD, G.T

def insertions(dirs):
    c=MD.ghost_c("A")
    e=MD.product(c,T.dletter(MD.E_f("B"),dirs),"E")
    o=MD.product(c,T.dletter(MD.f_part("B"),dirs),"O")
    return MD.scaled(e,-1),o

def tasks(dirs, order):
    e,o=insertions(dirs)
    out=[("operator",e,seq,1) for seq in L.sequences(T.ORD,order,extra=G.MIX)]
    out.extend(("bulk",o,seq[:j]+[T.D0]+seq[j:],-1)
               for seq in L.sequences(T.ORD,order-1,extra=G.MIX) for j in range(len(seq)+1))
    return out

def poly(arr,ext,exponents):
    G.dyadic(arr,64)
    assert arr.shape==(4,)*len(ext)
    f=[L.LEGS[j]["L"] if kind=="L" else L.vec_mu(j,"V") for kind,j,_ in ext]
    val=sum((int((64*arr[ix]).real)+S.I*int((64*arr[ix]).imag))*
            math.prod(v[k] for v,k in zip(f,ix)) for ix in zip(*np.nonzero(arr)))
    mom=math.prod(L.vec_mu(j,"p")[mu]**k for j in range(len(ext))
                  for mu,k in enumerate(exponents[4*j:4*j+4]) if k)
    return S.expand(val*mom/(64*G.SCALE))

config=None
jobs=[]

def job(j):
    dirs,order=config
    channel,insert,seq,sign=jobs[j]
    ext=[("L",0,"C"),("L",1,"D")]+[("V",k,"EF"[k-2]) for k in range(2,order)]
    degree=2+len(dirs)-order
    engine=G.ScaledEngine(n_ext=order,emax=degree)
    ring=L.P.PDRing(MD.Model,engine)
    ring.run(insert,seq,ext,order=order)
    out={}
    word=[v.name for v in seq]
    for (names,route), colors in ring.store.items():
        label="|".join(word)+" :: "+",".join(names)+" :: "+str(route)
        for color, row in colors.items():
            terms=[S.S.Zero,S.S.Zero]
            for ee, coeffs in row.items():
                for k,arr in coeffs.items():
                    if k in (0,1) and np.any(arr):
                        assert sum(ee)==degree,(j,label,ee,k,degree)
                        terms[k]+=poly(arr,ext,ee)*sign*(1 if k==0 else -2)
            pole,fin=map(S.expand,terms)
            if pole or fin:
                rec=out.setdefault(label,{})
                color_key=L.ck_json(color)
                assert color_key not in rec
                rec[color_key]={"pole":str(pole),"fin":str(fin)}
    return j,channel,word,out

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("order",type=int,choices=(2,3,4))
    p.add_argument("output",type=Path)
    p.add_argument("--directions",type=int,choices=(0,1),nargs="+",default=(0,0))
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--limit",type=int)
    a=p.parse_args()
    dirs=tuple(a.directions)
    assert len(dirs) in (1,2) and 2+len(dirs)>=a.order
    global config,jobs
    config=dirs,a.order
    jobs=tasks(*config)
    sig=sha256(repr((config,[(ch,[v.name for v in s]) for ch,_,s,_ in jobs])).encode()).hexdigest()
    journal=a.output.with_suffix(".jsonl")
    done={}
    if journal.exists():
        for ln in journal.read_text().splitlines():
            signature,row=json.loads(ln)
            assert signature==sig and row[0] not in done
            done[row[0]]=row
    pending=[i for i in range(len(jobs)) if i not in done]
    print("word count",len(jobs),"pending",len(pending),flush=True)
    if pending:
        with Pool(a.workers) as pool,journal.open("a",buffering=1) as log:
            for row in pool.imap_unordered(job,pending[:a.limit]):
                log.write(json.dumps([sig,row],separators=(",",":"))+"\n")
                done[row[0]]=row
                if row[-1]:
                    print(len(done),row[:3],len(row[-1]),flush=True)
    if len(done)==len(jobs):
        a.output.write_text(json.dumps({"scope":"Bare marked cuts before adding any finite pair counterterm.",
                                        "g_order":a.order,"directions":dirs,"direction":dirs[0],
                                        "rows":[done[i] for i in sorted(done)]},indent=1)+"\n")

if __name__=="__main__":
    main()
