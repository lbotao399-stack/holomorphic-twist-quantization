#!/usr/bin/env python3
"""Intrinsic lower-topology ordinary vector cycles, including the five-exterior-field probe."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import product
from multiprocessing import Pool
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
V=load("replay-open-derivative-g4-ordinary-vector-pentagons")
P=load("replay-open-derivative-g4-ordinary-mixed-pentagons")
X=load("replay-open-derivative-g5-ordinary-vector-hexagons")
B=V.B

class Numerator(V.R.M.R.Numerator):
    def uv(self,tensor,hat_rank):
        return {(n,e,hat_rank):v for (n,e,z),v in tensor.t.items()
                if z==self.zero_e and np.any(v)}

class Ring(V.R.Fast):
    run=P.Q.T.Ring.run
    def __init__(self,mom,pol,colors,hats):
        super().__init__(P.UV(mom,5-len(mom)) if hats else Numerator(mom),pol,colors)
        self.local=hats
        self.rows=defaultdict(lambda:defaultdict(complex))

    def evaluate(self,terms,legs,lines,assign,ext,results):
        if any(terms[j].slots[k].hat for j,k in assign):return
        if any((j,k) in assign for j,t in enumerate(terms) for k,_ in t.hat_mom):return
        col=self.color_key(tuple(terms),tuple(lines),tuple(assign.items()),tuple(ext))
        if col is None:return
        w=V.R.col(col[1],self.ct)
        if not w:return
        route=np.zeros((len(terms),4),dtype=int)
        for (j,_),i in assign.items():
            if j:route[j:]+=self.mom[ext[i][1]]
        r=tuple(map(tuple,route.tolist()))
        # A single-vertex cycle is scaleless. Barred external momenta ensure
        # that all other paths have distinct denominators in this family.
        if len(r)==1:return
        assert len(set(r))==len(r)
        packed=tuple(self.packed(t,tuple(sorted((j,k) for (v,j),k in assign.items() if v==i)))
                     for i,t in enumerate(terms))
        ee=tuple(("X",j,c) for _,j,c in ext)
        out=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,packed,legs,lines,assign,ee,out)
        self.counts+=1
        for e,vals in out.get(col[1],{}).items():
            if not self.local:
                n,e,h=e
                assert n==len(r)
            else:
                h=0
            for k,v in vals.items():
                if k<=1:
                    self.rows[r][e,h,k]+=w*v

def jobs(n,top):
    for w in range(1,n+1):
        if (w==n)!=top:continue
        for word in product("cq",repeat=w):
            s=n-sum(1 if x=="c" else 2 for x in word)
            if not 0<=s<=3:continue
            for kind in ("partial","connection") if s else ("partial",):
                for mode in ("raw","uv"):
                    yield n,kind,s,"".join(word),mode

def compute(j):
    order,kind,power,word,mode=j
    mom,pol,c=X.settings(order) if order==5 else V.settings(order)
    assert len(word)>=1
    ext=tuple(("V",i,"CDEFG"[i]) for i in range(order))
    src=V.W.G.P.F.relative_sources(False)[kind]
    src=B.Vertex(src.name,[t for t in src.terms if t.order==power
                           and len(t.slots)==power+2],0)
    M=V.W.G.P.F.R.R
    seq=tuple(M.g3 if ch=="c" else M.g4 for ch in word)
    r=Ring(mom,pol,c,mode=="uv")
    r.run(src,seq,ext,order)
    f=V.R.M.R.dyadic
    rows=[[rt,[[e,h,k,str(f(z))] for (e,h,k),z in sorted(row.items()) if z]]
          for rt,row in sorted(r.rows.items()) if any(row.values())]
    r.color_key.cache_clear()
    return [*j,r.counts,rows]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("order",type=int,choices=(3,4,5))
    p.add_argument("out",type=Path)
    p.add_argument("--journal",type=Path,required=True)
    p.add_argument("--top",action="store_true")
    p.add_argument("--workers",type=int,default=7)
    p.add_argument("--sector",action="append",help="Select kind:source-order:word; repeat for more than one.")
    a=p.parse_args()
    todo=[j for j in jobs(a.order,a.top) if not a.sector or f"{j[1]}:{j[2]}:{j[3]}" in a.sector]
    assert todo
    sig=hashlib.sha256(repr(todo).encode()).hexdigest()
    got={}
    if a.journal.exists():
        for line in a.journal.read_text().splitlines():
            s,row=json.loads(line)
            k=tuple(row[:5])
            assert s==sig and k not in got
            got[k]=row
    work=[k for k in todo if k not in got]
    if work:
        with Pool(a.workers) as pool,a.journal.open("a",buffering=1) as fh:
            for row in pool.imap_unordered(compute,work):
                fh.write(json.dumps([sig,row])+"\n")
                print(*row[:6],len(row[6]),flush=True)
                got[tuple(row[:5])]=row
    assert len(got)==len(todo)
    a.out.write_text(json.dumps([got[k] for k in sorted(got)],separators=(",",":"))+"\n")

if __name__=="__main__":main()
