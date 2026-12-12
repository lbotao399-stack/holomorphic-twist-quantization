#!/usr/bin/env python3
"""Intrinsic lower-topology ordinary two-gluino cycles of the open relative source."""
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
        packed=tuple(self.packed(t,tuple(sorted((j,ext[k][1]) for (v,j),k in assign.items() if v==i and ext[k][0]=="V")))
                     for i,t in enumerate(terms))
        ee=tuple(("X" if f=="V" else f,j,c) for f,j,c in ext)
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
                    self.rows[r][e,h,k]+=w*P.Q.Two.spin(self,v,ext,True)

def jobs(order,top):
    for n in range(2,order+1):
        if (n==order)!=top:continue
        for letters in product("fcq",repeat=n):
            if letters.count("f")<2:continue
            word="".join(letters)
            power=order-sum(2 if x=="q" else 1 for x in word)
            if not 0<=power<=3:continue
            for slot in range(1,order):
                for kind in ("partial","connection") if power else ("partial",):
                    for mode in ("raw","uv"):
                        yield order,f"slot-{slot}/"+kind,power,word,mode

def compute(j):
    order,family,power,word,mode=j
    channel,kind=family.split("/")
    slot=int(channel.split("-")[-1])
    mom,_,c=V.settings(order)
    pol=list(V.R.settings(4)[1] if order==4 else tuple(map(np.array,V.W.G.POL)))
    pol[slot]=P.Q.vertices(mom[slot],pol[slot])
    active=[0,slot,*[i for i in range(1,order) if i!=slot]]
    ext=tuple(("L" if i<2 else "V",j,"CDEF"[j]) for i,j in enumerate(active))
    t=V.W.G.P.F.relative_sources(False)[kind]
    src=B.Vertex(t.name,[u for u in t.terms if u.order==power
                         and len(u.slots)==power+2],0)
    M=V.W.G.P.F.R.R
    vv={"c":M.g3,"q":M.g4,"f":V.W.M.gaugino_gluon()}
    r=Ring(mom,pol,c,mode=="uv")
    r.run(src,tuple(vv[ch] for ch in word),ext,order)
    f=V.R.M.R.dyadic
    rows=[[rt,[[e,h,k,str(f(z))] for (e,h,k),z in sorted(row.items()) if z]]
          for rt,row in sorted(r.rows.items()) if any(row.values())]
    r.color_key.cache_clear()
    return [*j,r.counts,rows]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("order",type=int,choices=(3,4))
    p.add_argument("out",type=Path)
    p.add_argument("--journal",type=Path,required=True)
    p.add_argument("--top",action="store_true")
    p.add_argument("--workers",type=int,default=7)
    a=p.parse_args()
    todo=list(jobs(a.order,a.top))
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
