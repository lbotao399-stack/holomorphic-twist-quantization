#!/usr/bin/env python3
"""Open relative-source pentagons with ordinary two-gluino upper sewing."""
import argparse,json,hashlib
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import product
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import sympy as S
import run_ff_derivative as D

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
V=load("replay-open-derivative-g4-ordinary-vector-pentagons")
Q=load("check-bb-g4-ordinary-gluino-pair")
C=load("check-open-derivative-g4-ordinary-vector-pentagon-masters")
B=Q.B

class UV(V.R.M.Taylor):
    uv=D.uv_scaled

class Pair(Q.Two):
    def __init__(self,mom,pol,ext,colors,hat):
        super().__init__(mom,pol,ext,0,hat)
        if hat:self.E=UV(mom,5-len(mom))
        self.cs=colors
        self.local=hat
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.uvrows=defaultdict(lambda:[0j,0j])

    def evaluate(self,terms,legs,lines,assign,ext,res):
        # Filter hat derivatives on external legs, even with no tensor axis.
        if any((i,j) in assign for i,t in enumerate(terms) for j,_ in t.hat_mom):return
        col=self.colour(terms,lines,assign,ext)
        if col is None:return
        ck=col[1]
        if ck not in self.colors:self.colors[ck]=V.R.col(ck,self.cs)
        w=self.colors[ck]
        if not w:return
        ra=np.zeros((len(terms),len(self.mom[0])),dtype=int)
        for (i,_),j in assign.items():
            if i:ra[i:]+=self.mom[ext[j][1]]
        r=tuple(tuple(map(int,t)) for t in ra)
        assert len(set(r))==len(r)
        ee=[("X" if f=="V" else f,j,c) for f,j,c in ext]
        projected=self.projected(terms,assign)
        pp=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,projected,legs,lines,assign,ee,pp)
        self.sites+=1
        for k,v in pp.get(ck,{}).items():
            if self.local:
                self.uvrows[r][0]+=w*self.spin(v.get(0,0),ext,True)
                self.uvrows[r][1]+=-2*w*self.spin(v.get(1,0),ext,True)
            else:
                length,e=k
                assert length==len(r)
                self.rows[r][e]+=w*self.spin(v.get(0,0),ext,True)

def raw(order,slot,hat,word):
    mm,_,colors=V.settings(order)
    if order==4:physical=V.R.settings(4)[1]
    else:physical=tuple(map(np.array,V.W.G.POL))
    pol=list(physical)
    pol[slot]=Q.vertices(mm[slot],pol[slot])
    active=[0,slot,*[j for j in range(1,order) if j!=slot]]
    ext=[("L" if i<2 else "V",j,"CDEF"[j]) for i,j in enumerate(active)]
    ff=V.W.G.P.F.relative_sources(False)["partial"]
    src=B.Vertex(ff.name,[t for t in ff.terms if t.order==0 and len(t.slots)==2],0)
    gg=V.W.M.gaugino_gluon()
    yy=V.W.G.P.F.R.R.g3
    seq=tuple({"f":gg,"v":yy}[n] for n in word)
    # Use the actual unsplit BMHV vertices for explicit hat chains.
    if not hat:
        src=Q.T.select(src)
        seq=tuple(map(Q.T.select,seq))
    pair=Pair(mm,pol,ext,colors,hat)
    pair.run(src,seq,ext,order=order)
    if hat:
        rows=[[r,*[str(V.R.M.R.dyadic(z)/D.ANGULAR_SCALE) for z in h]] for r,h in sorted(pair.uvrows.items()) if any(h)]
    else:
        rows=[[r,[[k,str(V.R.M.R.dyadic(z))] for k,z in sorted(m.items()) if z]] for r,m in sorted(pair.rows.items()) if any(m.values())]
    return [slot,word,"hat" if hat else "barred",pair.sites,rows]

def do_job(t):return raw(*t)

def jobs(order,mode):
    for word0 in product("fv",repeat=order):
        word="".join(word0)
        # A primitive cycle with two different external gluino sockets
        # requires at least two gluino-gluon vertices.
        if word.count("f")<2:continue
        for slot in range(1,order):
            for hat in (False,True):
                if mode not in ("both","hat" if hat else "barred"):continue
                yield order,slot,hat,word

def key(row):
    s,w,h,*_=row
    return (s,w,h)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("order",type=int,choices=(3,4))
    a.add_argument("out",type=Path)
    a.add_argument("--journal",type=Path,required=True)
    a.add_argument("--workers",type=int,default=6)
    a.add_argument("--mode",choices=("both","barred","hat"),default="both")
    b=a.parse_args()
    todo=list(jobs(b.order,b.mode))
    sig=hashlib.sha256(repr(todo).encode()).hexdigest()
    old={}
    if b.journal.exists():
        for line in b.journal.read_text().splitlines():
            d,r=json.loads(line)
            assert d==sig and key(r) not in old
            old[key(r)]=r
    work=[t for t in todo if (t[1],t[3],"hat" if t[2] else "barred") not in old]
    if work:
        with Pool(b.workers) as p:
            for r in p.imap_unordered(do_job,work):
                with b.journal.open("a") as f:f.write(json.dumps([sig,r])+"\n")
                old[key(r)]=r
                print(*r[:4],len(r[4]),flush=True)
    b.out.write_text(json.dumps([v for _,v in sorted(old.items())],separators=(",",":"))+"\n")

if __name__=="__main__":
    main()
