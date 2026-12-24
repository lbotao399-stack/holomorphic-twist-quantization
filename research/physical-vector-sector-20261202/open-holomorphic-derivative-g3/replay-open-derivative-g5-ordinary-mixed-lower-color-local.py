#!/usr/bin/env python3
"""Open relative-source cycles with ordinary vector-antifield and shifted-antighost partners at lower topology (barred g5, with a g4 replay control)."""
import argparse,json,hashlib
from collections import Counter, defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product, permutations
from multiprocessing import Pool
from pathlib import Path
import numpy as np

ALT_COLORS = None
import sympy as S
import run_ff_derivative as D

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
V=load("replay-open-derivative-g4-ordinary-vector-pentagons")
Q=load("check-bb-g4-ordinary-gluino-pair")
C=load("check-open-derivative-g4-ordinary-vector-pentagon-masters")
B=Q.B
X=load("replay-open-derivative-g5-ordinary-vector-hexagons")

class UV(V.R.M.Taylor):
    uv=D.uv_scaled

class Numerator(V.R.M.R.Numerator):
    def uv(self,tensor,hat_rank):
        return {(n,e,hat_rank):v for (n,e,z),v in tensor.t.items()
                if z==self.zero_e and np.any(v)}

class Pair(Q.Two):
    def __init__(self,mom,pol,ext,colors,hat):
        super().__init__(mom,pol,ext,0,hat)
        self.E=UV(mom,5-len(mom)) if hat else Numerator(mom)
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
        if len(set(r))<2:return
        assert len(set(r))==len(r)-1 and len(r)<=self.n+2, r
        ee=[("Xd" if f=="Vd" else "X" if f=="V" else f,j,c) for f,j,c in ext]
        projected=self.projected(terms,assign)
        pp=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,projected,legs,lines,assign,ee,pp)
        self.sites+=1
        for k,v in pp.get(ck,{}).items():
            if self.local:
                self.uvrows[r][0]+=w*self.spin(v.get(0,0),ext,True)
                self.uvrows[r][1]+=-2*w*self.spin(v.get(1,0),ext,True)
            else:
                length,e,h=k
                assert length==len(r)
                for t,z in v.items():
                    if t<=1:self.rows[r][e,h,t]+=w*self.spin(z,ext,True)

def jobs(order,mode):
    for channel,base in (("vector-antifield","dfm"),("antighost","cfm")):
        for length in range(order-2):
            for extra in product("fcvq",repeat=length):
                power=order-2-sum(2 if x=="q" else 1 for x in extra)
                if not 0<=power<=3:continue
                for w in sorted({"".join(s) for s in permutations(base+"".join(extra))}):
                    for kind in ("partial","connection") if power else ("partial",):
                        for slot in range(1,order):
                            for hat in (False,True):
                                if mode in ("both","hat" if hat else "barred"):
                                    yield order,channel,slot,hat,w+"/"+kind

SPECIES={"d":("V","c","Vd"),"f":("L","V","L"),"c":("cb","V","c"),
         "v":("V","V","V"),"q":("V","V","V","V"),"m":("cb","L")}
PARTNER={"V":"V","L":"L","c":"cb","cb":"c"}

def source_power(order,seq):
    return order-sum(0 if x=="m" else 2 if x=="q" else 1 for x in seq)

@lru_cache(None)
def admissible(order,channel,word):
    seq,_=word.split("/")
    p=source_power(order,seq)
    assert p>=0
    remaining=Counter(["L","Vd" if channel=="vector-antifield" else "cb",
                       *(["V"]*(order-2-p))])
    def walk(i,prev,ext):
        if i==len(seq):return prev=="V" and not any(ext.values())
        f=SPECIES[seq[i]]
        for a,b in permutations(range(len(f)),2):
            if f[a]!=PARTNER[prev] or f[b] not in PARTNER:continue
            r=ext.copy()
            r.subtract(f[j] for j in range(len(f)) if j not in (a,b))
            if all(n>=0 for n in r.values()) and walk(i+1,f[b],r):return True
        return False
    return walk(0,"V",remaining)

def raw(order,channel,slot,hat,word,prune=True):
    assert not hat
    if order==5:
        mm,physical,colors=X.P.R.settings(5)
    else:
        mm,_,colors=V.settings(order)
        physical=V.R.settings(4)[1] if order==4 else tuple(map(np.array,V.W.G.POL))
    if ALT_COLORS is not None:
        assert order == 5
        colors = ALT_COLORS
    pol=list(physical)
    scalar=1
    m=mm[slot]
    if channel=="vector-antifield":
        pol[slot]=-(m@m)*pol[slot]
    else:
        scalar=-1j*(m@pol[slot])
    active=[0,slot,*[j for j in range(1,order) if j!=slot]]
    kinds=["L",("Vd" if channel=="vector-antifield" else "cb"),*(["V"]*(order-2))]
    ext=[(f,j,"CDEFG"[j]) for f,j in zip(kinds,active)]
    seqword,kind=word.split("/")
    power=source_power(order,seqword)
    ff=V.W.G.P.F.relative_sources(False)[kind]
    src=B.Vertex(ff.name,[t for t in ff.terms if t.order==power and len(t.slots)==power+2],0)
    M=V.W.M
    vertices={"d":V.W.L.v_dd_vertex(),"f":M.gaugino_gluon(),"c":M.ghost_gluon(),
              "v":V.W.G.P.F.R.R.g3,"q":V.W.G.P.F.R.R.g4,"m":M.mixing()}
    seq=tuple(vertices[n] for n in seqword)
    if prune:
        src=Q.T.select(src)
        seq=tuple(map(Q.T.select,seq))
    class Weighted(Pair):
        def propagator(self,*args):
            xs=super().propagator(*args)
            return [x for x in xs if not x[1]] if prune else xs
        def spin(self,v,ext,projected):
            return scalar*super().spin(v,ext,projected)
    pair=Weighted(mm,pol,ext,colors,hat)
    pair.run(src,seq,ext,order=order)
    if hat:
        rows=[[r,*[str(V.R.M.R.dyadic(z)/D.ANGULAR_SCALE) for z in h]] for r,h in sorted(pair.uvrows.items()) if any(h)]
    else:
        rows=[[r,[[e,h,t,str(V.R.M.R.dyadic(z))] for (e,h,t),z in sorted(m.items()) if z]] for r,m in sorted(pair.rows.items()) if any(m.values())]
    return [channel,slot,word,"hat" if hat else "barred",pair.sites,rows]

def do_job(t):
    order,ch,j,hat,w=t
    if not admissible(order,ch,w):return [ch,j,w,"barred",0,[]]
    return raw(*t)

def compare_barred(new,old):
    def clean(rows):
        return {tuple(map(tuple,r)):{tuple(e):z for e,h,t,z in terms if h==t==0}
                for r,terms in rows if any(h==t==0 for e,h,t,z in terms)}
    assert clean(new[5])==clean(old[5]),(new[:5],old[:5])
    assert all(h==t==0 for _,terms in new[5] for e,h,t,z in terms)
    return len(clean(old[5]))

def key(row):
    channel,s,w,h,*_=row
    return (channel,s,w,h)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("order",type=int,choices=(4,5))
    a.add_argument("out",type=Path)
    a.add_argument("--journal",type=Path,required=True)
    a.add_argument("--workers",type=int,default=6)
    a.add_argument("--control",type=Path)
    a.add_argument("--upper-control",type=Path)
    a.add_argument("--limit",type=int)
    a.add_argument("--colors", nargs=7, type=int, choices=(1,2,3))
    b=a.parse_args()
    global ALT_COLORS
    if b.colors is not None:
        assert b.order == 5 and not b.control and not b.upper_control
        ALT_COLORS = tuple(b.colors)
    if b.control:
        data=json.loads(b.control.read_text())
        old=[r for r in data if r[3]=="barred"]
        assert b.order==4 and {key(r) for r in old}=={(ch,j,w,"barred") for _,ch,j,_,w in jobs(4,"barred")}
        excluded=sum(not admissible(4,ch,w) for ch,j,w,_,_,_ in old)
        assert all(not n and not rows for ch,j,w,_,n,rows in old if not admissible(4,ch,w))
        with Pool(b.workers) as pool:
            reproduced=pool.map(do_job,[(4,ch,j,False,w) for ch,j,w,_,_,_ in old],chunksize=2)
        checks=sum(compare_barred(x,y) for x,y in zip(reproduced,old))
        b.out.write_text(json.dumps({"g4_jobs":len(old),"g4_typed_excluded":excluded,"g4_barred_nonzero_routes":checks},indent=2)+"\n")
        print(b.out.read_text(),flush=True)
        return
    if b.upper_control:
        assert b.order==5
        data=json.loads(b.upper_control.read_text())
        checked=[]
        for c in ("vector-antifield","antighost"):
            old=max((r for r in data if r[0]==c and r[3]=="barred" and r[5]),key=lambda r:sum(len(t) for _,t in r[5]))
            ch,j,w,h,n,rows=old
            assert admissible(5,ch,w+"/partial")
            new=raw(5,ch,j,False,w+"/partial")
            ref=[ch,j,w,h,n,[[r,[[e,0,0,z] for e,z in ts]] for r,ts in rows]]
            checked.append([ch,j,w,compare_barred(new,ref)])
        b.out.write_text(json.dumps({"g5_upper_barred_controls":checked},indent=2)+"\n")
        print(b.out.read_text(),flush=True)
        return
    p,v,_=X.P.R.settings(b.order)
    todo=sorted(set(t for t in jobs(b.order,"barred")
                    if t[1]!="antighost" or p[t[2]]@v[t[2]]!=0))
    print("Jobs",len(todo),"species-compatible",sum(admissible(o,ch,w) for o,ch,j,h,w in todo),flush=True)
    sig=hashlib.sha256(repr(todo if ALT_COLORS is None else ("explicit-su2", ALT_COLORS, todo)).encode()).hexdigest()
    old={}
    if b.journal.exists():
        for line in b.journal.read_text().splitlines():
            d,r=json.loads(line)
            assert d==sig and key(r) not in old
            old[key(r)]=r
    work=[t for t in todo if (t[1],t[2],t[4],"hat" if t[3] else "barred") not in old]
    if work:
        with Pool(b.workers) as p:
            for r in p.imap_unordered(do_job,work[:b.limit],chunksize=2):
                with b.journal.open("a") as f:f.write(json.dumps([sig,r])+"\n")
                old[key(r)]=r
                if r[4]:print(*r[:5],len(r[5]),flush=True)
    if len(old)!=len(todo):return
    b.out.write_text(json.dumps([v for _,v in sorted(old.items())],separators=(",",":"))+"\n")

if __name__=="__main__":
    main()
