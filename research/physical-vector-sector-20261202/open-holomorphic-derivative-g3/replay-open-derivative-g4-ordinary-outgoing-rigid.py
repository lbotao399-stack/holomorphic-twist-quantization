#!/usr/bin/env python3
"""Ordinary rigid outgoing vertex at the open-color relative-source probes."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
from multiprocessing import Pool
from collections import defaultdict, Counter
import argparse, hashlib, json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):return SourceFileLoader(name,str(H/(name+".py"))).load_module()
J=load("replay-open-derivative-g4-nonlinear-incoming")
G=load("replay-open-derivative-g3-outgoing-generic-probe")
V=J.V
B=J.B
F=J.F
C=J.C
ZERO=S.S.Zero

def settings(g,flip=False):
    if g==3:
        mom,pol,cs=G.MOM,G.POL,G.COLOR
    else:
        mom,_,cs=V.settings(4)
        pol=V.R.settings(4)[1]
    p=[0,2,1] + list(range(3,g)) if flip else list(range(g))
    return np.array(mom)[p],np.array(pol)[p],tuple(cs[:2])+tuple(cs[j+2] for j in p)

def outgoing_weight(key, colors):
    """Pin each physical exterior color; never sum an omitted exterior leg."""
    assert 5<=len(colors)<=7
    if colors[:2] == (0,0):
        return sum(V.R.col(key,(a,a,*colors[2:])) for a in (1,2,3))
    return V.R.col(key,colors)


class R(V.R.Fast):
    run=J.M.P.Q.T.Ring.run
    def __init__(self,mom,pol,colors,isuv):
        super().__init__(J.M.P.UV(mom,5-len(mom)) if isuv else J.M.P.Numerator(mom),pol,colors)
        self.isuv=isuv
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.sites=self.checks=0
    def evaluate(self,terms,legs,lines,assign,ext,res):
        if len(terms)<2:return
        ck=self.color_key(tuple(terms),tuple(lines),tuple(assign.items()),tuple(ext))
        if ck is None:return
        key=ck[1]
        w=outgoing_weight(key,self.ct)
        if not w:return
        r=np.zeros((len(terms),4),dtype=int)
        for (i,_),j in assign.items():
            if i:r[i:]+=self.mom[j]
        original=tuple(map(tuple,r.tolist()))
        r=J.canonical(original)
        if len(set(r))<2:return
        packed=tuple(self.packed(t,tuple(sorted((j,k) for (h,j),k in assign.items() if h==i and k)))
                     for i,t in enumerate(terms))
        ee=[("L" if j==0 else "X",j,c) for _,j,c in ext]
        temp=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,packed,legs,lines,assign,ee,temp)
        found=temp.get(key,{})
        def spin(x):return np.tensordot(x,self.pol[0],axes=(0,0)) if np.ndim(x) else x
        if self.checks<2 and found:
            alt=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,terms,legs,lines,assign,ext,alt)
            full=alt.get(key,{})
            for k in full.keys()|found.keys():
                for t in full.get(k,{}).keys()|found.get(k,{}).keys():
                    b=full.get(k,{}).get(t,0)
                    if np.ndim(b):
                        for u in self.pol:b=np.tensordot(b,u,axes=(0,0))
                    assert b==spin(found.get(k,{}).get(t,0)),(k,t,b,spin(found.get(k,{}).get(t,0)))
            self.checks+=1
        for k,tags in found.items():
            for t,z in tags.items():
                if t>1:continue
                if self.isuv:
                    self.rows[r][t]+=w*spin(z)
                else:
                    n,e,h=k
                    assert n==len(r)
                    self.rows[r][e,h,t]+=w*spin(z)
        self.sites+=1

def jobs(g,flip):
    md=G.P.MD
    re=G.P.R
    vs={"gg":md.gaugino_gluon(),"gh":md.ghost_gluon(),"3g":re.R.g3,"4g":re.R.g4}
    src=G.P.rigid_full()
    for seq in G.G.L.sequences(tuple(vs.values()),g-1):
        order=g-sum(v.order for v in seq)
        if not seq or order<1:continue
        n=g+2-sum(len(v.terms[0].slots)-2 for v in seq)
        if not any(t.order==order and len(t.slots)==n for t in src.terms):continue
        yield g,flip,tuple(next(k for k,w in vs.items() if v is w) for v in seq),order,n

def wick(j):
    g,flip,word,order,n=j
    mom,pol,c=settings(g,flip)
    md=G.P.MD
    re=G.P.R
    vs={"gg":md.gaugino_gluon(),"gh":md.ghost_gluon(),"3g":re.R.g3,"4g":re.R.g4}
    t=G.P.rigid_full()
    src=B.Vertex(t.name,[x for x in t.terms if x.order==order and len(x.slots)==n],0)
    seq=tuple(vs[z] for z in word)
    ext=[("L" if i==0 else "V",i,l) for i,l in enumerate("CDEF"[:g])]
    raw,uv=R(mom,pol,c,False),R(mom,pol,c,True)
    for engine in (raw,uv):engine.run(src,seq,ext,order=g)
    dy=J.dyadic
    out=[]
    for r in sorted(raw.rows.keys()|uv.rows.keys()):
        polynomials={s:dy(z) for s,z in raw.rows[r].items() if z}
        expected=[dy(uv.rows[r][t])*(1 if t==0 else -2)/J.M.P.D.ANGULAR_SCALE for t in (0,1)]
        p,h=J.simplex_local(r,polynomials)
        assert [p,h]==expected,(j,r,p,h,expected)
        terms=[[e,str(z)] for (e,h,t),z in sorted(polynomials.items()) if t==0]
        assert all(h==0 for e,h,t in polynomials if t==0)
        if terms or p or h:out.append([r,terms,str(p),str(h)])
    return [word,order,n,raw.sites,uv.sites,raw.checks+uv.checks,out]

def grouped(rows):
    vals=defaultdict(lambda:[defaultdict(lambda:ZERO),ZERO,ZERO])
    for *_,rs in rows:
        for r,terms,p,h in rs:
            a=vals[tuple(map(tuple,r))]
            a[1]+=S.sympify(p)
            a[2]+=S.sympify(h)
            for k,z in terms:a[0][tuple(k)]+=S.sympify(z)
    return vals

def reducer(job):
    r,poly,p,h=job
    u=tuple(dict.fromkeys(r))
    assert len(r)==len(u)
    term=tuple((k,str(z)) for k,z in sorted(poly.items()) if z)
    a,b=F.reduce(r,term) if term else (ZERO,ZERO)
    assert a==S.expand(p)==b.coeff(F.LOG),(r,a,p,b)
    cut=None
    if len(u)==3:cut=J.triangle(u,term)
    if len(u)==4:cut=J.M.G.cut(u,term)
    if cut is not None:
        key=F.scalar_symbol(u)
        assert S.expand(b.coeff(key)-cut)==0,(r,key,b.coeff(key),cut)
    return [r,str(a),str(b),str(S.expand(h)),None if cut is None else str(cut)]

def main():
    a=argparse.ArgumentParser()
    a.add_argument("g",type=int,choices=(3,4))
    a.add_argument("out",type=Path)
    a.add_argument("--flip",action="store_true")
    a.add_argument("--calibrate",type=Path)
    a.add_argument("--workers",type=int,default=8)
    args=a.parse_args()
    todo=list(jobs(args.g,args.flip))
    sig=hashlib.sha256(repr(("all-exterior-colors-pinned-v1",todo)).encode()).hexdigest()
    journal=args.out.with_suffix(".wick.jsonl")
    got={}
    key=lambda r:(tuple(r[0]),r[1],r[2])
    if journal.exists():
        for ln in journal.read_text().splitlines():
            s,row=json.loads(ln)
            assert s==sig and key(row) not in got
            got[key(row)]=row
    remain=[j for j in todo if j[2:] not in got]
    if remain:
        with Pool(args.workers) as pool,journal.open("a",buffering=1) as fh:
            for r in pool.imap_unordered(wick,remain):
                got[key(r)]=r
                fh.write(json.dumps([sig,r])+"\n")
                if r[3] or r[4]:print("Wick",*r[:6],len(r[-1]),flush=True)
    vals=grouped(got.values())
    tasks=[(r,dict(pr),p,h) for r,(pr,p,h) in sorted(vals.items())]
    print("Grouped routes",Counter(len(t[0]) for t in tasks),flush=True)
    with Pool(args.workers) as pool: rr=pool.map(reducer,tasks)
    sums=[S.expand(sum(S.sympify(r[k]) for r in rr)) for k in (1,2,3)]
    if args.calibrate:
        ref=json.loads(args.calibrate.read_text())["family"]["rigid"]
        assert sums[:2]==[S.sympify(ref[k]) for k in ("pole","barred_finite")],sums
        assert sums[2]==5+S.I/4,sums
        print("Cubic order pole, barred finite, and explicit hat reproduced",flush=True)
    print("Pole",sums[0],"Hat",sums[2],"Scalar masters",
          Counter(s.name.split("_")[0] for s in sums[1].free_symbols),flush=True)
    output=dict(g=args.g,exchanged=args.flip,words=[r[:6]+[len(r[-1])] for _,r in sorted(got.items())],
                wick_sha256=hashlib.sha256(json.dumps([v for _,v in sorted(got.items())]).encode()).hexdigest(),
                pole=str(sums[0]),barred_finite=str(sums[1]),explicit_hat_finite=str(sums[2]),routes=rr)
    args.out.write_text(json.dumps(output,indent=1)+"\n")

if __name__=="__main__":main()
