#!/usr/bin/env python3
"""All primitive marked cycles in the physical one-gluino g^4 projection."""
import argparse
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations
from math import factorial,prod
from multiprocessing import Pool
import json
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
M=SourceFileLoader("mixed",str(H/"replay-open-derivative-g4-g5-marked-mixed.py")).load_module()
B=M.B
B.PARITY["X"]=0
B.HAS_AXIS["X"]=False

@lru_cache(None)
def col(ck,colors):
    return M.O.contract(ck,dict(zip("ABCDEFG",colors)))

@lru_cache(None)
def entrances(term):
    return tuple((i,j,tuple((n,s.f) for n,s in enumerate(term.slots) if n not in (i,j)))
                 for i,j in permutations(range(len(term.slots)),2)
                 if not any(s.hat and n not in (i,j) for n,s in enumerate(term.slots))
                 and all(n in (i,j) for n,_ in term.hat_mom)
                 and all(s.f in ("V","L") for n,s in enumerate(term.slots) if n not in (i,j)))

class Fast(M.Tweak):
    def __init__(self,eng,pol,colors):
        super().__init__(eng,pol,colors)
        self.ct=tuple(colors)
        self.comp={}
        self.mom=eng.mom if hasattr(eng,"mom") else eng.exterior

    def packed(self,t,local):
        key=(t,local)
        if key in self.comp:return self.comp[key]
        a=t.tensor
        repl=dict(local)
        for j,k in reversed(local): # descend in slot order so earlier tensor axes do not move
            i=sum(x.axis() for x in t.slots[:j])
            a=np.tensordot(a,self.pol[k],axes=(i,0))
        slots=[B.Slot("X",s.col,s.hat,s.label) if j in repl else s for j,s in enumerate(t.slots)]
        u=B.Term(slots,a,t.mom_slots,t.hat_mom,t.bilinears,t.colour,t.name,t.order)
        self.comp[key]=u
        return u

    @lru_cache(None)
    def color_key(self,terms,lines,assign,ext):
        return self.colour(terms,lines,dict(assign),ext)

    def emit(self,ts,legs,ext,remaining):
        links=tuple(((i,legs[i][0 if i==0 else 1]),(i+1,legs[i+1][0]))
                    for i in range(len(legs)-1))+(((len(legs)-1,legs[-1][1]),(0,legs[0][1])),)
        lf=next((v,j) for v,j,f in remaining if f=="L")
        V=tuple((v,j) for v,j,f in remaining if f=="V")
        for perm in permutations(range(1,len(ext))):
            assign={lf:0}|dict(zip(V,perm))
            cols=self.color_key(tuple(ts),links,tuple(assign.items()),ext)
            if cols is None:continue
            weight=col(cols[1],self.ct)
            if not weight:continue
            R=np.zeros((len(ts),4),dtype=int)
            for (i,j),e in assign.items():
                if i:R[i:]+=self.mom[e]
            rt=tuple(map(tuple,R.tolist()))
            self.counts+=1
            if getattr(self,"leading",False) and any((v,j) in assign for v,t in enumerate(ts) for j in t.mom_slots):
                continue # Proper-exterior-derivative terms are below logarithmic degree at g^5.
            tt=tuple(self.packed(t,tuple(sorted((j,k) for (v,j),k in assign.items() if v==i and k)))
                     for i,t in enumerate(ts))
            ee=tuple((("L" if j==0 else "X"),j,k) for _,j,k in ext)
            tmp=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,tt,legs,links,assign,ee,tmp)
            for k,v in tmp.get(cols[1],{}).items():
                for h,x in v.items():
                    if h<=1:self.raw[rt,k,h]+=(x@self.pol[0])*weight

    def run(self,src,seq,ext,order):
        ext=tuple(ext)
        n=len(ext)
        def visit(ts,legs,z,out,lcount):
            i=len(ts)
            if i==len(seq)+1:
                assert len(out)==n
                if lcount==1 and B.can_line(z,ts[0].slots[legs[0][1]]):
                    self.emit(ts,legs,ext,out)
                return
            for t in seq[i-1].terms:
                for a,b,row in entrances(t):
                    c=sum(f=="L" for _,f in row)
                    if c+lcount<=1 and B.can_line(z,t.slots[a]):
                        visit(ts+(t,),legs+((a,b),),t.slots[b],out+tuple((i,j,f) for j,f in row),lcount+c)
        for t in src.terms:
            assert t.order+sum(v.order for v in seq)==order
            for a,b,row in entrances(t):
                c=sum(f=="L" for _,f in row)
                if c<=1:visit((t,),((a,b),),t.slots[a],tuple((0,j,f) for j,f in row),c)

def sequences(verts,n):
    if n==0:yield ()
    if n<=0:return
    for x in verts:
        for sub in sequences(verts,n-x.order):
            yield (x,)+sub

class LeadingTaylor(M.Taylor):
    def momvec(self,mom,axis):
        return B.Engine.momvec(self,(mom[0],(0,)*self.NE),axis)

    def inv_sq(self,mom):
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.)})


class LeadingSimplex(M.R.Numerator):
    def momvec(self,mom,axis):
        return B.Engine.momvec(self,(mom[0],(0,)*self.NE),axis)


@lru_cache(None)
def constant_simplex(n,k,r):
    # n propagators, no shifts in top loop degree: Gamma(n) from
    # combining denominators is canceled by the simplex volume.
    assert sum(k)+r+4==2*n and r%2==0
    if any(v%2 for v in k):
        return S.S.Zero
    j=n-2
    return S.Rational(factorial(j+1)*prod(B.dfact(v-1) for v in k),
                      factorial(n-1)*prod(4+2*i for i in range(j)))


class LeadingRing(Fast):
    leading=True

    def integrate(self):
        if isinstance(self.E,LeadingTaylor):
            return super().integrate()
        out=[S.S.Zero,S.S.Zero]
        for (rt,(m,k,r),h),z in self.raw.items():
            if not z:continue
            assert m==len(rt)
            # In a lower-ranked term even the UV pole is absent.
            if sum(k)+r+4 < 2*m:continue
            out[h]+=M.R.dyadic(z)*constant_simplex(m,k,r)*(1 if not h else -2)
        return list(map(S.expand,out))


def settings(order):
    return (M.MOM,M.POL,M.COLORS) if order==4 else (
        np.vstack((M.MOM,(1,1,-2,1))),M.POL+(np.array((1,1,1,-1)),),(1,2,1,2,3,1,2))


def rows_for(order):
    gg,yy,_,yyyy=M.D.R.ORD
    for kind in ("partial","connection"):
        for src in range(4):
            if not M.source(kind,src).terms:continue
            for seq in sequences((gg,yy,yyyy),order-src):
                if seq:yield kind,src,tuple(x.name for x in seq)


def compute_row(args):
    order,engine,leading,row=args
    kind,src,names=row
    mom,pol,colors=settings(order)
    ext=tuple((x,j,"CDEFG"[j]) for j,x in enumerate(("L",)+("V",)*(order-1)))
    verts={x.name:x for x in M.D.R.ORD}
    seq=tuple(verts[x] for x in names)
    if leading:
        assert order==5
        eng=LeadingTaylor(mom,0) if engine=="taylor" else LeadingSimplex(mom)
        obj=LeadingRing(eng,pol,colors)
    else:
        eng=M.Taylor(mom,5-order) if engine=="taylor" else M.R.Numerator(mom)
        obj=Fast(eng,pol,colors)
    obj.run(M.source(kind,src),seq,ext,order=order)
    out=obj.integrate()
    assert out[0]==0
    obj.color_key.cache_clear()
    return key(row),{"assignments":obj.counts,"finite":str(out[1])}


def key(row):
    kind,src,names=row
    return f"{kind}/{src}/"+"/".join(names)


def reverse(row):
    kind,src,names=row
    return kind,src,names[::-1]


def run(order,engine,only=None,resume=None,leading=False,workers=1,pair_reverse=False):
    selected=[r for r in rows_for(order) if not only or "/".join(r[2]) in only]
    selected_set=set(selected)
    known={} if not resume else resume
    rows={}
    def put(k,r):
        if k in rows:
            assert rows[k]==r,(k,rows[k],r)
        else:
            rows[k]=r
            print(k,r["assignments"],r["finite"],flush=True)

    work=[]
    for r in selected:
        k,opp=key(r),key(reverse(r))
        if k in known:
            if pair_reverse and opp in known:assert known[k]==known[opp],(k,opp)
            put(k,known[k])
        elif pair_reverse and opp in known:
            put(k,known[opp])
        elif not pair_reverse or reverse(r) not in selected_set or k<=opp:
            work.append((order,engine,leading,r))
    mates={key(r):key(reverse(r)) for r in selected if reverse(r) in selected_set}
    def record(results):
        for k,r in results:
            put(k,r)
            if pair_reverse and k in mates:put(mates[k],r)
    if workers>1 and work:
        with Pool(workers) as pool:
            record(pool.imap_unordered(compute_row,work))
    else:
        record(map(compute_row,work))
    return {key(r):rows[key(r)] for r in selected}

def main():
    a=argparse.ArgumentParser()
    a.add_argument("order",type=int,choices=(4,5))
    a.add_argument("engine",choices=("taylor","simplex"))
    a.add_argument("dest",type=Path)
    a.add_argument("--only",action="append")
    a.add_argument("--resume-log",type=Path,help="Reuse completed rows from a prior run of this same order and method")
    a.add_argument("--leading-g5",action="store_true",help="Use the homogeneous logarithmic UV term, for order 5 only")
    a.add_argument("--workers",type=int,default=1)
    a.add_argument("--pair-reverse",action="store_true",help="Use one representative per reversed cycle pair")
    b=a.parse_args()
    assert not b.leading_g5 or b.order==5
    assert b.workers>=1
    resume={}
    if b.resume_log:
        for line in b.resume_log.read_text().splitlines():
            if not line.startswith(("partial/","connection/")):continue
            key,count,residue=line.split(maxsplit=2)
            assert key not in resume
            resume[key]=dict(assignments=int(count),finite=str(S.expand(S.sympify(residue))))
    r=run(b.order,b.engine,b.only,resume,b.leading_g5,b.workers,b.pair_reverse)
    refs=json.loads((H/"out/open-relative-g4-g5-marked-mixed.json").read_text())[str(b.order)]["mixed"]
    for key,row in refs.items():
        a,seq=key.split("/",1)
        k=f"{a}/{b.order-3}/{seq}"
        if k in r:assert r[k]=={"assignments":row["nonzero_color_assignments"],"finite":row["finite"]},(k,r[k],row)
    total=S.expand(sum(S.sympify(v["finite"]) for v in r.values()))
    b.dest.write_text(json.dumps(dict(rows=r,total=str(total),literal=str(S.expand(-total/4))),indent=2)+"\n")
    print("signed total",total,"literal result",S.expand(-total/4),flush=True)
if __name__=="__main__":main()
