#!/usr/bin/env python3
"""All primitive marked cycles in the physical one-gluino g^4 projection."""
import argparse
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations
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

def run(order,engine,only=None,resume=None):
    mom,pol,colors=(M.MOM,M.POL,M.COLORS) if order==4 else (
        np.vstack((M.MOM,(1,1,-2,1))),M.POL+(np.array((1,1,1,-1)),),(1,2,1,2,3,1,2))
    ext=tuple((x,j,"CDEFG"[j]) for j,x in enumerate(("L",)+("V",)*(order-1)))
    gg,yy,gh,yyyy=M.D.R.ORD
    rows={}
    for kind in ("partial","connection"):
        for source_order in range(4):
            src=M.source(kind,source_order)
            if not src.terms:continue
            for seq in sequences((gg,yy,yyyy),order-source_order):
                if not seq: continue
                names="/".join(v.name for v in seq)
                if only and names not in only:continue
                key=f"{kind}/{source_order}/{names}"
                if resume and key in resume:
                    row=resume[key]
                    rows[key]=row
                    print(key,row["assignments"],row["finite"],flush=True)
                    continue
                eng=M.Taylor(mom,5-order) if engine=="taylor" else M.R.Numerator(mom)
                obj=Fast(eng,pol,colors)
                obj.run(src,seq,ext,order=order)
                out=obj.integrate()
                assert out[0]==0
                rows[key]={"assignments":obj.counts,"finite":str(out[1])}
                print(key,obj.counts,out[1],flush=True)
                obj.color_key.cache_clear()
    return rows

def main():
    a=argparse.ArgumentParser()
    a.add_argument("order",type=int,choices=(4,5))
    a.add_argument("engine",choices=("taylor","simplex"))
    a.add_argument("dest",type=Path)
    a.add_argument("--only",action="append")
    a.add_argument("--resume-log",type=Path,help="Reuse completed rows from a prior run of this same order and method")
    b=a.parse_args()
    resume={}
    if b.resume_log:
        for line in b.resume_log.read_text().splitlines():
            if not line.startswith(("partial/","connection/")):continue
            key,count,residue=line.split(maxsplit=2)
            assert key not in resume
            resume[key]=dict(assignments=int(count),finite=str(S.expand(S.sympify(residue))))
    r=run(b.order,b.engine,b.only,resume)
    refs=json.loads((H/"out/open-relative-g4-g5-marked-mixed.json").read_text())[str(b.order)]["mixed"]
    for key,row in refs.items():
        a,seq=key.split("/",1)
        k=f"{a}/{b.order-3}/{seq}"
        if k in r:assert r[k]=={"assignments":row["nonzero_color_assignments"],"finite":row["finite"]},(k,r[k],row)
    total=S.expand(sum(S.sympify(v["finite"]) for v in r.values()))
    b.dest.write_text(json.dumps(dict(rows=r,total=str(total),literal=str(S.expand(-total/4))),indent=2)+"\n")
    print("signed total",total,"literal result",S.expand(-total/4),flush=True)
if __name__=="__main__":main()
