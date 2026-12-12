#!/usr/bin/env python3
"""Direct g^4/g^5 mixed cubic/quartic marked loops and terminal bubble census."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
R=load("check-open-derivative-g3-upper-hats-simplex")
B,D,M=R.B,R.R.D,R.M
O=R.R.G.O
COLORS=(1,2,1,2,3,3)
MOM=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2)))
POL=tuple(map(np.array,((0,0,1,0),(1,0,0,1),(0,1,1,-1),(0,0,1,1))))

class Taylor(R.R.Engine):
    def __init__(self,mom,degree):
        super().__init__(mom)
        self.EMAX=degree

class Tweak(B.Ring):
    def __init__(self,engine,pol,colors):
        super().__init__(M.Model,engine)
        self.pol=pol
        self.colors=dict(zip("ABCDEFG",colors))
        self.counts=0
        self.raw=defaultdict(complex)
    def evaluate(self,terms,legs,lines,assign,ext,results):
        if any((vi,si) in assign for vi,t in enumerate(terms) for si,_ in t.hat_mom):
            return
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        c=O.contract(ck[1],self.colors)
        if not c:return
        rt=np.zeros((len(terms),len(self.E.mom) if hasattr(self.E,"mom") else len(self.E.exterior)),dtype=int)
        for (v,_),j in assign.items():
            if v:rt[v:,j]+=1
        mm=self.E.mom if hasattr(self.E,"mom") else self.E.exterior
        routes=tuple(tuple(map(int,p)) for p in rt@mm)
        if len(set(routes))==1:return
        self.counts+=1
        val=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,val)
        for k,t in val.get(ck[1],{}).items():
            for h,x in t.items():
                if h>1:continue
                for p in self.pol:x=np.tensordot(x,p,axes=(0,0))
                self.raw[routes,k,h]+=x*c
    def integrate(self):
        out=[S.S.Zero,S.S.Zero]
        for (rt,k,h),z in self.raw.items():
            if not z:continue
            if isinstance(self.E,Taylor):
                assert sum(k)<=self.E.EMAX
                val=R.R.exact(z)
            else:
                m,ex,r=k
                assert m==len(rt)
                val=R.dyadic(z)*R.simplex(rt,ex,r)
            out[h]+=val*(1 if not h else -2)
        return list(map(S.expand,out))

def source(kind,order):
    a,b=[D.sources(x,kind,0)[0] for x in "AB"]
    ts=[]
    for v,n in ((a,1),(b,-1)):
        for t in v.terms:
            assert len(t.slots)==t.order+2
            if t.order==order:
                ts.append(B.Term(t.slots,n*t.tensor,t.mom_slots,t.hat_mom,t.bilinears,t.colour,t.name,t.order))
    return B.Vertex(kind,ts,0)

def compute(mom,pol,colors):
    order=len(mom)
    assert S.Matrix(mom).rank()==4
    assert all(np.any(mom[[i for i in range(order) if shell>>i&1]].sum(axis=0)) for shell in range(1,2**order))
    ext=[(x,j,"CDEFG"[j]) for j,x in enumerate(("L",)+("V",)*(order-1))]
    gg,yy,gh,yyyy=D.R.ORD
    result={}
    for kind in ("partial","connection"):
        src=source(kind,order-3)
        for seq in ((gg,yyyy),(yyyy,gg)):
            q=[]
            for eng in (Taylor(mom,5-order),R.Numerator(mom)):
                ring=Tweak(eng,pol,colors)
                ring.run(src,seq,ext,order=order)
                values=ring.integrate()
                assert values[0]==0
                q.append((ring.counts,values[1]))
            assert q[0]==q[1]
            result[kind+"/"+"/".join(v.name for v in seq)]=dict(nonzero_color_assignments=q[0][0],finite=str(q[0][1]))
            print(kind,[v.name for v in seq],*q[0],flush=True)
    return result

def test_bubbles():
    gg,yy,gh,yyyy=D.R.ORD
    all_v=["V"]*4
    report={}
    for order in (4,5):
        src=source("connection",order-2)
        texts=source("partial",order-2)
        total=0
        ext=["L",*all_v[:order-1]]
        assert src.terms
        assert all(len(t.slots)==4 and sum(s.hat for s in t.slots)%2==0 for t in yyyy.terms)
        for t0,t1 in product((*src.terms,*texts.terms),yyyy.terms):
            for x in permutations(range(len(t0.slots)),2):
                for y in permutations(range(len(t1.slots)),2):
                    if not B.can_line(t0.slots[x[0]],t1.slots[y[0]]) or not B.can_line(t1.slots[y[1]],t0.slots[x[1]]):
                        continue
                    if any(j not in (x if i==0 else y) for i,t in enumerate((t0,t1)) for j,_ in t.hat_mom):
                        continue
                    remain=[s for t,jj in ((t0,x),(t1,y)) for j,s in enumerate(t.slots) if j not in jj]
                    if not any(s.hat for s in remain) and sorted(s.f for s in remain)==sorted(ext):
                        total+=1
        assert total==0
        report[str(order)]=total
    print("terminal source / quartic bubble assignments",report,flush=True)
    return report

if __name__=="__main__":
    switches={
        4:(MOM,POL,COLORS),
        5:(np.vstack((MOM,(1,1,-2,1))),POL+(np.array((1,1,1,-1)),),(1,2,1,2,3,1,2)),
    }
    combined=dict(coupling_terminal_bubbles=test_bubbles())
    for order,(mom,pol,col) in switches.items():
        rows=compute(mom,pol,col)
        total=S.expand(sum(S.sympify(q["finite"]) for q in rows.values()))
        combined[str(order)]=dict(mixed=rows,signed_sum=str(total),literal_relative_two_b=str(S.expand(-total/4)),
            probe=dict(colors=col,momenta=mom.tolist(),polarizations=[x.tolist() for x in pol]))
        print("g^"+str(order),"quartic/cubic subset signed sum",total,flush=True)
    (H/"out/open-relative-g4-g5-marked-mixed.json").write_text(json.dumps(combined,indent=2)+"\n")
