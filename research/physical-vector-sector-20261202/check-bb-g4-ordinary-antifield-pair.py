#!/usr/bin/env python3
"""Direct ordinary bb vector-antifield and antighost partner on a rank-three probe."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
C=SourceFileLoader("census4",str(d/"audit-bb-higher-ordinary-color.py")).load_module()
F=SourceFileLoader("five_masters",str(d/"bmhv-five-route-master-probe.py")).load_module()
A,B,L,M=C.A,C.B,C.L,C.M
B.HAS_AXIS["X"]=False
B.PARITY["X"]=0
B.HAS_AXIS["Xd"]=False
B.PARITY["Xd"]=1

MOM=np.array(((1,0,0,0),(0,1,0,0),(0,0,1,0),(1,2,3,0)))
POL=np.array(((0,0,1,0),(1,1,0,1),(0,1,1,-1),(1,0,1,1)))
COLORS=(1,1,2,2)

def empty():
    return defaultdict(lambda:defaultdict(complex))

class Ring(B.Ring):
    def __init__(self,mom,pol,ext,mode,num):
        super().__init__(M.Model,A.U.G.Numerator(mom))
        self.mom,self.pol,self.ext=mom,pol,ext
        self.rows,self.check=empty(),0
        self.tensors,self.colors={},{}
        self.num,self.mode=num,mode
        self.sites=0
    def projected(self,terms,assign):
        ts=[]
        for j,t in enumerate(terms):
            by={i:k for (v,i),k in assign.items()
                if v==j and t.slots[i].f in ("V","Vd")}
            if not by:
                ts.append(t)
                continue
            cache=(t,tuple(sorted(by.items())))
            if cache not in self.tensors:
                a=t.tensor
                for i in sorted(by,reverse=True):
                    axis=sum(x.axis() for x in t.slots[:i])
                    a=np.tensordot(a,self.pol[by[i]],axes=(axis,0))
                slots=[B.Slot("Xd" if x.f=="Vd" else "X",x.col,x.hat,x.label)
                       if i in by else x for i,x in enumerate(t.slots)]
                self.tensors[cache]=B.Term(slots,a,t.mom_slots,t.hat_mom,t.bilinears,
                                           t.colour,t.name,t.order)
            ts.append(self.tensors.get(cache))
        return tuple(ts)
    def evaluate(self,terms,legs,lines,assign,ext,res):
        if any(x.hat for t in terms for x in t.slots) or any(t.hat_mom for t in terms):
            return
        cs=self.colour(terms,lines,assign,ext)
        if cs is None:return
        ck=cs[1]
        if ck not in self.colors:self.colors[ck]=C.weights(ck,4)[self.num]
        w=self.colors[ck]
        if not w:return
        ra=np.zeros((len(terms),4),dtype=int)
        for (j,_),i in assign.items():
            if j:ra[j:]+=np.eye(4,dtype=int)[ext[i][1]]
        r=tuple(sorted(tuple(map(int,x)) for x in ra@self.mom))
        if len(set(r))<2:return
        temp=defaultdict(lambda:defaultdict(dict))
        project=self.projected(terms,assign)
        ee=[("Xd" if f=="Vd" else "X" if f=="V" else f,j,c) for f,j,c in ext]
        super().evaluate(project,legs,lines,assign,ee,temp)
        x=temp.get(ck,{})
        if self.check<4:
            slow=defaultdict(lambda:defaultdict(dict))
            super().evaluate(terms,legs,lines,assign,ext,slow)
            y=slow.get(ck,{})
            for k in x.keys()|y.keys():
                original=np.asarray(y.get(k,{}).get(0,0))
                if original.ndim:
                    for f,j,c in ext:
                        if f in ("V","Vd","L"):
                            original=np.tensordot(original,self.pol[j],axes=(0,0))
                fast=x.get(k,{}).get(0,0)
                if np.ndim(fast):fast=np.tensordot(fast,self.pol[0],axes=(0,0))
                assert original==fast,(k,original,fast)
            self.check+=1
        self.sites+=1
        for (length,k),vv in x.items():
            assert length==len(r)
            v=vv.get(0,0)
            if np.ndim(v):v=np.tensordot(v,self.pol[0],axes=(0,0))
            self.rows[r][k]+=w*v

def add(a,b):
    for r,row in b.items():
        for k,z in row.items():
            a[r][k]+=z

def select(v):
    return B.Vertex(v.name,[t for t in v.terms if not t.hat_mom and not any(x.hat for x in t.slots)],v.order)

def main():
    raw=defaultdict(empty)
    total_sites=defaultdict(int)
    for fam,src,seq,ext in C.census(4):
        if fam not in ("vector-antifield","antighost"):continue
        pp=POL.copy()
        if fam=="vector-antifield":
            pp[1]=MOM[1]
        ring=Ring(MOM,pp,ext,fam,0)
        ring.run(select(src),tuple(map(select,seq)),ext,order=4)
        add(raw[fam],ring.rows)
        total_sites[fam]+=ring.sites
        print(fam,[x.name for x in seq],ring.sites,"routes",len(ring.rows),"tensor replays",ring.check,flush=True)
    v,h=(raw[k] for k in ("vector-antifield","antighost"))
    assert v and h
    eq=0
    for r in v.keys()|h.keys():
        for k in v[r].keys()|h[r].keys():
            assert h[r].get(k,0)==1j*v[r].get(k,0),(r,k,h[r].get(k,0),v[r].get(k,0))
            eq+=int(h[r].get(k,0)!=0)
    assert eq>0
    print("Antighost = i times longitudinal vector-antifield, nonzero coefficients",eq,"sites",dict(total_sites),flush=True)
    out={"nonzero_longitudinal_coefficients":eq,"wick_assignments":dict(total_sites)}
    (d/"out/bb-g4-antifield-pair.json").write_text(json.dumps(out,indent=1)+"\n")
if __name__=="__main__":main()
