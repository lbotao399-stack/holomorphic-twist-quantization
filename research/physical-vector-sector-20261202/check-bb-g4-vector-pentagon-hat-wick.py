#!/usr/bin/env python3
"""Independent full Wick replay of the leading hat polynomial on one routing."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from math import prod
from pathlib import Path
import numpy as np
import sympy as S
import sys

d=Path(__file__).resolve().parent
H=SourceFileLoader("pentagon_hats",str(d/"check-bb-g4-vector-pentagon-hats.py")).load_module()
O=H.O
C,B=O.C,O.C.B
P=(0,1,2,3)
COLOR=(1,1,2,2)
LOOP=(1,-2,3,5)
MOM=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2)))
BARRED="--barred-routing" in sys.argv
POL=(O.M.QV_bar_spinor()[:,2],np.array((1,0,0,1)),
     np.array((0,1,1,-1)),np.array((0,0,1,1)))
B.HAS_AXIS["X"]=False
B.PARITY["X"]=0

class Num(B.Engine):
    def __init__(self):
        super().__init__(4,0)
    def momvec(self,mom,axis):
        z=np.array(LOOP)*mom[0]+(np.array(mom[1])@MOM if BARRED else 0)
        return B.PT([axis],{(0,self.zero_k,self.zero_e):z})
    def inv_sq(self,mom):
        return B.PT([],{(0,self.zero_k,self.zero_e):np.array(1)})
    def uv(self,tensor,hat_rank):
        return {hat_rank:v for (_,_,_),v in tensor.t.items()}

class Wick(B.Ring):
    def __init__(self):
        super().__init__(O.M.Model,Num())
        self.result=defaultdict(complex)
        self.sites=0
    def evaluate(self,terms,legs,lines,assign,ext,results):
        if tuple(k for (_,si),k in sorted(assign.items()))!=P:return
        if any(terms[vi].slots[si].hat for vi,si in assign):return
        if BARRED and any(slot.hat for t in terms for slot in t.slots):return
        if BARRED and any(t.hat_mom for t in terms):return
        if any((vi,si) in assign for vi,t in enumerate(terms) for si,label in t.hat_mom):return
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        wt=C.weights(c[1],4)[0]
        if not wt:return
        ts=[]
        for vi,t in enumerate(terms):
            by={si:k for (vv,si),k in assign.items() if vv==vi}
            a=t.tensor
            for si in by:
                assert t.slots[si].axis()
                axis=sum(z.axis() for z in t.slots[:si])
                a=np.tensordot(a,POL[by[si]],axes=(axis,0))
            slots=[B.Slot("X",s.col,s.hat,s.label) if i in by else s for i,s in enumerate(t.slots)]
            ts.append(B.Term(slots,a,t.mom_slots,t.hat_mom,t.bilinears,t.colour,t.name,t.order))
        ee=[("X",j,n) for _,j,n in ext]
        res=defaultdict(lambda:defaultdict(dict))
        super().evaluate(tuple(ts),legs,lines,assign,ee,res)
        for rank in res.get(c[1],{}):
            for n,value in res[c[1]][rank].items():
                self.result[rank,n]+=wt*value
        self.sites+=1

def main():
    w=Wick()
    for family,src,seq,ext in C.census(4):
        if family=="vector" and len(seq)==4:w.run(src,seq,ext,order=4)
    got={k:O.L.num(v) for k,v in w.result.items() if v}
    if BARRED:
        rows={order:poly for order,rt,poly in O.internal(MOM,POL,COLOR)}
        check=S.expand(sum(S.sympify(z)*prod(k**e for k,e in zip(LOOP,ex))
                           for ex,z in rows[P]))
        assert got=={(0,0):check},(got,check)
        print("Routed barred numerator exact check:",w.sites,"full Wick assignments; value",check)
        return
    # Tensor Wick's H contains both the pairings and the resulting
    # closed-index factors. Contracting |hat ell|^r yields
    # n(n+2)...(n+r-2), not (r-1)!! times a single n.
    want=defaultdict(complex)
    n=S.Symbol('n')
    for ex,z in H.numerator(POL,P).items():
        rank=ex[4]
        pairings=S.Poly(prod(n+j for j in range(0,rank,2)),n)
        for (power,),coef in pairings.terms():
            want[rank,power]+=O.color(COLOR)*int(coef)*z*prod(k**e for k,e in zip(LOOP,ex[:4]))
    expected={k:O.L.num(x) for k,x in want.items() if x}
    assert got==expected,(got,expected)
    print("Full Wick attachments:",w.sites,"leading hat coefficients:",sorted(got.items()),flush=True)

if __name__=="__main__":
    main()
