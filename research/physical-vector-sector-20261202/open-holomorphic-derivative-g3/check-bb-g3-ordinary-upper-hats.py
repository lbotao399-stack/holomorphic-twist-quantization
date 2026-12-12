#!/usr/bin/env python3
"""Taylor-angular pole and explicit-hat finite checks on the three-field bb upper rows."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
root=Path(__file__).resolve().parent
P0=SourceFileLoader("bb_g3_inputs",str(root/"bb-g3-probe-data.py")).load_module()
C=SourceFileLoader("bb_box_check",str(root/"check-bb-g3-ordinary-box-cut.py")).load_module()
B,A,L,M=C.B,C.A,C.L,C.M

class TaylorAtPoint(B.Engine):
    def __init__(self,mom):
        super().__init__(len(mom),1)
        self.mom=mom
        self.degree_one=(1,)+(0,)*(4*len(mom)-1)
    def momvec(self,mom,axis):
        s,P=mom
        p=super().momvec((s,[0]*self.NE),axis)
        dr=np.array(P)@self.mom
        if np.any(dr):p.t[(0,self.zero_k,self.degree_one)]=dr
        return p
    def inv_sq(self,mom):
        sg,c=mom
        p=np.array(c)@self.mom
        acc={(1,self.zero_k,self.zero_e):np.array(1.)}
        for m,k in enumerate(p):
            if k:
                ix=tuple(int(i==m) for i in range(4))
                acc[2,ix,self.degree_one]=np.array(-2*sg*k)
        return B.PT([],acc)

class Check(B.Ring):
    def __init__(self,mom,pol,sgn):
        super().__init__(M.Model,TaylorAtPoint(mom))
        self.pol,self.sgn=pol,sgn
        self.pole=0j
        self.hat_finite=0j
    def evaluate(self,terms,legs,lines,assign,ext,results):
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        ck=c[1]
        weight=C.C.weights(ck,3)[0]*self.sgn
        if not weight:return
        s=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,s)
        for extmom,byhat in s.get(ck,{}).items():
            assert extmom in (self.E.zero_e,self.E.degree_one)
            for n,A in byhat.items():
                if n>1:continue
                for p in self.pol:
                    A=np.tensordot(A,p,axes=(0,0))
                if n==0:self.pole+=weight*A
                else:self.hat_finite-=2*weight*A

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest",type=Path)
    p.add_argument("--barred",type=Path)
    p.add_argument("--sample",type=int,default=0,choices=(0,1))
    p.add_argument("--spin",type=int,default=0,choices=(0,1))
    args=p.parse_args()
    m,v,l=P0.probe(args.sample,args.spin)
    groups=defaultdict(lambda:[0j,0j])
    for name,src,seq,ext in C.C.census(3):
        for mm,pol,sgn in C.partners(name,m,v,l):
            ring=Check(mm,pol,sgn)
            ring.run(src,seq,ext,order=3)
            groups[name][0]+=ring.pole
            groups[name][1]+=ring.hat_finite
    resc={k:list(map(L.num,v)) for k,v in groups.items()}
    resc["total"]=[S.expand(sum(v[j] for v in resc.values())) for j in range(2)]
    if args.barred:
        ordinary=json.loads(args.barred.read_text())
        assert all(S.sympify(ordinary[k]["pole"])==v[0] for k,v in resc.items())
    for k,v in resc.items():print(k,*v,flush=True)
    args.dest.parent.mkdir(parents=True,exist_ok=True)
    args.dest.write_text(json.dumps({k:list(map(str,v)) for k,v in resc.items()},indent=2)+"\n")
if __name__=="__main__":
    main()
