#!/usr/bin/env python3
"""Independent local UV and finite hat residues for the transverse antifield pair."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
T=SourceFileLoader("transverse",str(d/"check-bb-g4-ordinary-antifield-transverse.py")).load_module()
C,B,L,M=T.C,T.B,T.L,T.M

class Local(T.Ring):
    def __init__(self,mom,pol,ext,probe):
        super().__init__(mom,pol,ext,"local",probe)
        self.E=B.Engine(len(mom),0)
        self.pole=self.hatfin=0j
    def evaluate(self,terms,legs,lines,assign,ext,res):
        cs=self.colour(terms,lines,assign,ext)
        if cs is None:return
        ck=cs[1]
        if ck not in self.colors:self.colors[ck]=C.weights(ck,4)[self.num]
        w=self.colors[ck]
        if not w:return
        project=self.projected(terms,assign)
        ee=[("Xd" if f=="Vd" else "X" if f=="V" else f,j,c) for f,j,c in ext]
        temp=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,project,legs,lines,assign,ee,temp)
        for key,vals in temp.get(ck,{}).items():
            assert key==self.E.zero_e,key
            for n,z in vals.items():
                if n>1:continue
                if np.ndim(z):z=np.tensordot(z,self.pol[0],axes=(0,0))
                if n==0:self.pole+=w*z
                else:self.hatfin-=2*w*z
        self.sites+=1

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--slot",type=int,default=1,choices=(1,2,3))
    p.add_argument("--probe",type=int,default=0,choices=(0,1,2))
    args=p.parse_args()
    m=T.MOM[args.slot]
    pp=T.POL.copy()
    pp[args.slot]=-(m@m)*T.POL[args.slot]+m*(m@T.POL[args.slot])
    active=[0,args.slot]+[j for j in range(1,4) if j!=args.slot]
    p0=f0=sites=0
    for fam,src,seq,ext in C.census(4):
        if fam!="vector-antifield":continue
        ext=[(f,j,C.SYMBOLS[j]) for (f,_,_),j in zip(ext,active)]
        ring=Local(T.MOM,pp,ext,args.probe)
        ring.run(src,seq,ext,order=4)
        p0+=ring.pole
        f0+=ring.hatfin
        sites+=ring.sites
        if ring.sites:
            print([x.name for x in seq],ring.sites,L.num(ring.pole),L.num(ring.hatfin),flush=True)
    result={"slot":args.slot,"probe":args.probe,"wick_assignments":sites,
            "pole":str(L.num(p0)),"explicit_hat_finite":str(L.num(f0))}
    b=d/"out"/f"bb-g4-transverse-anti-{args.slot}-{args.probe}.json"
    if b.exists():assert S.sympify(json.loads(b.read_text())["pole"])==L.num(p0)
    b.with_suffix(".hats.json").write_text(json.dumps(result,indent=1)+"\n")
    print(result,flush=True)
if __name__=="__main__":main()
