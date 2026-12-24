#!/usr/bin/env python3
"""Direct incoming pure-vector graphs at g^2, and one linear rigid sewing."""
import argparse
from collections import defaultdict
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json
import itertools as it
import numpy as np
import sympy as S

HERE=Path(__file__).resolve().parent
def load(s):
    return SourceFileLoader(s,str(HERE/(s+".py"))).load_module()
W=load("replay-open-derivative-g2-incoming-two-lambda")
P,B,M,L=W.P,W.B,W.M,W.L
EXT=[("V",0,"C"),("V",1,"D")]


class ScaledTaylor(B.Engine):
    uv = W.R.uv_scaled


class Local(B.Ring):
    def __init__(self,mom,pol,colors):
        super().__init__(M.Model,ScaledTaylor(2,3))
        self.mom=np.array(mom)
        self.pol,self.colors=pol,colors
        self.pole,self.hat_finite=0j,0j
    def evaluate(self,terms,legs,lines,assign,ext,results):
        if not any(v for v,_ in assign):
            # No exterior legs away from the source leaves a single route.
            return
        color=self.colour(terms,lines,assign,ext)
        if color is None:return
        weight=P.color(color[1],self.colors)
        if not weight:return
        vals=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,vals)
        for e,row in vals.get(color[1],{}).items():
            mon=np.prod(self.mom.ravel()**np.array(e))
            for n,t in row.items():
                if n>1:continue
                for p in self.pol:t=np.tensordot(t,p,axes=(0,0))
                if n==0:self.pole+=int(weight)*t*mon
                else:self.hat_finite-=2*int(weight)*t*mon


def scalar_projection(src,seq,ext,mom,pol,colors):
    raw=P.Raw(mom,pol,colors)
    raw.run(src,seq,ext,order=2)
    ans=[S.S.Zero,S.S.Zero]
    for rt,row in raw.rows.items():
        terms=[(k,P.number(v)) for k,v in row.items() if v]
        if terms:ans=[S.expand(x+y) for x,y in zip(ans,P.F.reduce(rt,terms))]
    return ans


def coupled_source(vord):
    sv=W.src()
    return B.Vertex(sv.name,[t for t in sv.terms if t.order==vord],0)


def families():
    gg,gv,gh,g4=W.R.R.ORD
    yield "two linear curvatures / two Yang–Mills cubic vertices",coupled_source(0),[gv,gv]
    yield "two linear curvatures / Yang–Mills quartic vertex",coupled_source(0),[g4]
    yield "nonlinear source / Yang–Mills cubic vertex",coupled_source(1),[gv]
    # Include negative controls: the closed-cycle species do not admit
    # both an ordinary ghost or gaugino end and a pure-vector source.
    for seq in ([gg,gg],[gh,gh],[gg,gh],[gh,gg],[gg,gv],[gv,gg],[gh,gv],[gv,gh],[gg],[gh]):
        yield "species control "+ "|".join(v.name for v in seq),coupled_source(2-sum(v.order for v in seq)),seq


def project(mom,pol,labels):
    colors=dict(zip("ABCD",labels))
    total=[S.S.Zero]*3; rows=[]
    for name,src,seq in families():
        values=scalar_projection(src,seq,EXT,mom,pol,colors)
        x=Local(mom,pol,colors)
        x.run(src,seq,EXT,order=2)
        pole=P.number(x.pole)/W.R.ANGULAR_SCALE
        hat=P.number(x.hat_finite)/W.R.ANGULAR_SCALE
        assert values[0]==pole,(name,values,pole)
        values+=[hat]
        if name.startswith("species control"):assert values==[0,0,0]
        if any(values):
            rows.append({"family":name,"pole_barred_hat":list(map(str,values))})
            total=[S.expand(x+y) for x,y in zip(total,values)]
    return total,rows


def rigid_curvature(momentum,pol):
    gam,xi=M.CV.GAMMA,M.CV.XI4
    return sum(((gam[j]*gam[k]-gam[k]*gam[j])*xi
                * (momentum[j]*pol[k]-momentum[k]*pol[j])/4
                for j,k in it.product(range(4),repeat=2)),S.zeros(4,1))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    args=p.parse_args()
    receipt=[]
    vec=(1,0,0,0)
    for n,mom in enumerate((((1,0,2,1),(2,1,0,-1)),((1,0,2,1),(1,-1,1,3)))):
        for s in (2,3):
            lam=np.eye(4,dtype=int)[s]
            v=M.QV_bar_spinor()@lam
            assert any(v)
            labels=(1,2,1,2)
            a,rows=project(mom,(vec,v),labels)
            g=rigid_curvature(mom[0],vec)
            term=S.expand(sum(g[i]*W.projection(mom,(i,s),labels)[1] for i in range(2) if g[i]))
            vals=[S.expand(x+y) for x,y in zip(a,(0,term,0))]
            print(n,s,list(map(str,a)),"plus pair",list(map(str,vals)),flush=True)
            receipt.append({"momenta":mom,"external_gaugino_component":s,"vector_polarization":vec,
                            "colors":labels,"two_vector_families":rows,"two_vector_total":list(map(str,a)),
                            "two_fermion_finite":str(term),"linear_field_sewings_only":list(map(str,vals))})
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":
    main()
