#!/usr/bin/env python3
"""Integrate an unexpanded barred triangle sample, including the convergent radial term."""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre
import sympy as S

d=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("bubble_check",d/"check-open-derivative-barred-numerator-probe.py")
X=importlib.util.module_from_spec(spec);spec.loader.exec_module(X)
G,U,A,L,O=X.G,X.U,X.A,X.L,X.O
x,y=S.symbols("x y",positive=True)
loops=S.symbols("loop0:4")

def convert(row,sample):
    routing,_,_,terms=row
    assert len(routing)==3
    routes=[S.Matrix(sample).T*S.Matrix(v) for v in routing]
    a=(x,(1-x)*y,(1-x)*(1-y))
    avg=sum((v*p for p,v in zip(routes,a)),S.zeros(4,1))
    D=S.expand(sum(v*p.dot(p) for p,v in zip(routes,a))-avg.dot(avg))
    numerator=sum(S.sympify(val)*math.prod((l-t)**k for l,t,k in zip(loops,avg,exponent))
                  for exponent,val in terms)
    sectors={-1:0,0:0,1:0}
    for ke,v in S.Poly(numerator,*loops).terms():
        weight=X.angular(ke,3)
        if weight:
            sectors[sum(ke)//2-1]+=weight*v
    coeffs={k:S.expand(v*2*(1-x)) for k,v in sectors.items()}
    pole=S.expand(coeffs[0]-D*coeffs[1])
    pval=sum(c/(a+1)/(b+1) for (a,b),c in S.Poly(pole,x,y).terms())
    return pval,D,coeffs

def eval_triangle(rows,sample,mu2):
    exact=0;error=0;total=0j;total_gl=0j
    z,w=roots_legendre(240);z=(z+1)/2;w=w/2
    scale=z*z+(1-z)*(1-z)
    w=w*2*z*(1-z)/(scale*scale)
    z=z*z/scale
    lower=0j
    for row in rows:
        pval,D,A=convert(row,sample)
        exact+=pval
        den=S.lambdify((x,y),D,"numpy")
        fn={k:S.lambdify((x,y),c,"numpy") for k,c in A.items()}
        def node(xx,yy):
            delta=den(xx,yy)
            t=np.log(mu2/delta)
            return fn[-1](xx,yy)/delta + fn[0](xx,yy)*t - delta*fn[1](xx,yy)*(1+t)
        xx,yy=np.meshgrid(z,z,indexing="ij")
        total_gl += w@node(xx,yy)@w
        lower+=w@(fn[-1](xx,yy)/den(xx,yy))@w
        for part in (np.real,np.imag):
            def outer(xx):
                return quad(lambda yy:part(node(xx,yy)),0,1,epsabs=5e-10,epsrel=5e-10)[0]
            val,err=quad(outer,0,1,epsabs=5e-9,epsrel=5e-9)
            total+=(1 if part is np.real else 1j)*val
            error+=err
    return exact,total,total_gl,lower,error

def main():
    p=argparse.ArgumentParser()
    p.add_argument("table",type=Path)
    a=p.parse_args()
    rows=json.loads(a.table.read_text())
    q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
    l,v1,v2=[A.LEGS[j][k] for j,k in enumerate(("L","V","V"))]
    raw=U.U.read(Path("out/open-relative-vvv/simplex-connection.json"))
    cv=O.unpack_table({k:v for k,v in raw.items() if k.startswith("connection 3g|3g :: ")})
    var=dict(zip(A.LEGS[0]["V"],(l[2],l[3],0,0)))
    sample=G.SAMPLES[0]
    subs=dict(zip(l,map(S.Integer,G.LS.real)))
    for i,p in enumerate((q,p1,p2)):
        subs.update(zip(p,S.Matrix(L.A4)*S.Matrix(sample[i])))
    subs.update(zip(v1,S.Matrix(L.A4)*S.Matrix(sample[1])))
    subs.update(zip(v2,S.Matrix(L.A4)*S.Matrix(tuple(map(int,G.VS.real)))))
    ref=S.nsimplify((-2*U.evaluate(cv,G.COLOR).xreplace(var)).xreplace(subs))
    pval,v,gl,lower,e=eval_triangle(rows,sample,1)
    assert S.simplify(pval-ref)==0,(pval,ref)
    assert abs(v-gl)<3e-8,(v,gl)
    print("Exact ordinary pole",pval)
    print("Finite triangle: adaptive, Gauss-Legendre, r<0 part, reported adaptive error",v,gl,lower,e)
    _,v2,_,_,_=eval_triangle(rows,sample,2)
    assert abs(v2-v-complex(pval)*math.log(2))<2e-8
    print("The computed scale variation is the exact ordinary pole times log 2.")

if __name__=="__main__":
    main()
