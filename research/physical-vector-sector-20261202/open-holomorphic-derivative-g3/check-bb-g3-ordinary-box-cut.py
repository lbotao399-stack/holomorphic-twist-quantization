#!/usr/bin/env python3
"""Exact four-propagator master coefficients in the ordinary g^3 two-vector Ward channel."""
from collections import Counter,defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product
from math import prod, comb
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
root=Path(__file__).resolve().parent
C=SourceFileLoader("bcensus",str(root/"audit-bb-higher-ordinary-color.py")).load_module()
A,B,L,M=C.A,C.B,C.L,C.M
U=A.U
W=C.W

class CutRing(B.Ring):
    def __init__(self,ext,mom,pol,sign):
        super().__init__(M.Model,U.G.Numerator(mom))
        self.ext,self.pol,self.sign=ext,pol,sign
        self.mom=mom
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.count=Counter()
    def evaluate(self,terms,legs,lines,assign,exts,results):
        route=np.zeros((len(terms),3),dtype=int)
        for (v,_),j in assign.items():
            if v: route[v:,j]+=1
        route=tuple(tuple(map(int,r)) for r in route)
        self.count[len(set(route))]+=1
        if len(set(route))!=4: return
        item=self.colour(terms,lines,assign,exts)
        if item is None:return
        kcol=item[1]
        weight=self.sign*C.weights(kcol,3)[0]
        if not weight:return
        out=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,exts,out)
        for (length,key),vals in out.get(kcol,{}).items():
            assert length==len(route)
            if 0 not in vals:continue
            v=vals[0]
            for p in self.pol: v=np.tensordot(v,p,axes=(0,0))
            self.rows[route][key]+=v*weight

@lru_cache(None)
def cut(routes,terms):
    count=Counter(routes)
    distinct=list(count)
    assert len(distinct)==4 and distinct[0]==(0,0,0,0)
    assert sum(count.values()) in (4,5)
    shifted=[S.Matrix(r) for r in distinct[1:]]
    matrix=S.Matrix.hstack(*shifted)
    gram=(matrix.T*matrix)
    assert gram.det()!=0,(routes,gram)
    variables=S.symbols("D:4")
    proj=matrix*gram.inv()*matrix.T
    perpendicular=S.eye(4)-proj
    moment=matrix*gram.inv()*S.Matrix([(variables[i]-variables[0]-r.dot(r))/2 for i,r in enumerate(shifted,1)])
    rad=variables[0]-moment.dot(moment)
    zero=dict.fromkeys(variables,0)
    doubled=next((i for i,k in enumerate(count.values()) if k==2),None)
    angmom=tuple((x.xreplace(zero),x.diff(variables[doubled]) if doubled is not None else 0) for x in moment)
    p0=rad.xreplace(zero)
    assert p0!=0,(routes,rad)
    pr=rad.diff(variables[doubled]).xreplace(zero) if doubled is not None else 0
    @lru_cache(None)
    def wick(indices):
        if not indices:return S.Integer(1)
        i,*tail=indices
        return sum(perpendicular[i,j]*wick(tuple(tail[:k]+tail[k+1:])) for k,j in enumerate(tail))
    top=0
    for powers,coefficient in terms:
        z=S.sympify(coefficient)
        for n in product(*(range(r+1) for r in powers)):
            if sum(n)%2:continue
            ids=tuple(i for i,k in enumerate(n) for _ in range(k))
            j=len(ids)//2
            angular=wick(ids)/prod(range(1,2*j,2))
            if not angular:continue
            v=z*angular*prod(comb(r,k) for r,k in zip(powers,n))
            v0=list(x**(r-k) for (x,_),r,k in zip(angmom,powers,n))
            if doubled is None:
                top+=v*p0**j*prod(v0)
            else:
                # Coefficient of D_doubled in P(D)^(-1/2) times the angular
                # numerator, divided by P(0)^(-1/2). At most one doubled line.
                n0=prod(v0)
                nr=sum((r-k)*xp*x**(r-k-1)*prod(v0[:i]+v0[i+1:])
                       for i,((x,xp),r,k) in enumerate(zip(angmom,powers,n)) if r>k)
                top+=v*(p0**j*nr + (S.Integer(j)-S.Rational(1,2))*p0**(j-1)*pr*n0)
    return S.expand(top)

def regression():
    routes=((0,0,0,0),(1,0,0,0),(0,2,0,0),(0,0,3,0))
    one=(((0,0,0,0),"1"),)
    l2=tuple((tuple(2 if i==j else 0 for i in range(4)),"1") for j in range(4))
    assert cut(routes,one)==1
    assert cut(routes,l2)==0
    assert cut(routes+(routes[0],),l2)==1
    assert cut(routes+((1,0,0,0),),l2)==0

def partners(name,mom,vec,lam):
    p,q,r=mom
    v,w=vec
    rigid=M.QV_bar_spinor()@lam
    ey=np.einsum("m,mab->ab",p,np.array([M.C4@t for t in M.GAM]))@(1j*lam)
    if name=="vector":
        yield mom,(rigid,v,w),1
    elif name in ("source-minus","bulk-minus","bulk-plus"):
        j=0 if name=="bulk-plus" else 1
        yield mom,(v,w),ey[j]
    elif name in ("gluino-pair","vector-antifield","antighost"):
        for mm,uu,ww,sgn in ((np.array((p,q,r)),v,w,1),(np.array((p,r,q)),w,v,-1)):
            m=mm[1]
            if name=="gluino-pair":
                rot=np.zeros(4,complex)
                for j in (0,1):rot[j]=-2j*m@U.jrigid(j).terms[0].tensor@uu
                yield mm,(lam,rot,ww),sgn
            elif name=="vector-antifield":
                yield mm,(lam,-(m@m)*uu,ww),sgn
            else:
                yield mm,(lam,ww),sgn*(-1j*(m@uu))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest",type=Path)
    p.add_argument("--sample",type=int,default=0,choices=(0,1))
    p.add_argument("--spin",type=int,default=0,choices=(0,1))
    args=p.parse_args()
    regression()
    m=np.array((((1,0,2,0),(0,1,0,1),(1,-1,1,0)),
                ((1,2,0,1),(-1,1,2,0),(0,1,-1,2)))[args.sample])
    v=(np.array((1,0,0,1)),np.array((0,1,1,-1)))
    l=np.eye(4,dtype=int)[2+args.spin]
    assert np.linalg.matrix_rank(m)==3
    sums=defaultdict(lambda:defaultdict(lambda:S.Integer(0)))
    route_counts=Counter()
    for name,src,seq,ext in C.census(3):
        for mm,pol,sgn in partners(name,m,v,l):
            r=CutRing(ext,mm,pol,sgn)
            r.run(src,seq,ext,order=3)
            route_counts[name]+=r.count[4]
            for routes,poly in r.rows.items():
                actuals=tuple(tuple(map(int,x)) for x in np.array(routes)@mm)
                canonical,_,_=W.N.canonical(tuple(sorted(set(actuals))))
                master=tuple(sorted(set(canonical)))
                p0=cut(actuals,tuple((k,str(L.num(z))) for k,z in sorted(poly.items()) if z!=0))
                if p0:
                    sums[master][name]+=p0
    print("four-route Wick candidates",dict(route_counts),flush=True)
    data=[]
    for rt,byname in sorted(sums.items()):
        s=S.expand(sum(byname.values()))
        print("box",rt,{k:str(S.expand(x)) for k,x in byname.items()},"sum",s,flush=True)
        data.append([rt,{k:str(S.expand(x)) for k,x in byname.items()},str(s)])
    args.dest.parent.mkdir(parents=True,exist_ok=True)
    args.dest.write_text(json.dumps(data,indent=2)+"\n")
    assert sums
    assert all(row[-1]=="0" for row in data)
if __name__=="__main__":
    main()
