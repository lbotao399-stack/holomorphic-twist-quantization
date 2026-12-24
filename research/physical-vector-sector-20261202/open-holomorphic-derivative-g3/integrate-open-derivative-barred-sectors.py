#!/usr/bin/env python3
"""Endpoint-resolved simplex quadrature for barred one-loop graphs."""
import argparse
from collections import Counter
import itertools
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
import sympy as S
from importlib.machinery import SourceFileLoader
T=SourceFileLoader("triangle",str(Path(__file__).with_name(
    "integrate-open-derivative-barred-triangle-probe.py"))).load_module()

def moments(terms,m):
    out={}
    for ex,val in terms:
        val=S.sympify(val)
        for k in itertools.product(*(range(0,e+1,2) for e in ex)):
            r=2+sum(k)//2-m
            power=tuple(e-b for e,b in zip(ex,k))
            c=val*T.X.angular(k,m)*math.prod(math.comb(e,b) for e,b in zip(ex,k))
            p=out.setdefault(r,{})
            p[power]=p.get(power,0)+c
    return {r:{p:c for p,c in pol.items() if c} for r,pol in out.items()}

def polynomial(poly,mu):
    return sum(complex(v)*math.prod(x**a for x,a in zip(mu,p) if a)
               for p,v in poly.items())

def exact_pole(routes,families):
    m=len(routes)
    if not any(r>=0 and poly for r,poly in families.items()):
        return S.Integer(0)
    counts=Counter(routes)
    routes=tuple(counts)
    x=S.symbols(f"x0:{len(routes)}")
    p=list(zip(*routes))
    q=[sum(a*b for a,b in zip(row,x)) for row in p]
    delta=sum(x[i]*x[k]*sum((a-b)**2 for a,b in zip(routes[i],routes[k]))
              for i,k in itertools.combinations(range(len(routes)),2))
    poly=0
    for r,f in families.items():
        if r>=0 and f:
            poly+=(-delta)**r/S.factorial(r)*sum(c*math.prod((-v)**a for v,a in zip(q,pow))
                                               for pow,c in f.items())
    alphas=tuple(counts.values())
    return S.simplify(sum(v*S.factorial(m-1)*math.prod(S.binomial(e+a-1,a-1)*math.factorial(e)
                          for e,a in zip(ex,alphas))/S.factorial(sum(ex)+m-1)
                          for ex,v in S.Poly(poly,*x).terms()))

def translate(poly,point):
    result={}
    for powers,c in poly.items():
        for ex in itertools.product(*(range(k+1) for k in powers)):
            d=math.prod(math.comb(k,a)*x**(k-a) for k,a,x in zip(powers,ex,point))
            r=result.setdefault(sum(ex),{})
            r[ex]=r.get(ex,0)+c*d
    return {k:{e:c for e,c in p.items() if c} for k,p in result.items() if any(p.values())}

def integrate(routes,families,n,mu2):
    m=len(routes)
    counts=Counter(routes)
    routes=tuple(counts)
    l=len(routes)
    assert l>1, "all routes coincident: scaleless"
    alpha=tuple(counts.values())
    s={(h,k):sum((int(a)-int(b))**2 for a,b in zip(routes[h],routes[k]))
       for h,k in itertools.permutations(range(l),2)}
    z,w=roots_legendre(n); z=(z+1)/2; w=w/2
    zs=np.meshgrid(*([z]*(l-1)),indexing="ij",sparse=True)
    weights=math.prod(np.meshgrid(*([w]*(l-1)),indexing="ij",sparse=True))
    t=zs[0]**4
    jac=4*zs[0]**3*math.factorial(m-1)/math.prod(math.factorial(a-1) for a in alpha)
    total={}
    weighted_pole=0j
    for h,k in itertools.permutations(range(l),2):
        u=dict(zip((i for i in range(l) if i not in (h,k)),zs[1:]))
        u[k]=1
        b=1+t*sum(u.values())
        a=sum(s[h,i]*u[i] for i in u)+t*sum(s[i,l]*u[i]*u[l] for i,l in itertools.combinations(u,2))
        displacement=[sum((v[h]-v[i])*u[i] for i in u) for v in zip(*routes)]
        beta=math.prod(u[i]**(alpha[i]-1) for i in u)
        for r,f in families.items():
            if not f:
                continue
            blocks=translate(f,tuple(-p for p in routes[h]))
            e=m-alpha[h]-1+r
            if any(e+deg<0 for deg in blocks):
                raise ArithmeticError(("nonintegrable individual radial block",h,k,r,blocks))
            base=jac*beta*b**(-m-2*r)*a**r*sum(
                t**(e+d)*b**(-d)*polynomial(p,displacement) for d,p in blocks.items())
            if r>=0:
                pole=(-1)**r/math.factorial(r)*base
                weighted_pole+=np.sum(weights*pole)
                val=pole*(sum(1/u for u in range(1,r+1))+np.log(mu2)+2*np.log(b)-np.log(t)-np.log(a))
            else:
                val=math.factorial(-r-1)*base
            total[r]=total.get(r,0j)+np.sum(weights*val)
    return weighted_pole,total

def duffy(routes,families,n,mu2):
    """Independent check: stick breaking, with no largest-coordinate partition."""
    m=len(routes)
    counts=Counter(routes)
    routes=tuple(counts)
    l=len(routes)
    z,w=roots_legendre(n); z=(z+1)/2; w=w/2
    d=z*z+(1-z)*(1-z)
    w=w*2*z*(1-z)/d**2
    z=z*z/d
    zs=np.meshgrid(*([z]*(l-1)),indexing="ij",sparse=True)
    weights=math.prod(np.meshgrid(*([w]*(l-1)),indexing="ij",sparse=True))
    x=[]
    remaining=1
    jac=math.factorial(m-1)/math.prod(math.factorial(a-1) for a in counts.values())
    for u in zs:
        jac*=remaining
        x.append(remaining*u)
        remaining=remaining*(1-u)
    x.append(remaining)
    jac=jac*math.prod(u**(a-1) for u,a in zip(x,counts.values()))
    delta=sum(x[i]*x[k]*sum((v-w)**2 for v,w in zip(routes[i],routes[k]))
              for i,k in itertools.combinations(range(l),2))
    near=np.argmax(np.stack(np.broadcast_arrays(*x)),axis=0)
    total={}
    for r,f in families.items():
        if not f:
            continue
        num=0
        for h,p in enumerate(routes):
            # Evaluate about the closest corner so zeros of a repeated
            # denominator's numerator are not lost to floating cancellation.
            shift=[sum(x[i]*(v[h]-v[i]) for i in range(l) if i!=h) for v in zip(*routes)]
            num=num+np.where(near==h,sum(polynomial(a,shift) for a in translate(f,tuple(-v for v in p)).values()),0)
        rad=(((-delta)**r/math.factorial(r))*(sum(1/u for u in range(1,r+1))+np.log(mu2/delta))
              if r>=0 else math.factorial(-r-1)*delta**r)
        total[r]=np.sum(weights*jac*rad*num)
    return total

def main():
    p=argparse.ArgumentParser()
    p.add_argument("tables",type=Path,nargs="+")
    p.add_argument("--sample",type=int,choices=(0,1),default=0)
    p.add_argument("--nodes",type=int,nargs="+",default=[20,36])
    args=p.parse_args()
    mom=np.array(T.G.SAMPLES[args.sample])
    for table in args.tables:
        data=json.loads(table.read_text())
        sectors={}
        ps=S.Integer(0)
        skipped=[]
        totals_by_n={}
        for i,(rt,_,_,terms) in enumerate(data):
            routes=tuple(tuple(map(int,p)) for p in np.array(rt)@mom)
            fam=moments(terms,len(routes))
            if len(set(routes))==1:
                skipped.append(i)
                continue
            pole=exact_pole(routes,fam)
            ps+=pole
            for n in args.nodes:
                measured,values=integrate(routes,fam,n,1)
                assert abs(complex(pole)-measured)<1e-5*max(1,abs(measured)),(pole,measured)
                total=totals_by_n.setdefault(n,{})
                for r,v in values.items():
                    total[r]=total.get(r,0j)+v
            _,scale=integrate(routes,fam,args.nodes[-1],2)
            assert abs(sum(scale.values())-sum(values.values())-complex(pole)*math.log(2))<1e-6*max(1,abs(complex(pole)))
        print(table.name,"exact pole",ps,"scaleless rows",skipped,"values",totals_by_n,flush=True)

if __name__=="__main__":
    main()
