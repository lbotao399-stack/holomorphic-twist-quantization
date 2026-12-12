#!/usr/bin/env python3
"""Finite one-loop tensor reduction for two to four distinct massless routes."""
from collections import Counter
from functools import lru_cache
from itertools import product,permutations
from math import prod,comb,factorial
import numpy as np
import sympy as S

LOG=S.Symbol("log_mu2")
MASTER={}

def sq(a,b):
    return sum((u-v)**2 for u,v in zip(a,b))

def scalar_symbol(routes):
    n=len(routes)
    assert n in (3,4)
    # Distances specify the scalar integral up to a permutation.
    words=[tuple(sq(t[i],t[j]) for i in range(n) for j in range(i+1,n)) for t in permutations(routes)]
    key=min(words)
    z=S.Symbol(("triangle_" if n==3 else "box_")+"_".join(map(str,key)))
    MASTER[z]=routes
    return z

@lru_cache(None)
def scalar(routes,powers):
    n=len(routes)
    assert n==len(powers) and n>=2
    assert all(p in (1,2) for p in powers) and powers.count(2)<=1
    if n==2:
        x=sq(*routes)
        if powers==(1,1):return S.Integer(1),2+LOG-S.log(x)
        return -1/S.sympify(x),(-LOG+S.log(x))/x
    if 2 not in powers:return S.Integer(0),scalar_symbol(routes)
    i=powers.index(2)
    y=S.Matrix(n,n,lambda a,b:sq(routes[a],routes[b]))
    u=y.inv()
    beta=sum(u[i,j] for j in range(n))
    if n==3:
        # The ordinary triangle multiplied by 2 eps is finite and drops.
        terms=[(-2*u[i,j]/sq(*[routes[k] for k in range(3) if k!=j]),
                sq(*[routes[k] for k in range(3) if k!=j])) for j in range(3)]
        return sum(c for c,_ in terms),sum(c*(LOG-S.log(s)) for c,s in terms)
    assert n==4
    p0,f0=S.Integer(0),beta*scalar_symbol(routes)
    for j in range(4):
        face=tuple(r for k,r in enumerate(routes) if k!=j)
        y3=S.Matrix(3,3,lambda a,b:sq(face[a],face[b]))
        b3=y3.inv()*S.ones(3,1)
        for k,b in enumerate(b3):
            scale=sq(*[r for l,r in enumerate(face) if l!=k])
            p=-2*u[i,j]*b/scale
            p0+=p
            f0+=p*(LOG-S.log(scale))
    return p0,f0

@lru_cache(None)
def setup(routes):
    n=len(routes)
    d=S.symbols(f"D:{n}")
    P0=S.Matrix(routes[0])
    r=[S.Matrix(v)-P0 for v in routes[1:]]
    U=S.Matrix.hstack(*r)
    inv=(U.T*U).inv()
    proj=U*inv*U.T
    mu=U*inv*S.Matrix([(d[i]-d[0]-v.dot(v))/2 for i,v in enumerate(r,1)])
    return d,P0,mu,S.eye(4)-proj,S.expand(d[0]-mu.dot(mu))

def angular(routes,terms,linear,dot):
    """Average products of linear polynomials plus transverse linear forms."""
    d,_,_,_,norm=setup(routes)
    dim=5-len(routes)  # d - rank at epsilon=0
    @lru_cache(None)
    def wick(indices):
        if not indices:return S.Integer(1)
        i,*rest=indices
        return sum(dot[i,j]*wick(tuple(rest[:k]+rest[k+1:])) for k,j in enumerate(rest))
    levels={}
    for rank,z in terms:
        for n in product(*(range(r+1) for r in rank)):
            m=sum(n)
            if m%2:continue
            indices=tuple(i for i,k in enumerate(n) for _ in range(k))
            a=wick(indices)/prod(range(dim,dim+m,2))
            if not a:continue
            poly=z*a*prod(comb(r,k)*v**(r-k) for r,k,v in zip(rank,n,linear))
            levels[m]=levels.get(m,0)+poly
    return [S.Poly(sum(c*norm**(m//2)*g(m) for m,c in levels.items()),*d)
            for g in (lambda m:1,lambda m:2*sum(S.Rational(1,j) for j in range(dim,dim+m,2)))]

@lru_cache(None)
def finish(routes,powers):
    live=tuple(i for i,p in enumerate(powers) if p>0)
    if len(live)<2:return S.Integer(0),S.Integer(0)
    if len(live)==len(routes):return scalar(routes,powers)
    missing=tuple(i for i,p in enumerate(powers) if p<0)
    kept=tuple(routes[i] for i in live)
    kept_powers=tuple(powers[i] for i in live)
    if not missing:return scalar(kept,kept_powers)
    d,P0,mu,T,_=setup(kept)
    r=S.Matrix.hstack(*(S.Matrix(routes[j])-P0 for j in missing))
    lin=[d[0]+col.dot(col)+2*mu.dot(col) for col in (r[:,k] for k in range(r.cols))]
    dot=4*r.T*T*r  # missing full inverse norm is linear in the residual loop vector
    pol=angular(kept,[(tuple(-powers[j] for j in missing),S.Integer(1))],lin,dot)
    return reduce_polys(kept,kept_powers,pol)

def reduce_polys(routes,powers,polys):
    p0,f0=0,0
    for e,poly in enumerate(polys):
        for m,c in poly.terms():
            if not c:continue
            new=tuple(p-j for p,j in zip(powers,m))
            p,f=finish(routes,new)
            if e==0:
                p0+=c*p
                f0+=c*f
            else:
                f0+=c*p
    return p0,f0

def reduce(routes,terms):
    count=Counter(routes)
    kept=tuple(count)
    if len(kept)<2:return S.Integer(0),S.Integer(0)
    d,P0,mu,T,_=setup(kept)
    pol=angular(kept,[(e,S.sympify(c)) for e,c in terms],mu-P0,T)
    a,b=reduce_polys(kept,tuple(count.values()),pol)
    return S.expand(a),S.expand(b)

def integrate_direct(routes,terms,n=38):
    """Pinched-free Cartesian tensor check for convergent original integrals."""
    counted=Counter(routes)
    R=np.array(list(counted),float)
    a=np.array(list(counted.values()))
    N=len(a); total=int(a.sum())
    t,w=np.polynomial.legendre.leggauss(n)
    coords=np.meshgrid(*([(t+1)/2]*(N-1)),indexing="ij")
    wgrid=np.prod(np.meshgrid(*([w/2]*(N-1)),indexing="ij"),axis=0)
    seq=[np.ones_like(wgrid)]
    for c in coords:seq.append(seq[-1]*c)
    norm=sum(seq)
    measure=prod(u**(N-2-j) for j,u in enumerate(coords))/norm**N*wgrid
    acc=0j
    for order in permutations(range(N)):
        r=R[list(order)]
        X=np.asarray(seq)/norm
        shift=-np.tensordot(r.T,X,axes=(1,0))
        F=sum(np.dot(r[i]-r[j],r[i]-r[j])*X[i]*X[j] for i in range(N) for j in range(i+1,N))
        weight=measure*prod(X[j]**(a[i]-1)/factorial(int(a[i]-1)) for j,i in enumerate(order))
        for ex,z in terms:
            for ev in product(*(range(0,k+1,2) for k in ex)):
                j=sum(ev)//2
                expo=total-2-j
                assert expo>0
                c=complex(S.sympify(z))*prod(comb(k,i)*int(S.factorial2(i-1)) for k,i in zip(ex,ev))*factorial(expo-1)/2**j
                num=prod(x**(k-i) for x,k,i in zip(shift,ex,ev))
                acc+=np.sum(weight*c*num/F**expo)
    return acc

def test():
    for a,b,c in (((1,0,0,0),(0,2,0,0),(0,0,3,0)),
                  ((1,2,0,1),(-1,1,2,0),(0,1,-1,2))):
        Z=(0,0,0,0)
        for routes,terms in [((Z,a,b,c),[((1,1,0,0),"1")]),
                             ((Z,a,b,c,Z),[((1,1,0,0),"1"),((0,0,2,0),"1-i".replace("i","I"))]),
                             ((Z,a,b,c),[((0,2,1,0),"1")])]:
            p,f=reduce(routes,terms)
            assert p==0,(routes,terms,p,f)
            vals={k:integrate_direct(MASTER[k],[((0,0,0,0),"1")]) for k in f.free_symbols if k in MASTER}
            analytic=complex(f.xreplace(vals).subs(LOG,0))
            direct=integrate_direct(routes,terms)
            assert abs(analytic-direct)<3e-8,(routes,p,f,analytic,direct)
            print("routes",routes,"degree",sum(terms[0][0]),"Duffy deviation",abs(analytic-direct),flush=True)
    # A missing inverse propagator is the complete d-dimensional norm.
    # Applying the lower angular map reproduces four-dimensional pole
    # and finite coefficients of the corresponding explicit rational numerator.
    print("All six convergent four-route tensor regressions passed.",flush=True)

if __name__=="__main__":
    test()
