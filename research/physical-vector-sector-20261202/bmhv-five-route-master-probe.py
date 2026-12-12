#!/usr/bin/env python3
"""Finite one-loop tensor reduction for two to five distinct massless routes."""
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
    if 2 not in powers and n<5:return S.Integer(0),scalar_symbol(routes)
    y=S.Matrix(n,n,lambda a,b:sq(routes[a],routes[b]))
    u=y.inv()
    beta=u*S.ones(n,1)
    if 2 not in powers:
        assert n==5
        # For d'=6-2eps, the simplex dimensional recurrence gives
        # I_5^(d'-2) = sum_j beta_j I_(4,omit j)^(d'-2)+2eps*B*I_5^d'.
        return S.Integer(0),sum(beta[j]*scalar_symbol(omit(routes,j)) for j in range(5))
    i=powers.index(2)
    p0,f0=S.Integer(0),S.Integer(0)
    if n==4:
        f0=beta[i]*scalar_symbol(routes)
    elif n==5:
        f0=2*beta[i]*scalar(routes,(1,)*5)[1]
    assert n in (3,4,5)
    for j in range(n):
        pp,ff=down(omit(routes,j))
        p0+=u[i,j]*pp
        f0+=u[i,j]*ff
    return p0,f0

def omit(routes,i):
    return tuple(r for j,r in enumerate(routes) if j!=i)

@lru_cache(None)
def down(routes):
    "Unit-power scalar in d-2 through its pole and finite coefficient at d=4-2eps."
    n=len(routes)
    if n==2:
        s=sq(*routes)
        c=-2/S.sympify(s)
        return c,c*(LOG-S.log(s))
    assert n in (3,4)
    y=S.Matrix(n,n,lambda a,b:sq(routes[a],routes[b]))
    beta=y.inv()*S.ones(n,1)
    p,f=0,0
    if n==4:
        f+=sum(beta)*scalar_symbol(routes)
    for j in range(n):
        p0,f0=down(omit(routes,j))
        p+=beta[j]*p0
        f+=beta[j]*f0
    return p,f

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
    terms=tuple(terms)
    make=lambda x:S.Poly(x,*d,domain=S.QQ_I)
    zero=make(0)
    one=make(1)
    power=[tuple(make(v)**j for j in range(1+max(r[i] for r,_ in terms)))
           for i,v in enumerate(linear)]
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
            t=wick(indices)
            if not t:continue
            # For five generic routes the barred complement is zero:
            # the zero Wick forms must be removed before the d-4 factor.
            a=t/prod(range(dim,dim+m,2))
            coeff=z*a*prod(comb(r,k) for r,k in zip(rank,n))
            poly=prod((power[i][r-k] for i,(r,k) in enumerate(zip(rank,n)) if r!=k),start=one)
            levels[m]=levels.get(m,zero)+poly.mul_ground(coeff)
    radial=make(norm)
    return [sum(((radial**(m//2)*c).mul_ground(g(m)) for m,c in levels.items()),zero)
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

@lru_cache(None)
def affine_pinches(kept):
    mat=S.Matrix([[1]*len(kept)]+[list(x) for x in zip(*kept)])
    ker=mat.nullspace()
    if not ker:return ()
    assert len(kept)==5 and len(ker)==1
    c=ker[0]
    assert all(c),("degenerate four-route pinch",kept,c)
    const=sum(x*sq(r,(0,0,0,0)) for x,r in zip(c,kept))
    assert const!=0,(kept,c)
    return tuple(x/const for x in c)

def reduce(routes,terms):
    count=Counter(routes)
    kept=tuple(count)
    if len(kept)<2:return S.Integer(0),S.Integer(0)
    # On affinely dependent pentagons the linear combination of full
    # denominators is a nonzero constant before angular averaging.
    if len(kept)==5:
        coeff=affine_pinches(kept)
        if coeff:
            raw=list(routes)
            out=[S.Integer(0),S.Integer(0)]
            for r,c in zip(kept,coeff):
                i=raw.index(r)
                pp=reduce(tuple(raw[:i]+raw[i+1:]),terms)
                for k,p in enumerate(pp):out[k]+=c*p
            return tuple(S.expand(x) for x in out)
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

def five():
    z=(0,0,0,0)
    routes=(z,(1,0,0,0),(0,2,0,0),(0,0,3,0),(0,0,0,2))
    for rt,pr in [(routes,[((0,0,0,0),"1")]),
                  (routes,[((2,1,0,0),"1")]),
                  (routes+(z,),[((2,0,0,0),"1"),((0,1,1,0),"I")])]:
        p,f=reduce(rt,pr)
        assert p==0,(rt,pr,p,f)
        masters={k:integrate_direct(MASTER[k],[((0,0,0,0),"1")],36)
                 for k in f.free_symbols if k in MASTER}
        eq=complex(f.xreplace(masters).subs(LOG,0))
        numerical=integrate_direct(rt,pr,21)
        assert abs(eq-numerical)<3e-8,(rt,p,f,eq,numerical)
        print("five routes",rt,"powers",pr,"masters",len(masters),"Duffy deviation",abs(eq-numerical),flush=True)

def affine_test():
    """All routings and direct sector integration on a rank-three geometry."""
    e=((1,0,0,0),(0,1,0,0),(0,0,1,0),(1,2,3,0))
    z=(0,0,0,0)
    for order in permutations(e):
        r=(z,)+tuple(tuple(map(sum,zip(*order[:i]))) for i in range(1,5))
        x=affine_pinches(r)
        assert len(x)==5 and all(x)
        assert sum(x)==0 and all(sum(a*b for a,b in zip(x,p))==0 for p in zip(*r))
        assert sum(a*sq(p,z) for a,p in zip(x,r))==1
    print("All 24 affine five-route relations hold in full dimension.",flush=True)
    p=(z,e[0],(1,1,0,0),(1,1,1,0),(2,3,4,0))
    for route,terms in [(p,[(z,'1')]),(p+(z,),[((0,0,0,2),'1')])]:
        pole,fin=reduce(route,terms)
        assert pole==0 and LOG not in fin.free_symbols
        nums={k:integrate_direct(MASTER[k],[(z,'1')],32)
              for k in fin.free_symbols if k in MASTER}
        direct=integrate_direct(route,terms,32)
        error=abs(direct-complex(fin.subs(nums)))
        assert error<3e-8,(pole,fin,error)
        print("Rank-three direct sector integration deviation:",error,flush=True)

if __name__=="__main__":
    test()
    five()
    affine_test()
