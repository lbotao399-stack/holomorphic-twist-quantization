#!/usr/bin/env python3
"""Exact ordinary Ward integration for an unrestricted nonexceptional external pair."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product
from math import comb,prod
from pathlib import Path
import json
import sympy as S
from sympy.polys.rings import ring
H=Path(__file__).resolve().parent
W=SourceFileLoader("ordinary_minus",str(H/"check-bb-g2-ordinary-minus-antifield-ward.py")).load_module()
F=SourceFileLoader("generic_scalar_reduction",str(H/"bmhv-routed-finite-masters.py")).load_module()
b,c=S.symbols("b c",real=True)
u=S.symbols("u:4")
v=S.symbols("v:4")
orb=S.symbols("X Y N")
R,*gr=ring(u+v+(b,c)+orb,S.QQ.algebraic_field(S.I))
ur,vr,br,cr,xx,yy,nn=gr[:4],gr[4:8],*gr[8:]
T=[[int(i==j)-ur[i]*ur[j]-vr[i]*vr[j] for j in range(4)] for i in range(4)]
h=[ur[i]*xx+vr[i]*yy for i in range(4)]
mom2=[br*a+cr*d for a,d in zip(ur,vr)]
zero=(0,)*4

@lru_cache(None)
def wick(ix):
    if not ix:return R.one
    i,*j=ix
    return sum(T[i][s]*wick(tuple(j[:k]+j[k+1:])) for k,s in enumerate(j))

@lru_cache(None)
def orbit(ix):
    z=R.zero
    for e in product(*(range(n+1) for n in ix)):
        m=sum(e)
        if m%2:continue
        jf=tuple(i for i,k in enumerate(e) for _ in range(k))
        z+=wick(jf)*nn**(m//2)*prod(comb(a,k)*w**(a-k) for a,k,w in zip(ix,e,h))/prod(range(2,2+m,2))
    return z

def project(z):
    dst=R.zero
    for ix,co in S.Poly(z,*W.Q.variables).terms():
        if co:
            dst+=R.domain.from_sympy(co)*orbit(ix[:4])*prod(a**j for a,j in zip(ur+mom2,ix[4:]))
    slices=defaultdict(lambda:R.zero)
    for ix,co in dst.items():
        slices[ix[-3:]][ix[:-3]+(0,)*3]=co
    return dict(slices)

F.scalar_symbol=lambda routes:S.Symbol("Triangle")
F.sq=lambda u,v:S.expand(sum((j-k)**2 for j,k in zip(u,v)))
scales=(1,b*b+c*c,S.expand((1+b)**2+c*c))
logs=(S.Symbol("log_q_squared"),S.Symbol("log_transfer_squared"))
lt={S.log(k):l for k,l in zip(scales[1:],logs)}
masters=(S.Symbol("Triangle"),F.LOG,*logs)
# Factor coefficients in a rational function field at every polynomial
# operation. Expanding them as expressions first can obscure cancellations.
field=S.QQ.frac_field(b,c)
setup0=F.setup
@lru_cache(None)
def setup(routes):
    d,z,mu,T,norm=setup0(routes)
    return d,z,mu.applyfunc(S.cancel),T.applyfunc(S.cancel),S.cancel(norm)
F.setup=setup

def angular(routes,terms,linear,dot):
    d,_,_,_,norm=setup(routes)
    dim=5-len(routes)
    terms=tuple(terms)
    make=lambda x:S.Poly(S.cancel(x),*d,domain=field)
    zz,one=make(0),make(1)
    power=[tuple(make(v)**j for j in range(1+max(r[i] for r,_ in terms)))
           for i,v in enumerate(linear)]
    @lru_cache(None)
    def moment(ix):
        if not ix:return S.Integer(1)
        i,*rest=ix
        return sum(dot[i,j]*moment(tuple(rest[:k]+rest[k+1:])) for k,j in enumerate(rest))
    levels={}
    for rank,z in terms:
        for n in product(*(range(r+1) for r in rank)):
            m=sum(n)
            if m%2:continue
            indices=tuple(i for i,k in enumerate(n) for _ in range(k))
            t=moment(indices)
            if not t:continue
            a=t/prod(range(dim,dim+m,2))
            coeff=z*a*prod(comb(r,k) for r,k in zip(rank,n))
            pol=prod((power[i][r-k] for i,(r,k) in enumerate(zip(rank,n)) if r!=k),start=one)
            levels[m]=levels.get(m,zz)+pol.mul_ground(S.cancel(coeff))
    radial=make(norm)
    return [sum(((radial**(m//2)*a).mul_ground(f(m)) for m,a in levels.items()),zz)
            for f in (lambda m:1,lambda m:2*sum(S.Rational(1,j) for j in range(dim,dim+m,2)))]
F.angular=angular
@lru_cache(None)
def pairs(p,f):
    f=f.xreplace(lt)
    poly=S.Poly(f,*masters,domain=field)
    assert poly.total_degree()<=1
    return (field.from_sympy(S.cancel(p)),field.from_sympy(poly.coeff_monomial(1)),
            *[field.from_sympy(poly.coeff_monomial(m)) for m in masters])
def reduce_polys(routes,powers,polys):
    vals=[field.zero]*6
    for n,poly in enumerate(polys):
        for ex,co in poly.rep.to_dict().items():
            exponents=tuple(a-k for a,k in zip(powers,ex))
            p,f=F.finish(routes,exponents)
            coefficients=pairs(S.sympify(p),S.sympify(f))
            if n==0:
                vals=[z+co*w for z,w in zip(vals,coefficients)]
            else:
                vals[1]+=co*coefficients[0]
    return field.to_sympy(vals[0]),field.to_sympy(vals[1])+sum(field.to_sympy(k)*m for k,m in zip(vals[2:],masters))
F.reduce_polys=reduce_polys
unit=(1,0,0,0); qp=(b,c,0,0)
x=W.x

@lru_cache(None)
def integral(rt,ex):
    rr=tuple(tuple(j*u+k*v for u,v in zip(unit,qp)) for j,k in rt)
    z=S.Poly(x[0]**ex[0]*x[1]**ex[1]*(x[2]**2+x[3]**2)**ex[2],*x)
    from collections import Counter
    counted=Counter(rr)
    d,p0,mu,T,_=setup(tuple(counted))
    pol=angular(tuple(counted),z.terms(),mu-p0,T)
    p,f=F.reduce_polys(tuple(counted),tuple(counted.values()),pol)
    f=S.expand(f.xreplace(lt),mul=True,power_base=False,power_exp=False,log=False)
    ff=S.Poly(f,*masters)
    assert ff.total_degree()<=1,ff
    return [S.cancel(p),S.cancel(ff.coeff_monomial(1))]+[S.cancel(ff.coeff_monomial(a)) for a in masters]

def proof():
    raw,barred=W.compute(False); loc,local=W.compute(True)
    assert all(n==0 for r in loc.values() for (_,n) in r)
    locsum=[S.expand(sum(z[i] for r in loc.values() for z in r.values())) for i in range(4)]
    assert locsum==[0]*4
    group=defaultdict(lambda:[0]*4)
    assert not any(any(z[:2]) for row in raw.values() for z in row.values())
    for rs in raw.values():
        for rt,ns in rs.items():
            for i in range(4):
                group[rt][i]+=ns[i]
    rules=[sum(z*z for z in u)-1,sum(z*z for z in v)-1,sum(a*d for a,d in zip(u,v))]
    field_i=S.QQ.algebraic_field(S.I).frac_field(b,c)
    gb=S.groebner(rules,*u,*v,order="grevlex",domain=field_i)
    results=[]
    @lru_cache(None)
    def fc(z):return field_i.from_sympy(z)
    for s in (2,3):
        sums=defaultdict(lambda:field_i.zero)
        h1=u[1]-S.I*u[2] if s==2 else S.I*u[0]-u[3]
        h2=v[1]-S.I*v[2] if s==2 else S.I*v[0]-v[3]
        target=8*h1/3+10*(b*h1+c*h2)/3
        for rt,row in sorted(group.items()):
            z=project(S.expand(row[s]))
            print("route",s,rt,len(z),flush=True)
            for ex,coeff in sorted(z.items()):
                val=tuple(map(fc,integral(rt,ex)))
                _,co=gb.reduce(coeff.as_expr())
                terms=S.Poly(co,*u,*v,domain=field_i).rep.to_dict()
                for j,k in terms.items():
                    for a,w in enumerate(val):
                        if w:sums[a,j]+=k*w
        for j,k in S.Poly(target,*u,*v,domain=field_i).rep.to_dict().items():
            sums[1,j]-=k
        assert not any(sums.values()),(s,{k:field_i.to_sympy(v) for k,v in sums.items() if v})
        print("zero exact remainder",s,flush=True)
        results.append({"spin":s,"barred_finite":str(target),
                        "reduced_differences_for_pole_rational_triangle_and_logs":["0"]*6})
    (H/"out/bb-g2-minus-antifield-generic.json").write_text(json.dumps(
        {"barred_attachments":barred,"local_attachments":local,
         "normalised_momenta":["u","b*u+c*v"],"orthonormality_relations":list(map(str,rules)),
         "master_tags":list(map(str,masters)),"results":results},indent=1)+"\n")
    print("Generic exact proof complete.",flush=True)

if __name__=="__main__":
    proof()
