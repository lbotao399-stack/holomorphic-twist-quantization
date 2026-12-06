#!/usr/bin/env python3
"""Exact finite ordinary barred Ward reduction with the pinned repeated routes."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from importlib.machinery import SourceFileLoader
from pathlib import Path
import itertools
import math
import re
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
Q=SourceFileLoader("cut",str(d/"check-open-derivative-triangle-cut.py")).load_module()
U=SourceFileLoader("plus",str(d/"check-open-derivative-additional-antifields.py")).load_module()
V,I=Q.V,Q.I
E=S.Symbol("epsilon")
LOG=S.Symbol("log_mu2")
L2,L5=S.symbols("log_2 log_5")
x=S.Symbol("x")
DS=S.symbols("D0:3")
TRI=S.Symbol("scalar_triangle")
SCALES={2:L2,5:L5}

def logs(s):
    sa,sb=S.Rational(s).as_numer_denom()
    def decomp(n):
        return sum(i*SCALES.get(p,S.log(p)) for p,i in S.factorint(int(n)).items())
    return decomp(sa)-decomp(sb)

def sq(a,b):
    return sum((u-v)**2 for u,v in zip(a,b))

@lru_cache(None)
def gamma_part(n,c):
    if n>=1:
        return math.prod(k+c*E for k in range(1,n))
    return 1/math.prod(k+c*E for k in range(n,1))

@lru_cache(None)
def beta_part(a,b,j,h):
    r=2+j-a-b
    p=gamma_part(-r,1)*gamma_part(b+r+h,-1)*gamma_part(a+r,-1)/gamma_part(a+b+2*r+h,-2)
    p=S.cancel(p*E)
    assert S.denom(p).subs(E,0)!=0,(a,b,j,h,p)
    return p.subs(E,0),S.diff(p,E).subs(E,0)

def bubble(a,b,P0,P1,terms):
    den=math.factorial(a-1)*math.factorial(b-1)
    ss=sq(P0,P1)
    assert ss!=0
    avg=[-((1-x)*v+x*w) for v,w in zip(P0,P1)]
    pole=0
    finite=0
    for ex,val in terms:
        val=S.sympify(val)
        for k in itertools.product(*(range(0,e+1,2) for e in ex)):
            j=sum(k)//2
            r=2+j-a-b
            c=val*S.sympify(ss)**r
            c*=S.Rational(math.prod(math.comb(e,u)*int(S.factorial2(u-1)) for e,u in zip(ex,k)),2**j*den)
            if not c:continue
            moment=S.Poly(math.prod(t**(e-u) for t,e,u in zip(avg,ex,k)),x)
            for (h,),m in moment.terms():
                bp,bf=beta_part(a,b,j,h)
                pole+=c*m*bp
                finite+=c*m*bf
    return S.expand(pole),S.expand(finite+pole*(LOG-logs(ss)))

def bubble_scalar(a,b,P0,P1,P2,N):
    """Bubble numerator (ell+P2)^(2N) with the full d-dimensional norm."""
    bp0,bf0=0,0
    ss=sq(P0,P1)
    Z=[z-(1-x)*u-x*v for u,v,z in zip(P0,P1,P2)]
    z2=sum(z*z for z in Z)
    den=math.factorial(a-1)*math.factorial(b-1)
    for h in range(N//2+1):
        for u in range(N-2*h+1):
            v=N-u-2*h
            j=u+h
            r=2+j-a-b
            multin=math.factorial(N)//(math.factorial(u)*math.factorial(2*h)*math.factorial(v))
            const=multin*2**h*S.factorial2(2*h-1)*S.sympify(ss)**r/den
            dim=S.sympify(math.prod(2+h+k-E for k in range(u)))
            w0,w1=const*dim.subs(E,0),const*S.diff(dim,E).subs(E,0) if u else 0
            for (g,),c in S.Poly(z2**(v+h),x).terms():
                p,f=beta_part(a,b,j,g)
                bp0+=c*w0*p
                bf0+=c*(w0*f+w1*p)
    return S.expand(bp0),S.expand(bf0+bp0*(LOG-logs(ss)))

def three_poly(routes,terms):
    count=Counter(routes)
    unique=list(count)
    assert len(unique)==3 and unique[0]==(0,0,0,0)
    a,b=(S.Matrix(p) for p in unique[1:])
    basis=a.row_join(b)
    inv=(basis.T*basis).applyfunc(S.expand).inv().applyfunc(S.cancel)
    projector=(S.eye(4)-basis*inv*basis.T).applyfunc(S.cancel)
    mu=(basis*inv*S.Matrix([(DS[1]-DS[0]-a.dot(a))/2,(DS[2]-DS[0]-b.dot(b))/2])).applyfunc(S.cancel)
    norm=S.expand(DS[0]-mu.dot(mu))
    @lru_cache(None)
    def wick(indices):
        if not indices:
            return S.Integer(1)
        v,*r=indices
        return sum(projector[v,w]*wick(tuple(r[:j]+r[j+1:])) for j,w in enumerate(r))
    levels=defaultdict(lambda:S.Integer(0))
    for powers,z in terms:
        for n in itertools.product(*(range(k+1) for k in powers)):
            k=sum(n)
            if k%2:continue
            ids=tuple(j for j,u in enumerate(n) for _ in range(u))
            angular=wick(ids)/math.prod(range(2,2+k,2))
            if angular:
                levels[k//2]+=S.sympify(z)*angular*math.prod(S.binomial(p,m)*v**(p-m) for p,m,v in zip(powers,n,mu))
    polys=[S.Poly(sum(v*norm**k*f(k) for k,v in levels.items()),*DS)
           for f in (lambda z:1,S.harmonic)]
    return polys,tuple(count.values()),unique

def reduce_row(routes,terms):
    count=Counter(routes)
    if len(count)==1:
        return 0,0
    if len(count)==2:
        (P0,a),(P1,b)=count.items()
        return bubble(a,b,P0,P1,terms)
    assert len(count)==3
    polys,alpha,unique=three_poly(routes,terms)
    poles=0
    vals=0
    for eps,poly in enumerate(polys):
        for ex,c in poly.terms():
            if not c:continue
            powers=tuple(a-r for a,r in zip(alpha,ex))
            live=[i for i,a in enumerate(powers) if a>0]
            if len(live)<=1:continue
            if len(live)==3:
                if powers==(1,1,1):
                    pole,f=0,TRI
                else:
                    assert sorted(powers)==[1,1,2],powers
                    i=powers.index(2)
                    j,k=[j for j in range(3) if j!=i]
                    X,Y,Z=[sq(unique[a],unique[b]) for a,b in ((i,j),(i,k),(j,k))]
                    pole=-1/S.sympify(X*Y)
                    f=pole*(LOG+logs(Z)-logs(X)-logs(Y))
            else:
                i,j=live
                k=next(k for k in range(3) if k not in live)
                pole,f=bubble_scalar(powers[i],powers[j],unique[i],unique[j],unique[k],-powers[k])
            if eps:
                vals+=c*pole
            else:
                vals+=c*f
                poles+=c*pole
    return S.expand(poles),S.expand(vals)

def arrange(rt,mom):
    return tuple(tuple(map(int,x)) for x in np.array(rt)@mom)

def source_terms(k,s):
    for part,tab in Q.A.numerator_shards(d/"out/open-relative-active-shape",s,k):
        sign=-1 if part in ("rigid","gauge") else 1
        for rt,_,_,terms in tab:
            yield part,sign,arrange(rt,k),terms
    for mode,j,name,src,seq in U.work():
        if mode!="rigid_plus":
            continue
        ring=U.G.Ring(U.ext,k,"other-antifield")
        ring.phase=1j*sum(k[0,n]*(U.M.C4@U.M.GAM[n])[j,2] for n in range(4))
        ring.run(src,seq,U.ext,order=3)
        for rt,graphs in ring.data.items():
            for _,coeffs in graphs.items():
                terms=[(k,str(U.G.L.num(v))) for k,v in sorted(coeffs.items()) if abs(v)>1e-12]
                if terms:
                    yield mode,1,arrange(rt,k),terms

def bulk_terms(k):
    q,p1,p2=k
    mom=np.array((-q-p1,q,p1))
    for which in ("Euler","rigid"):
        ext=[(x,j,"ABC"[j]) for j,x in enumerate(("L" if which=="Euler" else "Vd","L","V"))]
        first=np.array((0,1,0,0)) if which=="Euler" else V.F.MD.f_part()[0].tensor@(-mom[0])
        pols=[first,np.array((0,0,1,0)),p1]
        qh,ph,b,v=map(V.L.A4.__matmul__,(q,p1,p2,np.array((1,0,0,1))))
        Qc=V.L.num((qh[0]+ph[0]-b[0])*(b[1]*v[0]-b[0]*v[1])/2)
        sewing=Qc*S.I if which=="Euler" else -Qc*S.I
        for fam,variants,weight in V.configs(which):
            for src,seq in variants:
                ring=V.BulkRing(mom,pols)
                ring.run(src,seq,ext,order=sum(v.order for v in seq))
                for rt,poly in ring.rows.items():
                    terms=[(j,str(V.L.num(v))) for j,v in poly.items() if abs(v)>1e-12]
                    if terms:
                        yield which+"-"+fam,sewing*weight,arrange(rt,mom),terms

def regression():
    # Two live denominators and full D_2 in the numerator. Treating
    # D_2 as a barred norm would remove a genuine finite rational.
    Z=(0,0,0,0)
    u=(1,0,0,0)
    v=(0,2,0,0)
    p,f=bubble_scalar(1,1,u,v,Z,1)
    assert p==0 and f==0
    # A parallel mixed Cartesian tensor and a transverse Cartesian
    # quartic tensor exercise both parts of the reduction independently.
    for rt,mon in (((Z,u,v),(1,1,0,0)),((Z,u,v),(0,0,4,0)),((Z,u,v,v),(0,0,4,0))):
        terms=[(mon,"1")]
        p,r=reduce_row(rt,terms)
        fam=I.moments(terms,len(rt))
        assert p==I.exact_pole(rt,fam)
        t=I.integrate((Z,u,v),I.moments([((0,0,0,0),"1")],3),36,1)[1][-1]
        val=complex(r.xreplace({TRI:t,LOG:0,L2:S.log(2),L5:S.log(5)}))
        assert abs(val-sum(I.integrate(rt,fam,36,1)[1].values()))<5e-9
    print("d-dimensional missing-denominator norm regression passes",flush=True)

def prior_quadrature(s,bubbles):
    def read(file,prefix):
        lines=(d/file).read_text().splitlines()
        line=next(line for line in lines if line.startswith(f"{s} {prefix}"))
        return complex(re.search(r"\([^()]*j\)",line).group())
    higher=read("open-derivative-active-shape-validation.txt","[")
    cubic_and_quadratic=read("open-derivative-graded-bulk-sewing-validation.txt","tree")
    plus=read("open-derivative-additional-antifields-validation.txt","labels")
    # The recorded stitched value includes +6i in the raw cubic
    # Euler amplitudes; the sewing factor on this ray is -2i(s+1).
    eigen=12*(s+1)
    sample=bubbles.subs({LOG:0,L2:S.log(2),L5:S.log(5)})
    return higher+cubic_and_quadratic+plus-eigen+complex(sample)

def run():
    regression()
    for s in (-1,0,1,2):
        k=np.array(((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
        ts=0
        tp=0
        for name,w,rt,terms in itertools.chain(source_terms(k,s),bulk_terms(k)):
            p,v=reduce_row(rt,terms)
            assert S.expand(p-I.exact_pole(rt,I.moments(terms,len(rt))))==0,(s,name,rt,p)
            tp+=w*p
            ts+=w*v
        ts=S.expand(ts)
        assert ts.coeff(TRI)==0,ts
        sub,_=Q.A.P.substitutions(k.tolist())
        (c,e,b,_),scales=Q.A.C.bubbles(k.tolist(),sub)
        two=S.expand(c*(LOG-logs(scales[0]))+e*(LOG-logs(scales[1]))+b)
        # Independent exact classical tree packet from the graded sewing.
        tv=4*s+2-4*S.I
        td=-2*s+4*S.I
        bulk=3*tv*(2+LOG-logs(scales[0]))+3*td*(1+LOG-logs(scales[0]))
        assert S.expand(tp+c+e+3*(tv+td))==0
        tot=S.expand(ts+two+bulk)
        assert not any(tot.has(a) for a in (LOG,L2,L5,TRI)),tot
        assert tot==-S.Rational(83+28*s,16)-153*S.I/32,(s,tot)
        difference=abs(complex(tot)-prior_quadrature(s,two))
        assert difference<2e-8
        print(s,"difference from independent prior quadrature",difference,flush=True)
        print(s,"barred higher and sewn cubic rational/log",ts,flush=True)
        print(s,"ordinary barred source plus ordinary barred cubic and full quadratic bulk",tot,flush=True)

if __name__=="__main__":
    run()
