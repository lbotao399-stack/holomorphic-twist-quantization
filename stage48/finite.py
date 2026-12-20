"""Wilson traces by torsion summation, Bethe vacua and a binomial filter, all exact."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, gcd
import sympy as sp

@lru_cache(None)
def cyclotomic(n):
    return tuple(reversed([int(v) for v in sp.cyclotomic_poly(n,polys=True).all_coeffs()]))

def as_integer(n,poly):
    # The coefficient of X^j multiplies exp(2 pi i j/n).  Reduce by Phi_n.
    a=[0]*n
    for j,c in poly.items():
        a[j%n]+=c
    b=cyclotomic(n)
    for j in range(n-1,len(b)-2,-1):
        if not a[j]:continue
        t=a[j]
        for i,coefficient in enumerate(b):
            a[j+1-len(b)+i]-=t*coefficient
    assert not any(a[1:]),(n,poly,a)
    return a[0]

def phase(n,turns):
    q=n*turns
    assert isinstance(q,Fraction) and q.denominator==1
    return q.numerator%n

def ckw(k,p,u):
    m=p*u
    assert m.denominator==1
    # q and -q, two pairs. Strip the common e^(-pi i p/3).
    # Equation (4.50) contributes two dilogarithm and logarithm differences.
    dilog=-(u*u-u+Fraction(1,6))/2
    log=u*(u-Fraction(1,2))
    ratio=Fraction(1,2)-u
    matter=2*p*(dilog+log)+2*m*ratio+Fraction(p,6)
    intercept=Fraction(k+2,2)*(m*u+m)
    return matter+intercept

def link(k,p,u):
    return Fraction(k,2)*p*u*u if k%2==0 else Fraction(0)

def ungrouped(k,p,g,method):
    a=abs(k)
    N=2*a
    # Keep the base and fibre eigenvalues separated. No binomial coefficients.
    rows=[]
    for j in range(a):
        u=Fraction(j,a)
        sector=defaultdict(int)
        if method=="Bethe":
            for r in range(a):
                v=Fraction(1,2)+Fraction(r,a)
                # Gauge and chiral parts of F before combining levels.
                cs=-p*(Fraction(k+2,2)*u*u+k*u*v)
                pair=p*(u*u-Fraction(1,6))
                sector[phase(N,cs+pair+Fraction(p,6))]+=(-k*k)**(g-1)
        else:
            if (p*j)%a: continue
            exponent=link(k,p,u)
            assert (exponent-ckw(k,p,u)).denominator==1
            sector[phase(N,exponent)]=a**(2*g-1)
        for _ in range(g-1):
            out=defaultdict(int)
            for pos,c in sector.items():
                out[pos]+=2*c
                out[(pos+2*j)%N]-=c
                out[(pos-2*j)%N]-=c
            sector=out
        rows.append((j,sector))
    result=[]
    for ell in range(-1,a+1):
        polynomial=defaultdict(int)
        for j,sector in rows:
            for pos,c in sector.items():
                polynomial[(pos+ell*2*j)%N]+=c
        result.append(as_integer(N,polynomial))
    return result

def closed(k,p,g,ell):
    d=gcd(k,p)
    shift=d//2 if k%2==0 and k*p//(d*d)%2 else 0
    return d*abs(k)**(2*g-1)*sum((-1 if r%2 else 1)*comb(2*g-2,g-1+r)
                    for r in range(1-g,g) if not (r+ell+shift)%d)

def torsion_test():
    tests=0
    for p in range(1,35):
        # Both possible spin refinements at even p, the unique one at odd p.
        for s in ((0,1) if p%2==0 else (1,)):
            def q(m):return Fraction(m*m,2*p)+Fraction(s*m,2)
            for m in range(p):
                assert (q(m+p)-q(m)).denominator==1
                assert (q(3*m)-9*q(m)).denominator==1
                for r in range(p):
                    assert (q(m+r)-q(m)-q(r)-Fraction(m*r,p)).denominator==1
                for k in range(1,21):
                    delta=as_integer(p,{r:sum((k*m*j-r)%p==0 for j in range(p)) for r in range(p)})
                    assert delta==p*int(k*m%p==0)
                    if delta:
                        assert (k*q(m)-link(k,p,Fraction(m,p))).denominator==1
                    tests+=1
    return tests

def main():
    print("spin refinements and torsion Fourier projectors",torsion_test())
    count=0
    for k in (i for i in range(-18,19) if i):
        for p in range(-19,20):
            for g in (3,5,7):
                a=abs(k)
                b=ungrouped(k,p,g,"Bethe")
                h=ungrouped(k,p,g,"holonomy")
                c=[closed(k,p,g,l) for l in range(-1,a+1)]
                assert b==h==c,(k,p,g,b,h,c)
                assert c[0]==c[-2] and c[1]==c[-1]
                count+=len(c)
    print("exact Wilson comparisons",count,"levels +/-1..18, p=-19..19, g=3,5,7")
    print("coefficients after removing exp(-i*pi*p/3)")
    for k,p,g in ((2,2,3),(2,0,3),(3,3,3),(6,6,5),(8,4,3),(-12,18,5)):
        print("k,p,g",k,p,g,"ell=0..|k|-1",ungrouped(k,p,g,"holonomy")[1:-1])
    assert [closed(2,2,3,l) for l in (0,1)]==[-512,512]
    assert closed(2,0,3,0)==512
if __name__=="__main__":main()
