"""Mellin coefficients for a Gaussian term on a heat graph, in rational arithmetic.

The input is a monomial in proper times divided by a positive integer power
of the loop determinant. Each 'low' edge is at epsilon, each 'high' at L,
each 'free' integrated between them. The caller has factored the L power.
Keep the terms grouped by the binomial order. See GAUGE.md.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb,factorial
from functools import lru_cache
import sympy as s

def determinant(cycles):
    """Rows = oriented lines, columns = loop directions."""
    width=len(cycles[0])
    assert all(len(r)==width for r in cycles)
    U=Counter()
    for selected in combinations(range(len(cycles)),width):
        value=int(s.Matrix([cycles[i] for i in selected]).det()) if width else 1
        if value:
            U[tuple(int(i in selected) for i in range(len(cycles)))]+=value**2
    assert U
    return U

def add(a,b,k=1):
    return tuple(i+k*j for i,j in zip(a,b))
def times(f,g):
    out=Counter()
    for p,c in f.items():
        for q,d in g.items():
            out[add(p,q)]+=c*d
    return {q:t for q,t in out.items() if t}
def series(f,g,n):
    out=[F(0)]*n
    for i,c in enumerate(f):
        for j,d in enumerate(g[:n-i]):
            out[i+j]+=c*d
    return out

@lru_cache(32768)
def residue(exponents,power,log_power):
    # Product of (s+B_j)^(-1). Compute the principal part at s=-power.
    poles=exponents.count(power)
    order=poles-log_power
    if order<=0:
        return F(0)
    f=[F(1)]+[F(0)]*(order-1)
    for b in exponents:
        if b!=power:
            f=series(f,[F((-1)**j,(b-power)**(j+1)) for j in range(order)],order)
    return f[-1]*F((-1)**log_power,factorial(log_power))

def sectors(cycles,flags,numer,rank):
    assert len(numer)==len(cycles)==len(flags)
    assert set(flags)<={'low','free','high'} and rank>=0
    U=determinant(cycles)
    free=[i for i,f in enumerate(flags) if f=='free']
    for order in permutations(free):
        def transform(powers):
            t=sum(n for n,f in zip(powers,flags) if f=='low')
            result=[t]
            for j in order:
                t+=powers[j]
                result.append(t)
            return tuple(result)
        u=Counter()
        for prod,weight in U.items():
            u[transform(prod)]+=weight
        base=tuple(map(min,zip(*u)))
        assert base in u
        total=sum(u.values())
        zero=(0,)*len(base)
        rem=Counter({zero:total})
        for p,c in u.items():
            rem[add(p,base,-1)]-=c
        rem={p:c for p,c in rem.items() if c}
        num=transform(tuple(n+int(f=='free') for n,f in zip(numer,flags)))
        yield order,add(num,base,-rank),total,rem

def terms(sector,rank,power=0,log_power=0):
    """Successive EXACT summands of the specified Laurent-log coefficient."""
    order,weights,total,Z=sector
    assert rank>0 and log_power>=0
    poly={weights:1}
    k=0
    while poly:
        value=sum((residue(tuple(sorted(b)),power,log_power)*c for b,c in poly.items()),F(0))
        yield F(comb(k+rank-1,k),total**(rank+k))*value
        k+=1
        poly=times(poly,Z)

def interval(sector,rank,number):
    """Certified truncation for constant scale degree, all transverse exponents positive."""
    _,w,N,_=sector
    assert w[-1]==0 and all(j>0 for j in w[:-1])
    part=F(0)
    seq=terms(sector,rank)
    for k in range(number):
        part+=next(seq,F(0))
    # The worst possible absolute tail has Z/N = (N-1)/N everywhere.
    bound=1-sum(F(comb(k+rank-1,k)*(N-1)**k,N**(k+rank)) for k in range(number))
    for i in w[:-1]:
        bound/=i
    return part,part+bound

if __name__=='__main__':
    # Tree integral (1-z)^2 preserves terms suppressed at the lower end.
    args=([(),()],['free']*2,(0,0),1)
    tree=list(sectors(*args))
    for i,n in enumerate((1,-2,1)):
        assert sum(sum(terms(sec,1,i)) for sec in tree)==n
    print("two tree times: [1,-2,1]")
    # One tadpole log and two independent logs. No fit to cutoff samples.
    for n in (1,2,3):
        squares=s.eye(n).tolist()
        groups=list(sectors(squares,['free']*n,(1,)*n,2))
        v=sum(sum(terms(sec,2,0,n)) for sec in groups)
        assert v==(-1)**n
        assert all(sum(sum(terms(sec,2,0,j)) for sec in groups)==0 for j in range(n))
        print("log power",n,"coefficient",v)
    # Two-loop three-line contact: (u v)^2/[2(uv+u+v)^4].
    graph=[(1,0),(0,1),(-1,-1)]
    data=list(sectors(graph,['free','free','low'],(2,2,2),4))
    assert len(data)==2 and data[0][1:]==data[1][1:]
    lo,hi=interval(data[0],4,64)
    assert 0<lo<F(11,216)<hi and hi-lo<F(1,10**6)
    print("two-loop heat interval, 64 rational orders",lo,hi)
    print("two-loop value 11/216 lies strictly inside, width less than 1/1000000")
