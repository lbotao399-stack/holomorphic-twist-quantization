"""Marked triangle. Integrate the parameter polynomial before expanding b,c."""
from collections import defaultdict
from fractions import Fraction as Fr
from functools import cache,lru_cache
from itertools import product
from math import comb, factorial as fac, lcm, prod
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"stage12"))
from integrals import J, H, Hb

STEP = tuple(16**j for j in range(12))


def unpack(v):
    return (0,)*4+tuple((v//s)%16 for s in STEP)


def pack(e):
    assert len(e)==12 and max(e)<16
    return sum(k*s for k,s in zip(e,STEP))


@cache
def moment(i,j,marked,div):
    m = i+j+2+div
    a,b,c = ((i,j,0),(j,0,i),(0,i,j))[marked-1]
    if div:
        return Hb(a,b,m,3) - (Hb(a,b,m,2) if not c else 0), Fr(0)
    if c:
        return H(a,b,m), Fr(0)
    return J(a,b)


@cache
def integral(t,y,L,M,marked,div):
    """(x+y)^t y^y (x+y-1)^L (y-1)^M. Here x=tau2/T and y=tau3/T."""
    r = h = Fr(0)
    for l,m in product(range(L+1),range(M+1)):
        a = (-1)**(L+M-l-m)*comb(L,l)*comb(M,m)
        for i in range(t+l+1):
            b = a*comb(t+l,i)
            rat,log = moment(i,y+m+t+l-i,marked,div)
            r += b*rat
            h += b*log
    return r,h


@cache
def invariants(i,j,k):
    """The polynomial (b.b)^i (b.c)^j (c.c)^k."""
    d = {0:1}
    for l,m in [(0,0)]*i+[(0,4)]*j+[(4,4)]*k:
        t = defaultdict(int)
        for e,v in d.items():
            for mu in range(4):
                t[e+STEP[mu+l]+STEP[mu+m]] += v
        d = t
    return tuple(d.items())


def means(alpha):
    """u pairings at fixed component, i uncontracted b, j uncontracted c."""
    for u in range(alpha//2+1):
        for i in range(alpha-2*u+1):
            j = alpha-2*u-i
            yield u,i,j,fac(alpha)//(fac(u) * fac(i)*fac(j))


@lru_cache(maxsize=1024)
def gaussian(alpha,marked,div):
    """Return common denominator and sparse rational, log numerators."""
    assert len(alpha)==4 and sum(alpha)<16
    out = defaultdict(lambda:[Fr(0),Fr(0)])
    for slots in product(*(means(a) for a in alpha)):
        n = sum(z[0] for z in slots)
        if n<div:
            continue
        b,c = (sum(z[k] for z in slots) for k in (1,2))
        weight = Fr(prod(z[3] for z in slots),4**n)
        external = sum(z[1]*STEP[l]+z[2]*STEP[4+l] for l,z in enumerate(slots))
        for i in range(n+1-div):
            for j in range(n+1-div-i):
                k = n-div-i-j
                rat,log = integral(b+i,c+j+k,i+j,k,marked,div)
                scale = weight * Fr(2**j,fac(i)*fac(j)*fac(k))
                rat *= scale
                log *= scale
                for key,v in invariants(i,j,k):
                    cell = out[external+key]
                    cell[0] += v*rat
                    cell[1] += v*log
    den = lcm(*(x.denominator for row in out.values() for x in row))
    return den, tuple((key,int(a*den),int(b*den)) for key,(a,b) in out.items() if a or b)


class Table:
    @staticmethod
    def expand(p,marked,div):
        from manuscript_exact import Poly
        from superpoly import GQ
        rows = []
        d = 1
        for e,c in p.t.items():
            assert max(e[4:])+sum(e[:4])<16
            den,entry = gaussian(e[:4],marked,div)
            if entry:
                rows.append((pack(e[4:]), c.re,c.im,den,entry))
                d = lcm(d,den*c.re.denominator,den*c.im.denominator)
        out = defaultdict(lambda:[0,0,0,0])
        for key,u,v,den,entry in rows:
            a,b = int(u*(d//den)),int(v*(d//den))
            for var,r,l in entry:
                row = out[key+var]
                row[0] += a*r
                row[1] += b*r
                row[2] += a*l
                row[3] += b*l
        return [Poly({unpack(e): GQ(Fr(w[j],d),Fr(w[j+1],d)) for e,w in out.items() if w[j] or w[j+1]})
                for j in ((0,) if div else (0,2))]

    def integrate(self,c,marked):
        from manuscript_exact import Exact
        return tuple(Exact(real,root) for real,root in zip(self.expand(c.a,marked,0),self.expand(c.b,marked,0)))

    def integrate_divergence(self,c,marked):
        from manuscript_exact import Exact
        return Exact(self.expand(c.a,marked,1)[0],self.expand(c.b,marked,1)[0])


if __name__=="__main__":
    import sympy as sp
    import integrals as old
    for alpha in [(0,0,0,0),(1,0,0,0),(0,0,1,1),(0,2,0,0),(1,0,2,0),(0,0,0,4),(2,2,0,0)]:
        a,b = old.local_parts(alpha),old.divergent_parts(alpha)
        for m in range(1,4):
            for div,ref in [(0,a[m]),(1,(b[m],0))]:
                den,result = gaussian(alpha,m,div)
                for i in range(2):
                    p = sum(sp.Rational(row[i+1],den) * prod(v**e for v,e in zip((*old.BS,*old.CS),unpack(row[0])[4:12]))
                            for row in result)
                    assert sp.expand(p-ref[i])==0,(alpha,m,div,i,p,ref[i])
        print('all placements, rational, log and pole',alpha)
