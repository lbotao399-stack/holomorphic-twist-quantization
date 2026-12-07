"""Exact angular polynomial in inverse routes over the Gaussian rational function field."""
from functools import lru_cache
from itertools import product
from math import comb, prod
from sympy.polys.rings import ring
import sympy as S

class Terms:
    def __init__(self,values):
        self._items=tuple(values)
    def terms(self):
        return self._items

def install(F,z):
    coeff_domain=S.QQ_I.frac_field(z)
    @lru_cache(None)
    def geom(routes):
        d,_,_,_,norm=F.setup(routes)
        R,*_=ring(d,coeff_domain)
        return R,R.from_expr(norm)
    def angular(routes,terms,linear,dot):
        R,norm=geom(routes)
        d=len(linear)
        L=tuple(R.from_expr(x) for x in linear)
        G=tuple(tuple(R.from_expr(dot[i,j]) for j in range(d)) for i in range(d))
        dim=5-len(routes)
        @lru_cache(None)
        def wick(indices):
            if not indices:return R.one
            a,*rest=indices
            return sum((G[a][b]*wick(tuple(rest[:i]+rest[i+1:])) for i,b in enumerate(rest)),R.zero)
        @lru_cache(None)
        def power(i,j):
            return (norm if i==d else L[i])**j if j else R.one
        sums=[R.zero,R.zero]
        for rank,c in terms:
            c=R.from_expr(c)
            if not c:continue
            for counts in product(*(range(x+1) for x in rank)):
                m=sum(counts)
                if m%2:continue
                indices=tuple(i for i,k in enumerate(counts) for _ in range(k))
                w=wick(indices)
                if not w:continue
                pol=c*w*power(d,m//2)*S.Rational(prod(comb(a,b) for a,b in zip(rank,counts)),prod(range(dim,dim+m,2)))
                for i,(a,b) in enumerate(zip(rank,counts)):pol*=power(i,a-b)
                sums[0]+=pol
                if m:sums[1]+=pol*(2*sum(S.Rational(1,j) for j in range(dim,dim+m,2)))
        return [Terms((m,coeff_domain.to_sympy(v)) for m,v in pol.items()) for pol in sums]
    F.angular=angular
    return angular
