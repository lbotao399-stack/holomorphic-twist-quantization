"""Feynman angular projections using a common Gram denominator."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb,prod
import sympy as S
from sympy.polys.rings import ring

class Terms:
    def __init__(self,items):
        self.items=tuple(items)
    def terms(self):return self.items

def install(F,z):
    QQ=S.QQ_I
    C=QQ.poly_ring(z)
    K=QQ.frac_field(z)
    @lru_cache(None)
    def geometry(shifts):
        coords,_,_,_,norm=F.setup(shifts)
        P=S.Matrix(shifts[0])
        space=S.Matrix.hstack(*(S.Matrix(a)-P for a in shifts[1:]))
        gram=S.factor((space.T*space).det())
        ring_d,*_=ring(coords,C)
        return ring_d,K.from_sympy(gram),gram,ring_d.from_expr(S.cancel(gram*gram*norm))
    def multiply_an_angular_polynomial(shifts,terms,linears,met):
        rr,gram,gs,norm=geometry(shifts)
        L=tuple(rr.from_expr(S.cancel(gs*x)) for x in linears)
        d=len(L)
        G=tuple(tuple(rr.from_expr(S.cancel(gs*met[i,j])) for j in range(d)) for i in range(d))
        mu=5-len(shifts)
        @lru_cache(None)
        def power(i,n):
            return rr.one if n==0 else (norm if i==d else L[i])**n
        @lru_cache(None)
        def wick(ix):
            if not ix:return rr.one
            a,*v=ix
            return sum((G[a][b]*wick(tuple(v[:j]+v[j+1:])) for j,b in enumerate(v)),rr.zero)
        sums=[defaultdict(lambda:rr.zero),defaultdict(lambda:rr.zero)]
        for e,x in terms:
            c=rr.from_expr(x)
            if not c:continue
            for f in product(*(range(a+1) for a in e)):
                j=sum(f)
                if j%2:continue
                p=wick(tuple(i for i,n in enumerate(f) for _ in range(n)))
                if not p:continue
                poly=c*p*power(d,j//2)*S.Rational(prod(comb(i,h) for i,h in zip(e,f)),
                                                   prod(range(mu,mu+j,2)))
                for i,(a,b) in enumerate(zip(e,f)):poly*=power(i,a-b)
                n=sum(e)+j//2
                sums[0][n]+=poly
                if j:sums[1][n]+=poly*(2*sum(S.Rational(1,a) for a in range(mu,mu+j,2)))
        def convert(by_degree):
            ans=defaultdict(lambda:K.zero)
            for n,item in by_degree.items():
                scale=1/gram**n
                for e,v in item.items():ans[e]+=K.from_sympy(C.to_sympy(v))*scale
            return Terms((e,K.to_sympy(v)) for e,v in ans.items() if v)
        return list(map(convert,sums))
    return multiply_an_angular_polynomial
