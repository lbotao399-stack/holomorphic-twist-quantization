#!/usr/bin/env python3
"""Lower raised massless bubbles, triangles, and boxes in d=4-2 epsilon."""
from functools import lru_cache
import sympy as S

def install(F,reverse=False):
    old=F.scalar
    @lru_cache(None)
    def raised(routes,powers):
        n=len(routes)
        assert n in (2,3,4) and len(powers)==n
        if all(x==1 for x in powers):
            return old(routes,powers)
        i=next(i for i in (reversed(range(n)) if reverse else range(n)) if powers[i]>1)
        weight=tuple(x-int(j==i) for j,x in enumerate(powers))
        N=sum(weight)
        mat=S.Matrix(n,n,lambda i,j:F.sq(routes[i],routes[j])).inv()
        def pinch(a):
            keep=tuple(j for j,x in enumerate(a) if x)
            if len(keep)<2:return S.Integer(0),S.Integer(0)
            return raised(tuple(routes[j] for j in keep),tuple(a[j] for j in keep))
        po,fin=map(S.sympify,raised(routes,weight))
        result=[0,0]
        # The equations follow by integrating
        # div[(ell+r_j) prod_i D_i^(-weight_i)] in d dimensions.
        # The coefficient of I(weight) is N + weight_j - 4 + 2 epsilon.
        # The recurrence contains no inverse epsilon, so keeping a
        # simple pole and its finite term closes at each step.
        for j in range(n):
            a=(N+weight[j]-4)*po
            b=(N+weight[j]-4)*fin+2*po
            for k,g in enumerate(weight):
                if j==k:continue
                h=tuple(v+int(m==k)-int(m==j) for m,v in enumerate(weight))
                u,z=pinch(h)
                a+=g*u; b+=g*z
            result[0]+=mat[i,j]*a
            result[1]+=mat[i,j]*b
        result=tuple(S.expand(a/weight[i]) for a in result)
        if powers.count(2)<=1 and max(powers)<=2:
            assert tuple(map(S.expand,old(routes,powers)))==result,(routes,powers,result,old(routes,powers))
        return result
    F.scalar=raised
    return raised

if __name__=="__main__":
    from pathlib import Path
    from importlib.machinery import SourceFileLoader
    here=Path(__file__).resolve().parent
    F=SourceFileLoader("master_test",str(here/"bmhv-routed-finite-masters.py")).load_module()
    r=install(F)
    G=SourceFileLoader("independent_master_order",str(here/"bmhv-routed-finite-masters.py")).load_module()
    rev=install(G,reverse=True)
    b=((0,0,0,0),(1,2,0,0))
    t=(*b,(0,1,2,0))
    q=(*t,(0,0,2,1))
    for route,power in ((b,(1,2)),(b,(3,1)),(b,(2,2)),(t,(2,1,1)),(t,(3,1,1)),(t,(2,2,1)),
                        (q,(2,1,1,1)),(q,(3,1,1,1)),(q,(1,2,2,1))):
        assert r(route,power)==rev(route,power)
        print(route,power,r(route,power))
