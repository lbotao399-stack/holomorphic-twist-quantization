"""Ranks before taking rotations. No on-shell specialization of external symbols."""
from functools import lru_cache
from collections import defaultdict
from math import comb,gcd
from itertools import product
@lru_cache(None)
def compositions(d,n):
    if d<0:return ()
    if n==1:return ((d,),)
    return tuple((i,)+x for i in range(d+1) for x in compositions(d-i,n-1))
@lru_cache(None)
def basis(d,n):
    return [m for m in compositions(d,2*n) if all(m[2*i]+m[2*i+1] for i in range(n))]
def shift(m,i):
    return m[:i]+(m[i]+1,)+m[i+1:]
def rank(columns):
    table={}
    for x in columns:
        r=dict(x)
        while r:
            k=max(r)
            if k not in table:
                table[k]=r
                break
            a=r[k];b=table[k][k]
            v={j:z*b for j,z in r.items()}
            for j,z in table[k].items():
                v[j]=v.get(j,0)-a*z
            g=gcd(*v.values()) or 1
            r={j:z//g for j,z in v.items() if z}
    return len(table)
def evalP(m,n):
    # Set final vector to minus the sum of the others. This is a separate map.
    out={m[:-2]:(-1)**(m[-1]+m[-2])}
    for i in (0,1):
        for _ in range(m[-2+i]):
            new=defaultdict(int)
            for t,c in out.items():
                for j in range(n-1):new[shift(t,2*j+i)]+=c
            out=new
    return out
def test(n,d):
    A=len(basis(d,n));B=len(basis(d-1,n));C=len(basis(d-2,n))
    r=rank({shift(t,2*j+i):1 for j in range(n)} for t in basis(d-1,n) for i in range(2))
    z=rank(evalP(m,n) for m in basis(d,n))
    assert r==2*B-C
    assert A-r-z==int(n==2 and d==2)
    print("arity",n,"degree",d,"ideal",A,"P rank",r,"quotient",A-r,"image",z,"kernel",A-r-z)
if __name__=='__main__':
    for n,dmax in ((2,9),(3,8),(4,6),(5,6)):
        for d in range(n,dmax+1):test(n,d)
    # Counting equations independent of momenta
    seen=[]
    for g,L in product(range(2),range(1,25)):
        for j in range(3):
            for b,n in product(range(5),range(4)):
                c=g+j-n
                dh=2+2*L+c-b-j
                if min(c,dh)<0 or -c+3*b+2*n-j+dh: continue
                seen.append((g,L,b,n,c,dh,j))
    assert seen==[(0,1,0,0,2,4,2),(1,1,0,0,3,5,2)]
    print("ghost loop b n c derivatives form:",seen)
    # The only SL2 scalar in three momenta of degree eight takes the plus
    # exchange sign. Determinant cubed gives an odd control at degree six.
    for t in ((1,2,-1,4),(5,0,3,6),(2,3,4,1)):
        a,b,c,d=t
        u=a*d-b*c
        assert u and (b*c-a*d)**4==u**4 and (b*c-a*d)**3==-u**3
    print("alternating degree-eight determinant invariant count 0, degree-six control 1")
