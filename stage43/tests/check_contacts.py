"""Contact recursion for the actual classical chiral doublet and its BV duals.

Each integer label 0..3 denotes phi, psi_minus, phi*, psi_minus*.
a=-i sqrt(2) multiplies the classical differential, a^{-1} its homotopy.
Factor out a^{1-m} from the homogeneous change F_m throughout.
The source coefficients multiply on the right. The even variation has an
odd parameter on the right when testing an odd tangent.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
from math import factorial

P=(0,1,1,0)
fields=((),(0,),(1,),(2,),(3,),(0,2),(0,3),(1,2),(1,3))
par=tuple(sum(P[i] for i in w)%2 for w in fields)
size=len(fields)
indices=range(size)

@lru_cache(None)
def canon(w,p):
    if any(p[i] and w.count(i)>1 for i in set(w)):
        return (),0
    return tuple(sorted(w)),(-1)**sum(p[i]*p[j] for k,i in enumerate(w) for j in w[k+1:] if i>j)

def add(out,w,n):
    if n:
        out[w]=out.get(w,0)+n
        if not out[w]:
            del out[w]

def bracket(u,v):
    # Paper I eq:bracket with right derivative on u and left derivative on v.
    out={}
    for k,i in enumerate(u):
        for l,j in enumerate(v):
            if j!=i^2:
                continue
            w,s=canon(u[:k]+u[k+1:]+v[:l]+v[l+1:],P)
            s*=(-1)**(P[i]*sum(P[t] for t in u[k+1:])+P[j]*sum(P[t] for t in v[:l]))
            add(out,w,s if i>=2 else -s)
    return out

def empty():
    return [{} for i in indices]

def linear_maps():
    d,h=empty(),empty()
    for j,v in enumerate(fields):
        for w,b in bracket((1,2),v).items():
            add(d[fields.index(w)],(j,),b)
        # First reverse the arrows, then divide by the total doublet count.
        for k,i in enumerate(v):
            if i in (1,2):
                w,s=canon(v[:k]+(i^1,)+v[k+1:],P)
                s*=(-1)**sum(P[t] for t in v[:k])
                add(h[fields.index(w)],(j,),Fr(s,len(v)))
    return d,h

def contact():
    B=empty()
    for i,j in product(indices,repeat=2):
        word,sign=canon((i,j),par)
        for w,b in bracket(fields[i],fields[j]).items():
            add(B[fields.index(w)],word,Fr(b*sign*(-1)**(par[i]*(1+par[j])),2))
    return B

def multiply(a,b):
    out={}
    for v,c in a.items():
        for w,f in b.items():
            mon,s=canon(v+w,par)
            add(out,mon,s*c*f)
    return out

def deriv(f,g):
    out=empty()
    for i,row in enumerate(f):
        for w,c in row.items():
            for k,j in enumerate(w):
                for v,b in g[j].items():
                    mon,s=canon(w[:k]+v+w[k+1:],par)
                    add(out[i],mon,s*c*b*(-1)**sum(par[t] for t in w[k+1:]))
    return out

def combine(*pairs):
    out=empty()
    for coeff,A in pairs:
        for i,row in enumerate(A):
            for mon,b in row.items():
                add(out[i],mon,coeff*b)
    return out

def compose(B,F,m):
    # Coefficient of B(F) of order m, using the quadratic Taylor coefficients.
    out=empty()
    for i,row in enumerate(B):
        for (j,k),v in row.items():
            for l in range(1,m):
                for w,n in multiply(F[l][j],F[m-l][k]).items():
                    add(out[i],w,v*n)
    return out

def count(A):
    return sum(map(len,A))

def main():
    d,h=linear_maps()
    z=[{(i,):1} for i in indices]
    B=contact()
    assert B[0]=={(1,3):-1,(2,4):1},B[0]
    assert d[2]=={(1,):1} and d[3]=={(4,):1}
    assert combine((1,deriv(d,h)),(1,deriv(h,d)))==[{}]+z[1:]
    assert deriv(d,d)==empty() and deriv(h,h)==empty()
    assert combine((1,deriv(B,d)),(1,deriv(d,B)))==empty()
    assert deriv(B,B)==empty()
    print("phi, psi_minus, duals, mixed bilinears and constant:",size,"source labels")
    print("linear entries",count(d),"contact entries",count(B),"constant output",B[0])
    F=[None,z]
    for m in range(2,10):
        E=compose(B,F,m)
        assert combine((1,deriv(d,E)),(1,deriv(E,d)))==empty()
        assert all(0 not in w for row in E for w in row)
        C=combine((Fr(1,m),deriv(E,h)))
        F.append(C)
        # Independent closed solution on affine sources and psi_minus phi*.
        for i,b in [(0,4*(1-Fr(1,2**(m-1)))),(2,2-Fr(1,2**(m-1))),
                    (3,2-Fr(1,2**(m-1))),(7,1)]:
            mon=({0:(2,3),2:(2,),3:(3,),7:()}[i])
            mon+=(7,)*(m-len(mon))
            assert {w:q for w,q in C[i].items() if set(w)<={2,3,7}}=={mon:Fr(b,factorial(m))}
        assert deriv(C,h)==empty()
        # Check d F + B(F) = F' d independently at this arity.
        error=combine((1,deriv(d,C)),(1,compose(B,F,m)),(-1,deriv(C,d)))
        assert error==empty() and count(E)>0
        print("arity",m,"residual before",count(E),"correction",count(C),
              "constant contacts",len(C[0]),"residual after",count(error))
        if m==2:
            assert C[0]
            print("constant-row contact, factor 1/(-i sqrt(2)) removed",C[0])
            omit=[{}]+C[1:]
            assert combine((1,deriv(d,omit)),(1,E),(-1,deriv(omit,d)))[0]==B[0]

    print("all arities tested obey 4 (1-2^(1-m)) / m! for the constant-row coefficient")

if __name__=="__main__":
    main()
