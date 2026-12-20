"""Additional rigid-generator test. Level in elementary matrix coordinates has signs -,+."""
from jets import P,X,Quiver,differentiate,slot
from itertools import product
from fractions import Fraction

def possible():
    terms=[]
    # twice total degree -2, four times J=2, twice dimension=6
    for c,b,p,q,w,d in product(range(3),range(3),range(4),range(4),range(2),range(3)):
        for x,y in product(range(2),repeat=2):
            if 2*c+p+q+4*w-2*(x+y)!=-2: continue
            if 4*b+p+3*q+4*d!=4*x+2: continue
            if c+2*b+p+2*q+2*w+2*d+x+y!=6: continue
            assert x==y==1
            terms.append((c,b,p,q,w,d))
    assert sorted(terms)==[(0,0,0,2,0,0),(0,0,2,0,0,1),(0,1,2,0,0,0)]
    print('extra generator (c,B,phi,psi,w,d)',terms)

def strip(poly):
    out=P()
    for w,k in poly.items():
        a=1
        digits=[]
        for x in w:
            if x[0]=='K': continue
            if x[0]=='W': a*=2
            else: digits.append(x)
        from jets import add
        add(out,tuple(digits),a*k)
    return out

def check(n):
    z=Quiver(n,n)
    # Test the rational identity after clearing powers of k/(2 pi).
    p=lambda h,i,j:X('p',z.matter.index((h,i,j)))
    s=lambda h,i,j:X('s',z.matter.index((h,j,i)))
    b=lambda h,i,j:X('B',z.gauge.index((h,i,j)))
    f=P()
    d=P()
    g=P()
    for i,j in product(range(n),repeat=2):
        f+=s(0,j,i)*s(2,i,j)
        d+=p(1,i,j)*p(3,j,i).D(2)
        for k in range(n):
            g+=b(0,i,j)*p(1,i,k)*p(3,k,j)
            g+=b(1,i,j)*p(3,i,k)*p(1,k,j)
    def tr(i,j):
        return sum(p(i,k,l)*p(j,l,k) for k,l in product(range(n),repeat=2))
    double=tr(0,2)*tr(1,3)-tr(0,3)*tr(1,2)
    z0=z.table()
    Q=differentiate(z0)
    F,D,G=[strip(Q(y)) for y in (f,d,g)]
    assert not (F-2*D+2*G)
    # Distinguish the two independent coefficient tests.
    assert D and (F or n==1)
    assert all(any(x[0]=='c' and x[4]==1 for x in m) for m in D)
    assert all(not any(x[0]=='c' for x in m) for m in F)
    # Potential deformation with coefficient one in the cleared test.
    y=z.table()
    for i in z.f: y['s',i]-=double.partial(slot('p',i))
    bad=strip(differentiate(y)(f))-F
    if n>1:
        assert bad
        keys=set(F)|set(bad)
        k=next(iter(F))
        assert any(F.get(i,0)*bad.get(k,0)!=F[k]*bad.get(i,0) for i in keys)
        assert F+2*D+2*G
    else: assert not bad
    print('rank',n,'W variation',len(F),'derivative',len(D),'gauge',len(G),
          'sum 0, additional double trace',len(bad))
if __name__=='__main__':
    possible()
    for n in range(1,5): check(n)
