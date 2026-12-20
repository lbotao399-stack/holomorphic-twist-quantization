"""Positive fermions, projected interactions, ramified residues, and coupled fibres."""
from functools import lru_cache
from itertools import product
from random import Random
from sympy import Matrix, Poly, Rational, S, Symbol, symbols, expand, groebner, zeros

@lru_cache(None)
def pf(rows):
    if not rows: return S.One
    result=S.Zero
    for j in range(1,len(rows)):
        if not rows[0][j]: continue
        rest=tuple(i for i in range(1,len(rows)) if i!=j)
        result+=(-1)**(j+1)*rows[0][j]*pf(tuple(tuple(rows[v][u] for u in rest) for v in rest))
    return expand(result)
def pfaffian(M):
    assert M==-M.T
    return pf(tuple(tuple(r) for r in M.tolist()))

def fermions():
    t=Symbol('t')
    rng=Random(1975)
    def rand(n,m):return Matrix(n,m,[rng.randint(-3,3) for _ in range(n*m)])
    for N in (1,2,3):
        for n1 in range(5):
            n=n1+2*N
            # Ordered: harmonic X, harmonic top Y, positive chiral, degree-one fermions.
            U=rand(n1,n1)
            while not U.det(): U=rand(n1,n1)
            J=rand(N,N)
            while not J.det(): J=rand(N,N)
            D=zeros(n+n1)
            D[:N,N:2*N]=t*J
            D[2*N:n,n:]=t*U
            D[n:,n:]=rand(n1,n1)
            D[:2*N,2*N:n]=t*rand(2*N,n1)
            D[2*N:n,2*N:n]=t*rand(n1,n1)
            value=pfaffian(D-D.T)
            expected=(-1)**(N*(N-1)//2+n1*(n1-1)//2)*J.det()*U.det()
            assert value.coeff(t,n1+N)==expected
            assert Poly(value,t).degree()==n1+N
    print("positive-mode Pfaffians",15,"leading coefficient = signed det(J) det(kinetic)")

def residue(p,f,x):
    f=Poly(f,x,domain="EX")
    return expand(Poly(p,x,domain="EX").rem(f).nth(f.degree()-1)/f.LC())

def one_variable():
    x,m,l,w=symbols("x m lambda w")
    f=m*x+l*x**4
    test=[residue(x**j,f,x) for j in (0,3,6)]
    assert test==[0,1/l,-m/l**2]
    print("one pair d=4, unnormalized P=1,x^3,x^6",*[str(v) for v in test])
    counter=0
    for d in range(1,11):
        for j in range(6*d):
            value=residue(x**j,l*x**d-w,x)
            # Root-of-unity projection applied to P/(d lambda x^(d-1)).
            a,r=divmod(j-d+1,d)
            assert value==((w/l)**a/l if r==0 else 0)
            counter+=1
    print("ramified power maps, all inverse branches",counter)
    # One nonconstant mode along the first sphere, chi=cos(theta).
    # Its mean is zero and its jth even moment is 1/(j+1).
    u=Symbol("u")
    polynomial=(x+u*Symbol("c"))**4+(x+u*Symbol("c"))
    uniform=Poly(polynomial,Symbol("c"))
    projected=sum(uniform.nth(j)/(j+1) for j in (0,2,4))
    assert projected==x**4+2*x**2*u**2+u**4/5+x
    count=0
    for ell in range(15):
        for direction in (-1,0,1,Rational(1,3)):
            inserted=(x+u*direction)**ell
            # Vertical residues first. The angular scalar integral collects u^0.
            integrated=residue(inserted,projected,x).coeff(u,0)
            assert integrated==residue(x**ell,x**4+x,x)
            count+=1
    print("nonconstant spherical harmonic, projected quartic, scalar moments",count)

def coupled(d,a,b):
    # First eliminate y directly, including the orientation (det J)=-dG/dx.
    # Then form the quotient in a different monomial order and trace multiplication.
    x,y=symbols('x y')
    f=x**d+y+a
    g=y**d+2*x+b
    det=f.diff(x)*g.diff(y)-f.diff(y)*g.diff(x)
    sub=-x**d-a
    H=expand(g.subs(y,sub))
    assert expand(H.diff(x)+det.subs(y,sub))==0
    assert Poly(H,x).gcd(Poly(H.diff(x),x)).degree()==0
    G=groebner([f,g],y,x,order='grlex',domain='QQ')
    basis=[y**i*x**j for i,j in product(range(d),repeat=2)]
    def mult(p):
        out=zeros(d**2)
        for col,q in enumerate(basis):
            coeff=Poly(G.reduce(expand(p*q))[1],y,x,domain="QQ")
            for (i,j),v in coeff.terms():
                assert i<d and j<d
                out[i*d+j,col]=v
        return out
    X=mult(x)
    Y=mult(y)
    assert X*Y==Y*X
    dinv=mult(det).inv()
    # Verify trace and socle pairing on a basis and nontrivially reduced powers.
    for i,j in list(product(range(d+1),repeat=2))+[(2*d,2*d+1),(d*2-1,d*2)]:
        r=-residue(x**i*sub**j,H,x)
        assert (dinv*X**i*Y**j).trace()==r
    assert -residue(det.subs(y,sub),H,x)==d*d
    return (d+1)**2+2

def divergence():
    x,y,h=symbols('x y hbar')
    for d in range(1,13):
        action=y*x**d
        v=expand(-x*action.diff(x)+d*y*action.diff(y)+h*(x.diff(x)-d*y.diff(y)))
        assert v==(1-d)*h
    print("harmonic quantum divergence d=1..12: (1-d)*hbar")
if __name__=="__main__":
    fermions()
    one_variable()
    print("coupled two-variable trace vs oriented elimination",
          sum(coupled(d,a,b) for d in (2,3,4,5) for a,b in ((1,1),(2,-3))))
    divergence()
