"""CY harmonic sectors, Pfaffian, Hessian trace with a mixed gradient."""
from random import Random
from itertools import product
from sympy import Matrix, symbols, eye, zeros, groebner
from residue import pfaffian, residue

rng=Random(1701)
tests=0
for N,n,c in product((1,2,3), (0,1,2), (0,1)):
    # Order: harmonic chiral spinor halves, positive chirals, positive antichirals,
    # and both harmonic antichiral halves when c=1.
    t=symbols('t')
    def rand(a,b): return Matrix(a,b,[rng.randint(-3,3) for _ in range(a*b)])
    def sym(a):
        while True:
            h=rand(a,a)
            h=h+h.T
            if h.det():return h
    m=2*N+n
    D=zeros(m+n+2*c*N)
    A=sym(N)
    B=sym(N)
    D[:N,N:2*N]=t*A
    D[:2*N,2*N:m]=t*rand(2*N,n)
    D[2*N:m,2*N:m]=t*rand(n,n)
    D[2*N:m,m:m+n]=t*eye(n)
    D[m:m+n,m:m+n]=rand(n,n)
    if c:
        D[m+n:m+n+N,m+n+N:]=B
        D[m:m+n,m+n:]=rand(n,2*N)
    v=pfaffian(D-D.T)
    sign=(-1)**((1+c)*N*(N-1)//2+n*(n-1)//2)
    assert v.coeff(t,n+N)==sign*A.det()*B.det()**c
    assert v.as_poly(t).degree()==n+N
    tests+=1
print("K3 and torus Pfaffians with arbitrary harmonic-positive mixing",tests)
x,y,m,l=symbols("x y m lambda")
f=m*x+l*x**4
print("one field, P=x^3, K3 and torus",
      residue(x**3,f,x)/4,residue(x**3*f.diff(x),f,x)/4)
assert residue(x**3*f.diff(x),f,x)==-3*m/l
count=0
for d in range(2,6):
    # W=(x^(d+1)+y^(d+1))/(d+1)+xy+2x-3y.
    f=x**d+y+2
    g=y**d+x-3
    sub=-x**d-2
    H=g.subs(y,sub).expand()
    J=f.diff(x)*g.diff(y)-1
    G=groebner([g,f],x,y,order="grlex",domain="QQ")
    def mult(p):
        M=zeros(d*d)
        for i,j in product(range(d),repeat=2):
            r=G.reduce((p*x**i*y**j).expand())[1].as_poly(x,y)
            for (a,b),v in r.terms(): M[a*d+b,i*d+j]=v
        return M
    X,Y=mult(x),mult(y)
    R=mult(J).inv()
    for i,j in product(range(d+2),repeat=2):
        A=X**i*Y**j
        p=x**i*sub**j
        assert -residue(p,H,x)==(R*A).trace()
        assert -residue(p*J.subs(y,sub),H,x)==A.trace()
        count+=1
print("mixed superpotential, both traces vs oriented residues",count)
