"""FMT (3.2)-(3.3) from entries and exact ad(q) cohomology."""
from itertools import product
from sympy import Matrix, I, Rational as R, S, zeros, eye

# FMT real-generator order L_{-1,0,1},M_{-1,0,1},T,Z,G^1_{-,+},G^2_{-,+}.
basis=eye(12)
def L(m):return basis[:,m+1]
def M(m):return basis[:,m+4]
T,Z=(basis[:,j] for j in (6,7))
def G(j,p):return basis[:,8+2*j+(p+1)//2]
def Gp(p):return G(0,p)+I*G(1,p)
def Gm(p):return G(0,p)-I*G(1,p)
def index(e):return list(e).index(1)
odd=[int(i>=8) for i in range(12)]
B=zeros(12)
structure={}
def install(x,y,w):
    i,j=index(x),index(y)
    assert (i,j) not in structure or structure[i,j]==w
    structure[i,j]=w
    structure[j,i]=-(-1)**(odd[i]*odd[j])*w
def metric(x,y,v):
    i,j=index(x),index(y)
    B[i,j]=v
    B[j,i]=(-1)**(odd[i]*odd[j])*v
def fill():
    for m,n in product((-1,0,1),repeat=2):
        if abs(m+n)<=1:
            install(L(m),L(n),(m-n)*L(m+n))
            install(L(m),M(n),(m-n)*M(m+n))
    for m in (-1,0,1):
        metric(L(m),M(-m),1 if m==0 else -2)
        for p,j in product((-1,1),range(2)):
            if abs(2*m+p)==1:
                install(L(m),G(j,p),R(m-p,2)*G(j,2*m+p))
    metric(T,Z,-1)
    for j in (0,1):
        metric(G(j,-1),G(j,1),2)
        for p in (-1,1):
            install(G(j,p),T,(1-2*j)*G(1-j,p))
            for k,q in product(range(2),(-1,1)):
                install(G(j,p),G(k,q),int(j==k)*M((p+q)//2)-(p-q)*(k-j)*Z)
fill()
ad0=[Matrix.hstack(*(structure.get((i,j),zeros(12,1)) for j in range(12))) for i in range(12)]
def ad(x):return sum((c*ad0[j] for j,c in enumerate(x) if c),zeros(12))
def comm(x,y):return ad(x)*y
def pair(x,y):return (x.T*B*y)[0,0]
q=Gp(-1)
H=L(0)+I*T/2
E=L(-1)
base=Matrix.hstack(H,E)
dual=Matrix.hstack(M(1),Z)
h=Matrix.hstack(*(L(m) for m in (-1,0,1)),T,Gp(-1),Gp(1))
hs=Matrix.hstack(*(M(m) for m in (-1,0,1)),Z,Gm(-1),Gm(1))
lift=Matrix.hstack(H,E,M(1),Z)
D=ad(q)

def checks():
    assert B.det()!=0
    for i,j in product(range(12),repeat=2):
        anticom=(-1)**(odd[i]*odd[j])
        assert ad0[i]*ad0[j]-anticom*ad0[j]*ad0[i]==ad(ad0[i][:,j])
        assert ad0[i][:,j].T*B==B[i,:]*ad0[j]
    print("FMT 12 generators, 1728 graded Jacobi and 1728 invariance slots, det",B.det())
    assert h.T*B*h==zeros(6)==hs.T*B*hs
    assert (h.T*B*hs).det()!=0
    proj=Matrix.hstack(h,hs).inv()
    for i,j in product(range(6),repeat=2):
        assert (proj*comm(h[:,i],h[:,j]))[6:,:]==zeros(6,1)
        assert (proj*comm(h[:,i],hs[:,j]))[:6,:]==zeros(6,1)
        assert comm(hs[:,i],hs[:,j])==zeros(12,1)
    print("isotropic base and Abelian dual",h.shape[1],hs.shape[1])
    assert comm(q,q)==zeros(12,1)
    assert D*D==zeros(12)
    assert D*L(1)==-Gp(1)
    assert D*L(0)==-q/2 and D*T==-I*q
    assert D*Gm(-1)==2*M(-1)
    assert D*Gm(1)==2*M(0)-4*I*Z
    assert D*lift==zeros(12,4)
    pivots=[2*L(0),L(1),Gm(-1),Gm(1)]
    arrows=Matrix.hstack(*pivots)
    A=Matrix.hstack(lift,arrows,D*arrows)
    Ai=A.inv()
    hom=arrows*Ai[8:,:]
    p=Ai[:4,:]
    assert hom*D+D*hom==eye(12)-lift*p
    assert p*D==zeros(4,12)
    assert hom*hom==zeros(12)
    assert lift.T*B*lift==Matrix([[0,0,0,-I/2],[0,0,-2,0],[0,-2,0,0],[-I/2,0,0,0]])
    assert p*M(-1)==zeros(4,1)
    assert p*(M(0)-2*I*Z)==zeros(4,1)
    assert p*comm(H,E)==p*E and p*comm(H,M(1))==-p*M(1)
    assert p*comm(E,M(1))==-4*I*p*Z
    print("ad(q) ranks even/odd",D[:,:8].rank(),D[:,8:].rank(),
          "cohomology even/odd",4,0,"contraction residual",0)
    print("H,E,M1,Z metric",lift.T*B*lift)
    print("projected [E,M1]",(p*comm(E,M(1))).T)
    # Check every word through length 8 in the two stabilizer adjoints,
    # comparing the exact supertrace before and after reduction.
    A0=[(proj*ad(x)*h)[:6,:] for x in [H,E]]
    C0=[(p*ad(x)*base)[:2,:] for x in [H,E]]
    rows=[(eye(6),eye(2))]
    count=0
    for length in range(1,9):
        rows=[(u*aa,v*cc) for u,v in rows for aa,cc in zip(A0,C0)]
        for u,v in rows:
            assert u[:4,:4].trace()-u[4:,4:].trace()==v.trace()
            count+=1
    print("ordered wheel supertraces through length eight",count)
if __name__=="__main__":checks()
