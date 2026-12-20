"""AdS3: exact supermatrix cohomology and root counts in HMS normalization."""
from itertools import product, combinations
from sympy import Matrix, eye, zeros, Rational as R

def unit(n,i,j):
    A=zeros(n)
    A[i,j]=1
    return A
def bracket(a,b,i,j):return a*b-(-1)**(i*j)*b*a
def s_tr(a,m):return a[:m,:m].trace()-a[m:,m:].trace()
def flat(a):
    return a.reshape(a.rows*a.cols,1)
def columns(rows,n):
    return Matrix.hstack(*[flat(x) for x in rows]) if rows else zeros(n*n,0)
def sl_family(r):
    # V=C^(2|r),  q maps the first odd coordinate to the first even coordinate.
    n=r+2
    q=unit(n,0,2)
    b=[[],[]]
    for i,j in product(range(n),repeat=2):
        if i!=j:b[(i<2)^(j<2)].append(unit(n,i,j))
    for i in range(1,n):b[0].append(unit(n,0,0)-(-1)**int(i>=2)*unit(n,i,i))
    central=[eye(n)] if r==2 else []
    dims=ranks(q,b,central)
    target=(0,2) if r==2 else ((r-1)**2,2*(r-1))
    assert dims==target
    if r==2:
        j=unit(n,1,3)
        k=unit(n,3,1)
        p=unit(n,2,0)
        assert all(bracket(v,w,1,1)==zeros(n) for v,w in product((q,p),(j,k)))
        assert bracket(q,p,1,1)+bracket(j,k,1,1)==eye(n)
        assert s_tr(j*k,2)==1
        # Mixed-generator brackets vanish modulo the identity on the nonlinear graph.
        for a,b in product(range(-4,5),repeat=2):
            u=q+a*j+b*k+a*b*p
            assert u*u==a*b*eye(n)
    return dims
def ranks(q,b,central):
    n=q.rows
    assert q*q==zeros(n)
    d=[]
    for i in (0,1):
        im=[bracket(q,u,1,i) for u in b[i]]
        assert all(bracket(q,y,1,1-i)==zeros(n) for y in im)
        extra=central if i==1 else []
        z=columns(im+extra,n).rank()-len(extra)
        assert columns(b[1-i]+im,n).rank()==len(b[1-i])
        d.append(z)
    return (len(b[0])-len(central)-sum(d),len(b[1])-sum(d))
def osp(m,r):
    # Even hyperbolic pair at 0,1 and a symplectic pair at m,m+1.
    n=m+2*r
    g=eye(m)
    g[0,0]=g[1,1]=0
    g[0,1]=g[1,0]=1
    J=zeros(2*r)
    for i in range(r):J[2*i,2*i+1],J[2*i+1,2*i]=1,-1
    b=[[],[]]
    for i,j in combinations(range(m),2):
        X=zeros(n)
        X[:m,:m]=g*(unit(m,i,j)-unit(m,j,i))
        b[0].append(X)
    for i in range(2*r):
        for j in range(i+1):
            X=zeros(n)
            X[m:,m:]=-J*(unit(2*r,i,j)+unit(2*r,j,i))
            b[0].append(X)
    for i,j in product(range(m),range(2*r)):
        X=zeros(n)
        X[m+j,:m]=g[i,:]
        X[i,m:]=-J[j,:]
        b[1].append(X)
    dims=ranks(b[1][0],b,[])
    target=((m-2)*(m-3)//2+(r-1)*(2*r-1), (m-2)*(2*r-2))
    assert dims==target,(dims,target)
    return dims

def exceptional():
    # Use root pairings with the chosen all-positive isotropic root.
    # D(2,1): first two lengths independent and third is minus their sum.
    evenD=[(2*s*i,2*s*j) for s in (-1,1) for i,j in ((1,0),(0,1),(-1,-1))]
    oddD=[(a-c,b-c) for a,b,c in product((-1,1),repeat=3)]
    assert len(evenD)==6 and evenD.count((0,0))==0 and oddD.count((0,0))==2
    # G(3): delta^2=-2. The three epsilon weights pair to 2,-1,-1 with epsilon1.
    w=[2,-1,-1]
    evenG=[-4,4]+[s*i for s in (-1,1) for i in w]+[i-j for a,i in enumerate(w)
                  for b,j in enumerate(w) if a!=b]
    oddG=[s*2 for s in (-1,1)]+[s*2+t*i for s,t in product((-1,1),repeat=2) for i in w]
    assert (len(evenG),len(oddG),evenG.count(0),oddG.count(0))==(14,14,2,2)
    # F(4): ignore the common factor 1/2 for each half root.
    evenF=[3,-3]+[s for s in (-1,1) for _ in range(3)]
    evenF+=[s+t for s,t in product((-1,1),repeat=2) for _ in range(3)]
    oddF=[a+b+c-3*d for a,b,c,d in product((-1,1),repeat=4)]
    assert (len(evenF),len(oddF),evenF.count(0),oddF.count(0))==(20,16,6,2)
    print("D(2,1), G(3), F(4) residual Cartan plus roots",1,3,8)
def main():
    for n in range(2,10):
        print("osp",n,2,"->",osp(n,1))
    for m in range(1,5):
        print("osp",4,2*m,"->",osp(4,m))
    for n in range(1,7):
        print("psl" if n==2 else "sl",2,n,"->",sl_family(n))
    exceptional()
    # In HMS the odd doublets have weights 1/2 and -1/2.
    for d,D,dim,shift in ((4,6,1,0),(7,14,3,R(-3,2)),(8,21,8,-2),(4,3,-2,0)):
        h=Matrix.diag(1,-1,*([0]*(D+1)),*([R(1,2),R(-1,2)]*d))
        assert s_tr(h*h,3+D)/(2*R(1,2))==shift
        assert s_tr(eye(h.rows),3+D)==dim
    print("HMS half-Killing shifts D, G, F, psl(2|2)",0,R(-3,2),-2,0)
    print("psl(2|2) nonlinear graph squares central at 81 samples")
if __name__=="__main__":main()
