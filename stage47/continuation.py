"""Check the projected CS and Pauli inverses in the exterior-algebra continuation."""
from itertools import product
import numpy as np

def epsilon(i,j,k):
    if i==j or i==k or j==k: return 0
    return 1 if (i-j)*(j-k)*(k-i)>0 else -1

def mm(a,b):
    # Gaussian integers. Avoid floating BLAS on tiny arrays.
    product=lambda x,y: np.einsum('ij,jk->ik',x.astype(np.int64),y.astype(np.int64))
    return (product(a.real,b.real)-product(a.imag,b.imag)
            +1j*(product(a.imag,b.real)+product(a.real,b.imag)))

def gauge():
    R=[]
    for j in range(3):
        A=np.zeros((4,4),dtype=int)
        for k,l in product(range(3),repeat=2): A[k,l]=epsilon(k,j,l)
        A[j,3]=-1
        A[3,j]=1
        R.append(1j*A)
    return R
def spin():
    return [np.array([[0,1],[1,0]],dtype=complex),
            np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
def exterior(m):
    n=1<<m
    W=np.zeros((m,n,n),dtype=int)
    P=np.diag([(-1)**a.bit_count() for a in range(n)])
    for j,k in product(range(m),range(n)):
        f=1<<j
        if k&f: continue
        W[j,k+f,k]=(-1)**((f-1)&k).bit_count()
    return P,W
def check(m,even):
    G=gauge() if even else spin()
    r=G[0].shape[0]
    P,W=exterior(m)
    R=[np.kron(P,A) for A in G]
    for A in W:
        v=1j*(A-A.T) if even else A+A.T
        R.append(np.kron(v,np.eye(r)))
    n=len(P)*r
    one=np.eye(n)
    for A in R:
        assert np.array_equal(A,A.T.conj())
        if even: assert np.array_equal(A,-A.T)
    for i,j in product(range(m+3),repeat=2):
        assert np.array_equal(mm(R[i],R[j])+mm(R[j],R[i]),(2 if i==j else 0)*one)
    p=tuple(range(1,m+4))
    H=sum(x*A for x,A in zip(p,R))
    Hbar=sum(x*A for x,A in zip(p[:3],G))
    assert np.array_equal(H[:r,:r],Hbar)
    assert np.array_equal(mm(H,H),sum(x*x for x in p)*one)
    delta=(mm(H,H))[:r,:r]-mm(Hbar,Hbar)
    assert np.array_equal(delta,sum(x*x for x in p[3:])*np.eye(r))
    if m: assert np.any(delta)
    return n,(m+3)**2

if __name__=='__main__':
    for m in range(5):
        g,c=check(m,True)
        s,d=check(m,False)
        print('extra coordinates',m,'CS block',g,'Pauli block',s,'relations',c+d,
              'projected defect numerator',sum(k**2 for k in range(4,m+4)))
    print('all 270 ordered Clifford products, graded transpose and both physical compressions passed')
