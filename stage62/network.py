"""Direct exact differentiation of the stationary rail equations.

Independent variables are the 2n+1 resistances, with the spoke and
rail times in that order. No variables on the ordered simplices are
used as inputs to the solver. Check all diagonal and mixed hat terms.
"""
from math import prod, factorial
from random import Random
from sympy import Matrix, diag, zeros, Rational, I, eye
from trees import kernel, b, c
from vertices import det
from calculate import planar
from itertools import permutations


def solve(t,u):
    n=len(u)
    B=zeros(n+1,n)
    for j in range(n):
        B[j,j],B[j+1,j]=-1,1
    K=diag(*u)+B.T*diag(*t)*B
    A=K.inv()
    U=K.det(method='domain-ge')
    injection=zeros(n+1,2)
    injection[0,0],injection[n,1]=1,1
    r=-A*B.T*diag(*t)*injection
    q=injection+B*r
    assert B.T*diag(*t)*q+diag(*u)*r==zeros(n,2)
    tau=t[0]*q[0,1]
    assert tau==t[n]*q[n,0]
    assert all(x>0 for x in q)
    assert [1,1] == [sum(q[:,s]) for s in range(2)]
    assert all(det(q[i,:],q[i+1,:])>0 for i in range(n))
    rails=[b]+[Matrix([*r[i,:],0,0,0,0]) for i in range(n)]+[-c]
    d=[det(y,x) for x,y in zip(rails,rails[1:])]
    assert all(d[j]*t[j]==tau for j in range(n+1))
    assert all(d[j]*d[j+1]*u[j]==tau*det(q[j,:],q[j+1,:]) for j in range(n))
    assert U==tau**n/prod(d)
    # Linear response of the two coupled systems. Independent scale
    # coordinate is t_0 beta_0; discard the last fraction of each type.
    J=zeros(2*n+1)
    for s in range(2):
        dq=-B*A*Matrix.hstack(B.T*diag(*q[:,s]),diag(*r[:,s]))
        J[1+s*n:1+(s+1)*n,:]=dq[:n,:]
        if s==1:
            J[0,:]=t[0]*dq[0,:]
            J[0,0]+=q[0,1]
    jac=abs(J.det(method='domain-ge'))
    assert jac*U**3==tau**n
    # Polarize the polynomial on all pairs of rails, including the
    # non-adjacent entries that must have zero coefficient.
    def eval_at(indices):
        test=[x.copy() for x in rails]
        for j in indices:
            test[j+1][4]=1
        return -kernel(test)*tau/((-I)**n*prod(d))
    M=diag(*(eval_at([j]) for j in range(n)))
    for i in range(n):
        for j in range(i+1,n):
            M[i,j]=M[j,i]=(eval_at([i,j])-M[i,i]-M[j,j])/2
    assert M==K
    assert (A*M).trace()==n
    # U^(-2) at four dimensions. Jacobian of (tau,alpha,beta)->(t,u).
    assert prod(d)/jac/U**2==1
    return n*(n+1)//2


def colours():
    # Perform all the metric contractions on traces of the actual chain.
    # Check the two planar words independently of the Lie basis.
    for n in range(1,6):
        inp=tuple('A'+str(j) for j in range(n+1))
        ports=('C',)+tuple('x'+str(j) for j in range(n))+('D',)
        fs=tuple(zip(ports,inp,ports[1:]))
        for test in permutations(inp):
            pred={'CD':(-1)**(n+1)} if test==inp else {'DC':1} if test==inp[::-1] else {}
            assert dict(planar((fs,()),test))==pred
        assert -(-2*I)**n*(-I)**n*(-1)**(n+1)==2**n
        print(n,'loops, trace tests',factorial(n+1),'forward, reverse',(-1)**(n+1),1)


if __name__=='__main__':
    rng=Random(6202)
    for n in (1,2,3,4,5,6,8,10,14,20):
        count=0
        for _ in range(2):
            resist=[Rational(rng.randint(1,23),rng.randint(1,17)) for i in range(2*n+1)]
            count+=solve(resist[:n+1],resist[n+1:])
        print(n,'loops, 2 exact Jacobians, polarized entries',count,flush=True)
    colours()
