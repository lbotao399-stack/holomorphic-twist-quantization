"""Truncated matrix-series implementation of OPERATORS §§2-4.

The reduced block comes from two oppositely charged chiral multiplets.
The extra pairs and the source changes are algebraic tests of the algorithm,
not computed finite terms of a particular subtraction scheme.
"""
from pathlib import Path
from itertools import product
import sys

from sympy import eye, zeros, Rational

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"stage42"/"eft"))
from charge import Charge

N=8


class Series:
    def __init__(self,*terms):
        z=zeros(*terms[0].shape)
        self.t=(terms+(z,)*(N+1))[:N+1]
        assert all(m.shape==z.shape for m in self.t)
        self.shape=z.shape

    def __getitem__(self,n):
        return self.t[n]

    def __eq__(self,b):
        return self.t==b.t

    def __add__(self,b):
        return Series(*(a+c for a,c in zip(self.t,b.t)))

    def __neg__(self):
        return Series(*(-a for a in self.t))

    def __sub__(self,b):
        return self+(-b)

    def __mul__(self,b):
        z=zeros(self.shape[0],b.shape[1])
        return Series(*(sum((self[j]*b[n-j] for j in range(n+1)),z) for n in range(N+1)))

    def inv(self):
        size=self.shape[0]
        assert self[0]==eye(size)
        out=[eye(size)]
        for n in range(1,N+1):
            out.append(-sum((self[j]*out[n-j] for j in range(1,n+1)),zeros(size)))
        return Series(*out)

    def constant(self):
        return Series(self[0])

    def nonzero(self):
        return [sum(bool(x) for x in m) for m in self.t]


def unit(n):
    return Series(eye(n))


def check(d,i,p,h,q):
    assert i*q==d*i
    assert p*d==q*p
    assert p*i==unit(i.shape[1])
    assert d*h+h*d==unit(d.shape[0])-i*p
    assert all(not any(x.nonzero()) for x in (h*i,p*h,h*h,d*d,q*q))


def perturb(d,i,p,h,q,delta):
    a=(unit(d.shape[0])+h*delta).inv()
    b=(unit(d.shape[0])+delta*h).inv()
    x=a*i,p*b,h*b,q+p*delta*a*i
    check(d+delta,*x)
    return x


def matrix(n,*rows):
    v=zeros(n)
    for i,j,c in rows:
        v[i,j]+=c
    return v


def holomorphic():
    t=Charge({},{(0,0,0):1,(0,1,1):-1},{})
    words=[(('gamma',i,0,0),('beta',i,0,0)) for i in range(2)]
    words.append((('c',0,0,1),('c',0,1,0)))
    rows=[]
    for n in range(3):
        m=zeros(3)
        for j,w in enumerate(words):
            for target,x in t.act(n,w).items():
                m[words.index(target),j]=Rational(x.numerator,x.denominator)
        rows.append(m)
    s=Series(*rows)
    assert s[0]==s[2]==zeros(3) and s[1]==matrix(3,(2,0,1),(2,1,1))
    print("actual reduced block after extracting (ig)^2/(32 pi^2):",s[1].tolist())
    return s


def sources():
    # Ghost-zero physical basis: odd M+, odd M-, even ghost pair, even y, odd Q0 y.
    # BRST pairs: 5 -> 6 and 7 -> 8. The generator is even.
    gh=[0]*5+[-1,0,0,1]
    par=[1,1,0,0,1,1,0,0,1]
    a=matrix(9,(0,4,1),(4,1,2),(1,0,-1),(3,2,2),(2,6,3),(6,7,1),
             (7,3,-1),(6,2,2),(2,7,1),(4,0,1),(3,6,2))
    b=matrix(9,(5,0,3),(5,4,1),(4,8,2),(0,8,-1))
    assert all(gh[i]==gh[j]+k and par[i]==par[j] for k,m in ((0,a),(-1,b))
               for i,j in product(range(9),repeat=2) if m[i,j])
    u=Series(eye(9),a,a.T)
    # Product u (1 + hbar xi b) acts on the direct sum.
    v=Series(zeros(9),b)
    assert not any((v*v*v).nonzero())
    return u,v,gh,par


def main():
    s=holomorphic()
    j=Series(eye(9)[:,:3])
    r=Series(eye(9)[:3,:])
    d=Series(matrix(9,(6,5,1),(8,7,1)))
    q=Series(matrix(9,(4,3,1)))+j*s*r
    i=Series(eye(9)[:,:5])
    p=Series(eye(9)[:5,:])
    h=Series(d[0].T)
    zero=Series(zeros(5))
    check(d,i,p,h,zero)
    u,v,gh,par=sources()
    ds=[d,q+v*d-d*v,v*q-q*v+d*v*v-v*d*v,q*v*v-v*q*v+v*d*v*v,v*q*v*v]
    ds=[u*x*u.inv() for x in ds]
    assert all(gh[i]==gh[j]+1-k and par[i]!=par[j] for k,x in enumerate(ds)
               for a in x.t for i,j in product(range(9),repeat=2) if a[i,j])
    assert any((ds[1]*ds[1]).nonzero())
    assert not any((ds[0]*ds[2]+ds[1]*ds[1]+ds[2]*ds[0]).nonzero())
    whole=sum(ds,Series(zeros(9)))
    assert whole==u*(unit(9)+v)*(d+q)*(unit(9)+v).inv()*u.inv()
    print("D_k supports by loop order",*[a.nonzero() for a in ds])
    print("nonzero D1^2 entries by loop order",(ds[1]*ds[1]).nonzero())
    ib,pb,hb,qb=perturb(d,i,p,h,zero,ds[0]-d)
    assert qb==zero
    it,pt,ht,Q=perturb(ds[0],ib,pb,hb,qb,whole-ds[0])
    assert Q==pb*ds[1]*ib
    assert Q!=p*ds[1]*i
    print("missed by simply taking D1:",(Q-p*ds[1]*i).nonzero())
    J=pt*u*(unit(9)+v)*j
    assert J*s==Q*J
    J0=J.constant()
    P=Series(J0[0].T)
    H=Series(matrix(5,(3,4,1)))
    Q0=Q.constant()
    U=unit(5)+(J-J0)*P+(Q-Q0)*H
    back=U.inv()
    pi=P*back
    hom=U*H*back
    check(Q,J,pi,hom,s)
    comp=unit(5)-J0*P
    block=J0*s*P+Q0*comp
    assert U*block*back==Q
    primitive=U*H*Q0*comp*back
    assert Q==J*s*pi+Q*primitive
    assert any((Q-J*s*pi).nonzero()[2:])
    assert Q[8]!=zeros(5)
    print("Q_n supports",Q.nonzero())
    print("order-eight pair contribution",(Q-J*s*pi)[8].tolist())
    print("every contraction, representative, block and remainder identity through order",N)


if __name__=='__main__':
    main()
