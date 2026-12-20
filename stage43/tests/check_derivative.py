"""Derivative potential test using integrated identities and complete word sums."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from derivative import JetCharge
from charge import Charge


def c(i,x=0,y=0):
    return 'c',i,x,y


def b(i,x=0,y=0):
    return 'b',i,x,y


def beta(i,x=0,y=0):
    return 'beta',i,x,y


def gamma(i,x=0,y=0):
    return 'gamma',i,x,y


def abelian():
    rho={(0,0,0):1,(0,1,1):-1}
    u=JetCharge({},rho,{(gamma(0),gamma(1),c(0,1),c(0,0,1)):1})
    for n in range(6):
        word=(b(0),)*(n+1)
        target=c(0,0,1),gamma(0,n+1),gamma(1,0,n)
        row=u.act(n,word)
        assert row[target]==-F(1,factorial(n)**2)
        print("U(1) gauge kinetic, loop",n,"support",len(row),"entry",row[target])
        if 1<=n<=4:
            one=u.act(n,word,1).get(target,0)
            two=u.act(n,word,2).get(target,0)
            assert row[target]==one+two
            assert one==F(2,n+1)*row[target]
    w=beta(0),beta(1),b(0),b(0)
    target=c(0,0,4),c(0,1),c(0,3)
    assert u.act(3,w)[target]==-F(23,2160)
    for n in range(4):
        terms,res=u.square(n,w)
        assert not res
        print("U(1) charge square",n,"support per order",list(map(len,terms)))
    # A constant symmetric gauge coefficient is an integrated total derivative.
    t=JetCharge({},rho,{(c(0,1),c(0,0,1)):1})
    assert all(not t.act(n,w,r) for n in range(4) for r in range(n+1))


def derivative(density,spin):
    out=defaultdict(int)
    for m,value in density.items():
        for j,x in enumerate(m):
            a=list(x)
            a[2+spin]+=1
            out[m[:j]+(tuple(a),)+m[j+1:]]+=value
    return dict(out)


def adjoint():
    C={(i,j,k):(j-i)*(k-i)*(k-j)//2 for i,j,k in permutations(range(3))}
    rho={(j,i,k):-C[i,j,k] for i,j,k in C}
    density={(gamma(l),gamma(l),c(i,1),c(i,0,1)):1 for i in range(3) for l in range(3)}
    u=JetCharge(C,rho,density)
    w=beta(0,1),b(0),b(1),b(2)
    target=c(0,0,1),c(1,0,3),gamma(1,5)
    a=[u.act(3,w,j).get(target,0) for j in (1,2,3)]
    assert a==[F(1,6480),-F(7,64800),F(1,2700)]
    assert u.act(3,w)[target]==sum(a)==F(1,2400)
    print("SU(2) internal derivatives, one/two/three arms",*[str(v) for v in a],"total",sum(a))
    # All arm counts separately obey integration by parts at the potential.
    for spin in (0,1):
        t=JetCharge(C,rho,derivative(density,spin))
        assert all(not t.act(3,w,j) for j in (1,2,3))
        assert all(not t.act(n,w[:n+1],j) for n in range(3) for j in range(n+1))
        print("SU(2) total derivative",spin,"all topologies zero through three loops")
    # Odd permutations of the field-strength slots.
    v=JetCharge(C,rho,{m[:2]+m[2:][::-1]:-p for m,p in density.items()})
    assert all(v.act(n,w)==u.act(n,w) for n in range(4))
    w=beta(0),beta(1),b(0),b(0)
    for n in range(4):
        terms,res=u.square(n,w)
        assert not res
        print("SU(2) charge square",n,"support per order",list(map(len,terms)))
    plain={(i,i,j,j):1 for i in range(3) for j in range(3)}
    scalar=Charge(C,rho,plain)
    lifted=JetCharge(C,rho,{tuple(gamma(i) for i in m):v for m,v in plain.items()})
    assert all(lifted.act(n,w)==scalar.act(n,w) for n in range(4))
    print("polynomial specialization and odd permutations agree")


if __name__=='__main__':
    abelian()
    adjoint()
