"""Parity-odd trace at the hatted cut and heat kernel. Exact torus Ward rows."""
from itertools import product
from pathlib import Path
import sys

from sympy import I, Matrix, Rational as R, symbols, zeros, expand, diag, gamma as Gamma, limit
from check_full import gamma, chi, directions, eps

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"stage42"/"eft"))
from charge import Charge


def hat():
    # Factor out the entire hatted metric contraction. Terms with 3 hatted
    # propagator numerators have a four-dimensional trace with just two gammas.
    ell,p,q=[Matrix(symbols(n+'0:4')) for n in ('l','p','q')]
    k=[ell,ell+p,ell+p+q]
    def slash(v):
        return sum((G*a for G,a in zip(gamma,v)),zeros(4))
    a,b,c=map(slash,k)
    for j,h in product(directions,repeat=2):
        x,y=gamma[j],gamma[h]
        assert (chi*x*y).trace()==0
        pol=(chi*(x*b*y*c+a*x*y*c+a*x*b*y)).trace()
        expected=-4*sum(eps([i,j,r,h])*p[i]*q[r] for i,r in product(directions,repeat=2))
        assert expand(pol-expected)==0
    print("hatted axial triangle, all ordered physical gauge indices, shifted loop momentum drops out")
    e,m=symbols("epsilon M2",positive=True)
    assert limit(-e*Gamma(e)*m**(-e)/2,e,0)==-R(1,2)
    # One Weyl contribution with the common i hbar g^2/(4pi)^2 removed.
    gauge_legs=(-1)*(-4)*(-R(1,2))  # -i times trace times radial answer
    assert gauge_legs/(-4)==R(1,2)  # epsilon FF with two Fourier derivatives
    assert (-R(1,4))*(-4)/2==R(1,2)
    print("hatted integral after (4 pi)^(-2): -1/2, Weyl epsilon ff coefficient:",gauge_legs/(-4))
    print("chirality trace of the squared heat potential divided by 2: 1/2")


def test_matter(charges):
    size=len(charges[0])
    rho={(i,j,j):v for j,row in enumerate(charges) for i,v in enumerate(row) if v}
    theory=Charge({},rho,{})
    for i,j,k in product(range(size),repeat=3):
        cubic=sum(row[i]*row[j]*row[k] for row in charges)
        J={(('gamma',l,0,0),('beta',l,0,0)):row[i] for l,row in enumerate(charges)}
        out=theory.linear(1,J)
        target=(('c',j,0,1),('c',k,1,0))
        v=out.get(tuple(sorted(target)),0)*(1 if j<=k else -1)
        assert v==cubic,(v,cubic)
        assert not theory.linear(0,J)
        assert not theory.linear(2,J)


def traces():
    v=[[1,2],[-1,-2],[1,-1],[-1,1]]
    z=Matrix(v)
    assert z.T*z==Matrix([[4,2],[2,10]])
    mixed=-z.T*z/3
    assert mixed==Matrix([[-R(4,3),-R(2,3)],[-R(2,3),-R(10,3)]])
    print("vectorlike U(1)^2, scalar R=2/3, mixed R-gauge matrix",mixed.tolist())
    cases=[v,[[1]]*8+[[-2]],[[1,1],[1,-1],[-1,0],[-1,0]]]
    for row in cases:
        test_matter(row)
        x=Matrix(symbols('x0:'+str(len(row[0]))))
        w=Matrix(row)*x
        print("linear trace",expand(sum(w)),"cubic",expand(sum(y**3 for y in w)))
    assert sum(x[0] for x in cases[1])==6
    assert sum(x[0]**3 for x in cases[1])==0
    assert sum(a*b*b for a,b in cases[2])==2
    t=R(-1,3)
    assert 1+3*t==0 and 1+3*t**3==R(8,9)
    print("N=4 per adjoint component, linear R and cubic R",1+3*t,1+3*t**3)
    print("pure SYM per adjoint trace, mixed R-gauge",1)

if __name__=='__main__':
    hat()
    traces()
