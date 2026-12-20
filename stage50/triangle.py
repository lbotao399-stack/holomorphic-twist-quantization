"""Directed triangle, with unit external momenta in the dotted frame."""
import sympy as s
from itertools import permutations
from math import factorial
x,y=s.symbols("x y")
a,b,c,d,e,f=s.symbols("a b c d e f")
p=[s.Matrix(row) for row in ((1,0),(0,1),(-1,-1))]
u=[s.Matrix(row) for row in ((a,b),(c,d),(e,f))]
def moment(v):
    return s.expand(sum(C*s.Rational(factorial(i)*factorial(j),factorial(i+j+2))
                          for (i,j),C in s.Poly(v,x,y).terms()))
def trace(order):
    i,j,k=order
    q=-(x+y)*p[i]-y*p[j]
    props=[q,q+p[i],q+p[i]+p[j]]
    A=s.eye(2)
    B=1
    for slot,z in zip(order,props):
        v=u[slot]
        B*=v.dot(z)
        A=(v.dot(z)*s.eye(2)-v*p[slot].T)*A
    return moment(A.trace()),moment(B)
if __name__=='__main__':
    rows=[trace(o) for o in permutations(range(3))]
    print("vector and scalar",rows[0])
    v=sum(row[0] for row in rows)/6
    z=sum(row[1] for row in rows)/6
    print("vector",v,"scalar",z)
    print("difference",v-z)
    V=s.Matrix([a,b,c,d,e,f])
    D=[p[i].dot(u[i]) for i in range(3)]
    H=sum(D[i]*p[j].dot(u[k])*p[k].dot(u[j]) for i,j,k in ((0,1,2),(1,2,0),(2,0,1)))
    J=D[0]*D[1]*D[2]
    h,j=s.symbols('h j')
    coeff=s.solve(s.Poly(v-z-h*H-j*J,*V).coeffs(),(h,j))
    assert coeff=={h:-s.Rational(7,16),j:-s.Rational(3,16)}
    print("divergence times trace-square, divergence cubed",coeff)
    assert rows[0]==rows[3]==rows[4] and rows[1]==rows[2]==rows[5]
    # Differential polynomials with all vertex slots independent.
    from jets import add,times,neg,div,density,lie,project
    import jets
    def scale(z,m):
        return {k:z*v for k,v in m.items()}
    def area(X,Y):
        return add(times(jets.d(0,X),jets.d(1,Y)),neg(times(jets.d(1,X),jets.d(0,Y))))
    A=area(div,div)
    B=add(*(area(jets.d(i,jets.c[k]),jets.d(k,jets.c[i])) for i in range(2) for k in range(2)))
    for T in [A,B]:
        assert T and jets.s(T)==density(T)
        assert jets.s(times(jets.h,T))==add(times(div,T),density(times(jets.h,T)))
    R=add(scale(7,B),A)
    assert not project(times(div,R)) and times(div,R)
    print("nonzero unintegrated terms",len(times(div,R)),"zero in divergence-free restriction")
    # Evaluate a cubic odd jet polynomial on the ordered polarized coefficient.
    def evaluate(poly):
        out=0
        for m,C in poly.items():
            assert len(m)==3
            for order in permutations(range(3)):
                sign=(-1)**sum(i>j for t,j in enumerate(order) for i in order[:t])
                t=C*sign
                for (key,n1,n2),i in zip(m,order):
                    t*=u[i][int(key[-1])-1]*p[i][0]**n1*p[i][1]**n2
                out+=t
        return s.expand(out)
    assert evaluate(times(div,A))==s.expand(6*J)
    assert evaluate(times(div,B))==s.expand(2*H)
    assert evaluate(times(div,R))==s.expand(-16*2*(v-z))
    print("polarization of counterterm variation",evaluate(times(div,R)))
    print("all terms cancel after the two orientations and variation")
