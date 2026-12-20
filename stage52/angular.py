"""Cartesian integration against the full angular rule and a degree-three control."""
from functools import cache
from itertools import product
from math import factorial,prod
import sympy as sp
from vertices import SOLDER
from pole import pair

K = (3, -5)
Z = (1, 2)


def vector(row):
    return [((0,0,0,0),-K[row])] if row<2 else []


@cache
def multiply(index):
    """Expand each soldering row on the four Cartesian coordinates of ell."""
    if not sum(index):
        return {(0,0,0,0):sp.Integer(1)}
    row = next(i for i,x in enumerate(index) if x)
    previous = list(index)
    previous[row] -= 1
    terms = vector(row)
    for mu in range(4):
        q = SOLDER[row,mu] if row<4 else sp.I*(Z[0]*SOLDER[0,mu]+Z[1]*SOLDER[1,mu])
        if q:
            terms.append((tuple(int(j==mu) for j in range(4)),q))
    out = {}
    for a,v in multiply(tuple(previous)).items():
        for b,w in terms:
            e = tuple(i+j for i,j in zip(a,b))
            out[e] = out.get(e,0)+v*w
    return {e:sp.expand(x) for e,x in out.items() if sp.expand(x)!=0}


@cache
def angular(exponents,degree):
    if degree<0:
        return 0
    value = 0
    for m in range(degree+1):
        for powers,coeff in multiply((*exponents,m)).items():
            if sum(powers)!=degree or any(p%2 for p in powers):
                continue
            value += sp.Rational(prod(prod(range(1,p,2)) for p in powers),factorial(m))*coeff
    return sp.expand(value)


def check():
    total = 0
    for n in range(2,6):
        for r in range(0,2*n-3,2):
            factor = sp.Rational(factorial(n-1),prod(4+2*i for i in range(n-2)))
            for exponents in product(range(7),repeat=4):
                if sum(exponents)>6:
                    continue
                u0,u1,v0,v1 = exponents
                normal = factor*angular(exponents,2*n-4-r)
                predicted = 0
                if 2*(v0+v1)+r==2*n-4:
                    predicted = (sp.Rational((-1)**v1,2**(r//2))*pair(K[0],Z[0],u0,v1)
                                 *pair(K[1],Z[1],u1,v0))
                assert sp.expand(predicted-normal)==0,(n,r,exponents,predicted,normal)
                total += 1
        print('denominators',n,'checks so far',total)
    control = angular((0,0,3,0),6)/8
    assert control==-8*sp.I
    print('five denominators, third exponential order',control,'cutoff two',0)


if __name__=="__main__":
    check()
