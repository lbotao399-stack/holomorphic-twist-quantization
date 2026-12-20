"""Off-shell action and integral Kähler classes, exact Euclidean signs."""
from math import gcd
from fractions import Fraction
from itertools import product
import sympy as sp
a,b,c,d,e,f,D,g,theta=sp.symbols("f12 f13 f14 f23 f24 f34 D g theta",real=True)
# Complex z^1=x^1+i x^2, z^2=x^3+i x^4, g_{i bar i}=1/2.
F=sp.Matrix([[0,a,b,c],[-a,0,d,e],[-b,-d,0,f],[-c,-e,-f,0]])
I=sp.I
J=sp.diag(sp.Matrix([[0,-1],[1,0]]),sp.Matrix([[0,-1],[1,0]]))
z=sp.Matrix([[1,0],[-I,0],[0,1],[0,-I]])/2
h=z.T*F*z
m=z.T*F*z.conjugate()
B=sp.trace(J.T*F)/2
assert B==sp.expand(I*2*sp.trace(m))==-a-f
off=D+B
pf=a*f-b*e+c*d
assert sp.expand(F.det()-pf**2)==0
hol=4*sp.trace(h.H*h)
assert sp.expand(hol-((b-e)**2+(c+d)**2)/2)==0
taubar=theta/(2*sp.pi)-4*sp.pi*I/g**2
top=-2*sp.pi*I*taubar*2*pf/(16*sp.pi**2)
twist=(hol-off**2/2+off*B)/g**2+top
physical=(sp.trace(F.T*F)/4-D**2/2)/g**2-2*I*theta*pf/(16*sp.pi**2)
assert sp.expand(physical-twist)==0
print("CDFK real Euclidean field strength, f^ij f_ij =",sp.factor(hol))
print("contraction",B,"full off-shell action difference",sp.expand(physical-twist))
count=sectors=0
for a1,a2 in product(range(1,17),repeat=2):
    p,q=a1//gcd(a1,a2),a2//gcd(a1,a2)
    for j,k in product(range(-20,21),repeat=2):
        norm=Fraction(a2*j*j,a1)+Fraction(a1*k*k,a2)
        sq=2*j*k
        assert norm+sq==Fraction((a2*j+a1*k)**2,a1*a2)
        selected=a2*j+a1*k==0
        assert selected==(norm==-sq)==(j%p==0 and k==-q*(j//p))
        if selected:
            n=j//p
            assert sq==-2*p*q*n*n
            assert norm==2*p*q*n*n
            sectors+=1
        count+=1
print("lattice norms and both supersymmetry tests",count,"selected",sectors)
# (0,2) obstruction example on the product square torus.
# For an integral two-form f, 4 f_{12}^{(2,0)}=f13-f24-i(f14+f23).
count=trivial=primitive=0
for u in product(range(-2,3),repeat=6):
    x,r,l,j,k,w=u
    h02=(r-k,l+j)
    star=(w,-k,j,l,-r,x)
    if h02==(0,0):
        trivial+=1
        primitive+=int(x+w==0)
    assert (h02==(0,0) and x+w==0)==(star==tuple(-v for v in u))
    count+=1
print("four-torus fluxes",count,"of type (1,1)",trivial,"anti-self-dual",primitive)
