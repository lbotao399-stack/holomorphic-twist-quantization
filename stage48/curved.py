"""Single-mode off-shell CKW variation and tests with independently varied fluxes."""
from itertools import product
from math import comb
from fractions import Fraction
import sympy as sp

w,s,t=sp.symbols("omega s t",real=True)
I=sp.I
# Rows are variations of A,B,C,F, tilde A,B,C,F.
A,B,C,F,At,Bt,Ct,Ft=range(8)
parity=[0,1,1,0]*2
Q=sp.zeros(8)
Q[B,A]=2*w
Q[C,A]=2*I*s
Q[F,C]=2*w
Q[F,B]=-2*I*s
Q[At,Bt]=Q[Ct,Ft]=1
assert Q*Q==sp.zeros(8)
def canonical(i,j):
    return ((i,j),1) if i<=j else ((j,i),(-1)**(parity[i]*parity[j]))
def normal(rows):
    out={}
    for i,j,z in rows:
        if i==j and parity[i]: continue
        key,sign=canonical(i,j)
        out[key]=sp.expand(out.get(key,0)+sign*z)
    return {key:v for key,v in out.items() if v!=0}
def vary(poly):
    rows=[]
    for (i,j),v in poly.items():
        for l in range(8):
            rows.extend([(l,j,v*Q[i,l]),(i,l,v*(-1)**parity[i]*Q[j,l])])
    return normal(rows)
h=normal([(F,Ct,-1),(At,B,w/2),(At,C,-2*I*s)])
action=normal([(At,A,w**2+4*s**2),(F,Ft,-1),(Bt,B,w/2),(Ct,C,2*w),
              (Bt,C,-2*I*s),(Ct,B,-2*I*s)])
assert vary(h)==action
assert vary(action)=={}
M=sp.Matrix([[w/2,-2*I*s],[-2*I*s,2*w]])
assert M.det()==w**2+4*s**2
assert M*M.adjugate()==sp.eye(2)*M.det()
print("Q^2=0, primitive -> CKW kinetic terms -> 0")
print("nonzero pair fermion determinant",M.det())
# On the rescaled untilded components the free differential is the Koszul complex.
diag=sp.diag(1,I/2,-I/2,sp.Rational(1,4))
D=sp.simplify(diag*Q[:4,:4]*diag.inv())
assert D==sp.Matrix([[0,0,0,0],[I*w,0,0,0],[s,0,0,0],[0,-s,I*w,0]])
assert sp.simplify(D*D.H+D.H*D)==sp.eye(4)*(w*w+s*s)
print("Koszul reversal norm^2",sp.expand((D*D.H+D.H*D)[0,0]))
assert (sp.Matrix([[t,s],[s,0]]).inv())[0,0]==0
# Include both independent covariant jets and charged duals, not only scalars.
def dz(row,q,k):
    out={}
    for (j,r),c in row.items():
        out[j+1,r]=out.get((j+1,r),0)+c
        out[j,r+1]=out.get((j,r+1),0)+c*I*q/k
    return out
num=0
for q,k,d in product((-1,1),(-7,-3,-1,1,2,3,4,9),range(10)):
    # Flat A_b=-d tau/k in a linear local gauge. Coefficient of tau'^r.
    row={(0,0):sp.Integer(1)}
    for _ in range(d): row=dz(row,q,k)
    assert row=={(d-j,j):comb(d,j)*(I*q/k)**j for j in range(d+1)}
    num+=1
print("covariant derivatives of dressed jets",num)
# Products of charge multiplicity sectors. Odd letters are exterior generators.
def mult(left,right):
    x,y=left
    a,b=right
    if y&b:return None,0
    swaps=sum((b & ((1<<j)-1)).bit_count() for j in range(4) if y>>j&1)
    return (tuple(u+v for u,v in zip(x,a)),y|b),(-1)**swaps
def charge(word):
    x,y=word
    return sum((x[i]-((y>>i)&1))*(1 if i<2 else -1) for i in range(4))
words=[(x,y) for x in product(range(3),repeat=4) for y in range(16) if sum(x)+y.bit_count()<=3]
count=zeros=0
for k in (-3,1,2,3):
    sector={w:Fraction(charge(w),k) for w in words if charge(w)%k==0}
    for u,v in product(sector,repeat=2):
        row,sgn=mult(u,v)
        rev,rsgn=mult(v,u)
        assert row==rev
        if sgn==0:
            zeros+=1
            continue
        assert sgn==rsgn*(-1)**(u[1].bit_count()*v[1].bit_count())
        assert charge(row)==k*(sector[u]+sector[v])
        count+=1
print("flux products",count,"exterior zeros",zeros)
# Dimension from the symbol matrix with arbitrary zero spaces, then compare chi.
num=0
for r,h0,h1 in product(range(5),repeat=3):
    u=r+h0
    v=r+h1
    d=sp.zeros(v,u)
    for j in range(r): d[j,j]=j+1
    N=sp.Matrix.vstack(sp.Matrix.hstack(sp.eye(u)/2,-2*I*d.T),sp.Matrix.hstack(-2*I*d,2*sp.eye(v)))
    assert N.det()==(sp.eye(u)+4*d.T*d).det()*sp.Rational(2)**(h1-h0)
    Z=sp.Matrix.vstack(sp.Matrix.hstack(sp.zeros(u),-2*I*d.T),sp.Matrix.hstack(-2*I*d,sp.zeros(v)))
    assert len(Z.nullspace())==h0+h1
    assert len((4*d.T*d).nullspace())==h0
    num+=1
print("rectangular horizontal maps",num,"kernel and cokernel retained")
