from pathlib import Path
import sys
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'stage43'))
sys.path.insert(0,str(ROOT/'stage42'/'eft'))
from flavour import cubics, match, exponential_action
from charge import Charge

x,y,z=variables=sp.symbols("x y z")
matrices=[sp.eye(3)[:,i]*sp.eye(3)[j,:] for i in range(3) for j in range(3)]
basis,col,maps=cubics(variables,matrices)
n=10
A=[col(x**3),col(y**3)]+[col(0)]*(n-1)
B=A[:]
B[2]=col(y**3)
classical=sp.Matrix.hstack(*(T*A[0] for T in maps))
assert classical.rank()==3 and classical.row_join(col(y**3)).rank()==4
d=match(A,B,maps)
assert d['ok']
print("x^3 + h y^3, rescaling y: naive second-order rank 3 -> 4, full match through",d['degree'])
test=A
for X in d['factors']:
    test=exponential_action(X,test)
assert test==B
B[2]=col(x*y*z)
d=match(A,B,maps)
assert not d['ok'] and d['degree']==2 and d['pairing']==1
print("xyz obstruction",[(i//10+1,basis[i%10],v) for i,v in enumerate(d['annihilator']) if v],
      "pairing",d['pairing'])
# A composition with genuinely noncommuting generators.
A=[col(x**3+y**3+z**3),col(x*y*z)]+[col(0)]*(n-1)
X=[maps[1],maps[5]]+[sp.zeros(10)]*(n-2)
Y=[maps[3],maps[0]]+[sp.zeros(10)]*(n-2)
B=exponential_action(Y,exponential_action(X,A))
assert B!=exponential_action(X,exponential_action(Y,A))
d=match(A,B,maps)
assert d['ok']
print("noncommuting flavour paths, exact reconstruction through",n)
assert not match(A,B,maps[::4])['ok']
print("restricting to diagonal generators fails")
# Infinitesimal abelian charge deformation with a genuine second-order obstruction.
q=sp.Matrix([1,-1,1,-1])
dq=sp.Matrix([1,0,-1,0])
assert sum(q)==sum(dq)==0
assert sum(k**3 for k in q)==sum(3*k*k*d for k,d in zip(q,dq))==0
assert sum(3*k*d*d for k,d in zip(q,dq))==6
assert all(k*k==1 for k in q)
print("fixed linear trace, cubic variation: 0 at order one, 6 at order two")
# The ghost/antighost and matter triangle signs for a formal Lie bracket.
C={(1,0,1):1,(1,1,0):-1}
for r in (0,1,-1,2):
    T=Charge(C,{(0,0,0):r},{})
    anomaly=T.square(1,(('b',0,0,0),))[1]
    assert anomaly==({(('c',0,0,1),('c',0,1,0)):r**3-1} if r!=1 else {})
    print("noncompact algebraic sign test",r,"matter minus adjoint",r**3-1)
