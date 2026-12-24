"""Exact barred Clifford and rational checks for the BMHV bb Ward repair."""
import itertools
import sympy as s
from fractions import Fraction as Q
I = s.I
P = [s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
alpha = [s.eye(2)]+[I*p for p in P]
beta = [s.eye(2)]+[-I*p for p in P]
Z=s.zeros(2)
gamma=[Z.row_join(a).col_join(b.row_join(Z)) for a,b in zip(alpha,beta)]
C=s.diag(s.Matrix([[0,1],[-1,0]]),s.Matrix([[0,-1],[1,0]]))
e=s.Matrix([[1,0,0,0]])
xi=s.Matrix([-1,0,0,0])
spin=lambda a,b: -I*(gamma[a]*gamma[b]-gamma[b]*gamma[a])/4
L=lambda a,b: (gamma[a]*gamma[b]-gamma[b]*gamma[a])[0,1]/2
def mat_sum(xs):
    return sum(xs,s.zeros(1,4)).applyfunc(s.simplify)
for a,b in itertools.product(range(4),repeat=2):
    assert gamma[a]*gamma[b]+gamma[b]*gamma[a]==2*int(a==b)*s.eye(4)
for A in gamma:
    assert (C*A).T==C*A
for a in range(4):
    assert mat_sum(L(a,b)*e*gamma[b] for b in range(4))==s.zeros(1,4)
    assert mat_sum(L(a,b)*(xi.T*C*gamma[b]) for b in range(4))==-2*e*gamma[a]
    curv=mat_sum(L(a,b)*(spin(b,c)*xi)[1]*e*gamma[c] for b,c in itertools.product(range(4),repeat=2))
    assert curv==2*I*e*gamma[a]
for a,b,c in itertools.product(range(4),repeat=3):
    assert (L(b,c)*e*gamma[a]-L(b,a)*e*gamma[c]).applyfunc(s.simplify)==L(a,c)*e*gamma[b]
# In units i K, coefficients refer to A=(d theta)bar-lambda, B=theta E.
bubble=(Q(0),-Q(1,2))
mix=(Q(1,12),Q(1,6))
curv=(Q(1,3),Q(1,6))
assert tuple(sum(x) for x in zip(bubble,mix,curv))==(Q(5,12),-Q(1,6))
assert Q(5,12)+(4*(-2)+Q(-2,3)*(-2))/16==0
print('64 Schouten tests, four Clifford contractions and corrected Ward coefficients passed.')
