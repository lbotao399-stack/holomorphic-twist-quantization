"""Replay the algebraic factors of the source-antifield spectator triangles."""
from fractions import Fraction as Q
from itertools import permutations, product
import sympy as s
from collections import defaultdict
P = [s.eye(2),s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
Z=s.zeros(2)
alpha=[P[0]]+[s.I*p for p in P[1:]]
beta=[P[0]]+[-s.I*p for p in P[1:]]
gamma=[Z.row_join(a).col_join(b.row_join(Z)) for a,b in zip(alpha,beta)]
for v in gamma:
    assert sum((a*v*a for a in gamma),s.zeros(4))==-2*v
def verify(seed,cas):
    c={}
    for inds,val in seed.items():
        for route in permutations(range(3)):
            inv=sum(route[a]>route[b] for a in range(3) for b in range(a+1,3))
            c[tuple(inds[j] for j in route)]=(-1)**inv*val
    first,second=defaultdict(int),defaultdict(int)
    for (A,B,C),abc in c.items():
        for (x,D,I),cdi in c.items():
            if x==C:
                for (y,z,F),ibf in c.items():
                    if (y,z)==(I,B):
                        first[A,D,F]+=abc*cdi*ibf
            if x==B:
                for (y,z,F),cif in c.items():
                    if (y,z)==(C,D):
                        second[A,I,F]+=abc*cdi*cif
    for k in set(c)|set(first)|set(second):
        want=cas*c.get(k,0)/2
        assert s.simplify(first[k]+want)==0
        assert s.simplify(second[k]-want)==0
verify({(1,2,3):s.Integer(1)},2)
h=s.Rational(1,2)
verify({(1,2,3):s.Integer(1),(1,4,7):h,(1,5,6):-h,(2,4,6):h,(2,5,7):h,(3,4,5):h,(3,6,7):-h,
        (4,5,8):s.sqrt(3)/2,(6,7,8):s.sqrt(3)/2},3)
angularBar=Q(2,4)*(-2)
radialHat=Q(-1,2)
assert angularBar==-1
# Common colour and phase gives the same sign as the radial-spin factors.
assert (angularBar/4,(angularBar+radialHat)/4,(2*angularBar+radialHat)/4)==(Q(-1,4),Q(-3,8),Q(-5,8))
print('Two colour identities on SU(2), SU(3), Clifford angular trace and -5/8 checked.')
