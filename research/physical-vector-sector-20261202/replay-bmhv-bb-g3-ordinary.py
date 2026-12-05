"""Exact tensor, colour and order replay for the ordinary-antifield vector row."""
from itertools import permutations, product
from fractions import Fraction as Q
import sympy as s
I=s.I
P=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
a=[s.eye(2)]+[I*p for p in P]
b=[s.eye(2)]+[-I*p for p in P]
z=s.zeros(2); gamma=[z.row_join(x).col_join(y.row_join(z)) for x,y in zip(a,b)]
e=s.Matrix([[1,0,0,0]]); xi=s.Matrix([-1,0,0,0])
C=s.diag(s.Matrix([[0,1],[-1,0]]),s.Matrix([[0,-1],[1,0]]))
L=lambda i,j:(gamma[i]*gamma[j]-gamma[j]*gamma[i])[0,1]/2
S=lambda i,j:(-I*(gamma[i]*gamma[j]-gamma[j]*gamma[i])*xi/4)[1]
m=lambda xs:sum(xs,s.zeros(1,4)).applyfunc(s.simplify)
assert sum(L(i,j)*S(j,i) for i,j in product(range(4),repeat=2))==4*I
for p in range(4):
    spin=m(L(p,j)*S(j,k)*e*gamma[k] for j,k in product(range(4),repeat=2))
    assert spin==2*I*e*gamma[p]
    assert m(L(p,j)*xi.T*C*gamma[j] for j in range(4))==-2*e*gamma[p]
    assert m(L(i,j)*xi.T*C*gamma[p]*gamma[i]*gamma[j] for i,j in product(range(4),repeat=2))==s.zeros(1,4)
    assert (e*gamma[p]*xi)[0]==0
    r3=m(-2*L(p,j)*S(j,k)*e*gamma[k] for j,k in product(range(4),repeat=2))
    r3+=sum(L(i,j)*S(j,i) for i,j in product(range(4),repeat=2))*e*gamma[p]
    assert r3.applyfunc(s.simplify)==s.zeros(1,4)

def wick(slots,edges):
    left=list(range(len(slots))); sign=1
    for x,y in edges:
        a,b=left.index(x),left.index(y)
        assert a<b
        sign*=(-1)**(b-a-1)
        if (slots[x],slots[y])==('b','a'): sign=-sign # c' c
        else: assert slots[x]+slots[y] in ('ll','ab')
        left.remove(x);left.remove(y)
    assert not left
    return sign
cross=[(0,2),(1,3),(4,5),(6,7)]
inner=[(0,1),(2,4),(3,5),(6,7)]
short=cross[:3]
assert wick('lalbllll',cross)==-1 # X1
assert wick('lllalbll',inner)==-1 # X2
assert wick('lllblall',inner)==1 # X3, ghost covariance reversed
assert wick('lalbll',short)==-1 # XY, XF
assert wick('lalbabll',cross)==-1 # XZ

# Each word is a colour product with three internal summation indices.
words=[
 ('BDI','IHF','ABH'),('BHF','AIH','BID'),('BHF','ABI','IHD'),('XDB','ABH','XHF'),
 ('AIB','IDJ','JBF'),('BDI','AJI','JBF'),('BDI','AIJ','JBF'),
 ('AIB','BJD','IJF'),('AIB','IDJ','JBF'),('XDB','AIX','IBF')]
sgn=[1,1,-1,-1,1,-1,1,-1,1,1]
def color(seed,cas):
    c={}
    for inds,val in seed.items():
        for p in permutations(range(3)):
            inv=sum(p[i]>p[j] for i,j in ((0,1),(0,2),(1,2)))
            c[tuple(inds[j] for j in p)]=(-1)**inv*val
    idx=range(1,max(max(k) for k in c)+1)
    for word,sign in zip(words,sgn):
        x,y,z=word
        for A,D,F in product(idx,repeat=3):
            val=0
            for (i,j,k),cx in c.items():
                sub=dict(A=A,D=D,F=F)
                if any(t in sub and sub[t]!=u for t,u in zip(x,(i,j,k))):continue
                sub.update(zip(x,(i,j,k)))
                for (l,m,n),cy in c.items():
                    if any(t in sub and sub[t]!=u for t,u in zip(y,(l,m,n))):continue
                    sub2={**sub,**dict(zip(y,(l,m,n)))}
                    val+=cx*cy*c.get(tuple(sub2[t] for t in z),0)
            assert s.simplify(val-sign*cas*c.get((A,D,F),0)/2)==0
color({(1,2,3):s.Integer(1)},2)
h=s.Rational(1,2)
color({(1,2,3):s.Integer(1),(1,4,7):h,(1,5,6):-h,(2,4,6):h,
       (2,5,7):h,(3,4,5):h,(3,6,7):-h,(4,5,8):s.sqrt(3)/2,(6,7,8):s.sqrt(3)/2},3)
# Phase times signed angular-spin factor, before colour and source markings.
R=[4*Q(1,3),4*Q(1,2),0,4]
X=[0,(-8)*Q(-1,12),0,(-2)*Q(-1,2),2*Q(1,6),2]
contrib=[Q(i*sign,16) for i,sign in zip(R+X,sgn)]
assert contrib==[Q(1,12),Q(1,8),0,Q(-1,4),0,Q(-1,24),0,Q(-1,16),Q(1,48),Q(1,8)]
assert sum(contrib[:4])==-Q(1,24)
assert sum(contrib[4:])==Q(1,24)
print('Verified projected Clifford identities, ordered Wick signs, SU(2)/SU(3) colours, and -1/24 + 1/24 cancellation.')
