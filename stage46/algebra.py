"""Low-weight linear symbol and cubic amplitude checks over the rationals."""
from itertools import combinations
import sympy as s

# The decomposable vector ell * tilde^t is null for the polarized determinant.
def dot(X,Y):
    return ((X+Y).det()-X.det()-Y.det())/2
def col(x,y):
    return s.Matrix([x,y])
e1,e2 = col(1,0),col(0,1)
q2 = e1+e2
p = [v*e1.T for v in (e1,q2,-e1-q2)]
A = e1*e2.T
assert sum(p,s.zeros(2))==s.zeros(2)
assert all(M.det()==0 for M in p) and dot(p[0],A)==0
phi = dot(A,p[1]-p[2])
fermion = s.Matrix.hstack(e1,q2).det()*s.Matrix.hstack(e2,e1).det()
assert phi and fermion
b = e2*e2.T
assert dot(b,p[0]) and sum(dot(b,q) for q in p)==0
print("cubic tests: vector-scalar-scalar",phi,"vector-fermion-fermion",fermion,"(b,p1)",dot(b,p[0]))
# The dual curvature operator at symbol k is skew under matrix transpose and
# first order in k, so self-transpose as an operator. It fails the kinetic test.
k = s.Matrix([1,2,3,4])
t = s.Matrix([1,0,0,0])
L = s.Matrix(4,4,lambda i,j:sum(s.LeviCivita(i,j,r,h)*k[r]*t[h] for r in range(4) for h in range(4)))
M = k.dot(k)*s.eye(4)-k*k.T
assert M*L-L.T*M!=s.zeros(4) and M*L==L*M
print("dual curvature variation: nonzero kinetic entry",(M*L-L.T*M)[1,2])
# Matrices with the exterior square action preserving the wedge metric.
pairs=list(combinations(range(4),2))
E=s.eye(4)
def wedge(a,b):
    return s.Matrix([a[i]*b[j]-a[j]*b[i] for i,j in pairs])
B=s.Matrix(4,4,s.symbols('x0:16'))
W=s.Matrix.hstack(*[wedge(B[:,i],E[:,j])+wedge(E[:,i],B[:,j]) for i,j in pairs])
metric=s.Matrix(6,6,lambda i,j:s.LeviCivita(*pairs[i],*pairs[j]))
assert s.expand(W.T*metric+metric*W)==s.trace(B)*metric
assert s.Matrix(list(W)).jacobian(list(B)).rank()==16
print("exterior square: kernel 0, metric variation tr(B) times metric")
# Opposite odd blocks. The remaining traceless internal coefficient is detected by two equal Q's.
for i in range(4):
    H=E[:,i]*E[:,i].T-E/4
    assert 2*H*E[:,i]==s.Rational(3,2)*E[:,i]
print("odd Jacobi on each flavour: twice the weight = 3/2")
# Adjoint Casimir colour check in su(2) and su(3), using traceless complex generators and their trace duals.
for n in (2,3):
    one=s.eye(n)
    def comm(X,Y): return X*Y-Y*X
    def act(X):
        # columns on the full matrix space, scalar column in the kernel
        return s.Matrix.hstack(*[comm(X,one[:,i]*one[:,j].T).reshape(n*n,1) for i in range(n) for j in range(n)])
    T=[(act(one[:,i]*one[:,j].T),act(one[:,j]*one[:,i].T)) for i in range(n) for j in range(n)]
    cas=sum((P*Q for P,Q in T),s.zeros(n*n))
    for X,Y in T:
        assert cas*X==2*n*X
        assert sum((P*X*Q for P,Q in T),s.zeros(n*n))==n*X
    print("rank parameter",n,"internal insertion / adjoint Casimir = 1/2")
