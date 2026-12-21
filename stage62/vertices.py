"""Open Lorenz--Feynman trees. Import the Stage 25 slots in the Stage 44 frame.

No scalar integration here. Two skew generators are sufficient for checking
a bilinear with at most two hatted letters. Keep four physical components
and the free two hatted directions until the output is selected.
"""
from pathlib import Path
from itertools import permutations, product
from functools import lru_cache
import sys
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage44'/'ghost'))
from graphs import B, MD, antifield
from contractions import COV, PG, PH, CL, entries, test_mixing
from sympy import Matrix, I, eye, zeros, kronecker_product as tensor

# Quaternion matrices for two anticommuting skew actions.
Z = Matrix([[1,0],[0,-1]])
J = Matrix([[0,1],[-1,0]])
H = (tensor(J,eye(2)),tensor(Z,J))
G = sp.diag(Matrix(COV.real.astype(int)),eye(2))
metric = G.inv()
P = [tensor(Matrix(a.real.astype(int))+I*Matrix(a.imag.astype(int)),eye(4)) for a in PG]
P += [tensor(I*Matrix(PH.imag.astype(int)),x) for x in H]
external = eye(4)[0,:]
xi = tensor(eye(4)[0,:],external)
mix = tensor(I*Matrix(CL.imag.astype(int)).T,external)
gg = [zeros(16) for _ in range(6)]
for vertex in MD.gaugino_gluon().terms:
    for (l,v,r),_,phase,c in entries(vertex):
        for m in (range(4,6) if v is None else [v]):
            block = H[m-4] if v is None else eye(4)
            gg[m][4*l:4*l+4,4*r:4*r+4] = 2*c*I**phase*block

# Both orderings of the two vectors at the dual vertex.
curve = zeros(6)
for (j,k,_),_,phase,c in entries(antifield()[1].terms[0]):
    curve[j,k] += c*I**phase
    curve[k,j] -= c*I**phase

def slash(p):
    return p[4]*H[0]+p[5]*H[1]


def prop(p):
    return sum((x*y for x,y in zip(p,P) if x),zeros(16))


def L(p):
    return xi*prop(-p)


def cut(q):
    (s,_,phase,c), = entries(MD.E_f()[0])
    return tensor(eye(4)[s[0],:],external*slash(q))*I**phase*c*prop(q)


def uncut(q):
    v = zeros(6,1)
    for (j,),(k,),phase,c in entries(MD.f_part()[0]):
        v[j] += q[k]*I**phase*c
    return G*v


def fermion(v):
    return sum((x*y for x,y in zip(v,gg) if x),zeros(16))


def conversion(l,e):
    return G*Matrix([(l*m*e.T)[0] for m in gg])


def det(r,q):
    return r[0]*q[1]-r[1]*q[0]


def dot(p,q):
    return (p.T*metric*q)[0]


def bar(j,h):
    return Matrix([0,0,*j,*h])


def pair(p,q):
    return p[4:6,0].dot(q[4:6,0])


def polarization(v):
    return v[2:4,0]


def parameters(name):
    return Matrix(sp.symbols(name+'0:6'))


def assert_zero(x):
    for value in x:
        a = sp.expand(value)
        assert not a, a


@lru_cache(None)
def gluon_rows():
    """All ordered physical and hat assignments at the cubic gauge vertex."""
    rows = {}
    for term in MD.three_gluon().terms:
        for (a,b,c),indices,phase,s in entries(term):
            names = sorted({x.label for x in term.slots if x.hat}
                           |{z for _,z in term.hat_mom})
            for vals in product((4,5), repeat=len(names)):
                lift = dict(zip(names,vals))
                slots = tuple(lift[x.label] if x.hat else n
                              for x,n in zip(term.slots,(a,b,c)))
                d = lift[term.hat_mom[0][1]] if term.hat_mom else indices[0]
                key = slots+(d,)
                assert key not in rows
                rows[key] = I**phase*s
    return rows


def three(r,q,v,w):
    """Use each of the six permutations of the three Stage 25 slots."""
    p = r,-q,q-r
    acc = zeros(6,1)
    for order in permutations(range(3)):
        x,y,z = order
        sign = 1 if (y-x)%3 == 1 else -1
        i,j,k = (order.index(t) for t in range(3))
        for row,a in gluon_rows().items():
            if v[row[i]] and w[row[j]] and p[x][row[3]]:
                acc[row[k]] += sign*a*v[row[i]]*w[row[j]]*p[x][row[3]]
    return G*acc


def three_fast(r,q,v,w):
    return -I*(dot(2*r-q,w)*v+
               dot(2*q-r,v)*w-dot(v,w)*(r+q))


def insert(v,r,q):
    # The third field at a ghost vertex is the c on the incoming edge.
    val = 0
    for t in MD.ghost_gluon().terms:
        for (_,j,_),indices,phase,s in entries(t):
            if j is None:
                val += I**phase*s*pair(q-r,v)
            else:
                val += I**phase*s*v[j]*(q-r)[indices[0]]
    return -val


def main():
    test_mixing()
    assert mix == I*xi
    for i,j in product(range(2),repeat=2):
        assert H[i].T == -H[i]
        assert H[i]*H[j]+H[j]*H[i] == -2*(i==j)*eye(4)
        assert (external*H[i]*H[j]*external.T)[0] == -int(i==j)
    for p in P:
        assert p.T == p
    for m in gg:
        assert m.T == m
    r,q,v,w = [parameters(t) for t in 'rqvw']
    assert_zero(three(r,q,v,w)-three_fast(r,q,v,w))
    print('ordered three-vector vertex',len(gluon_rows()),'entries times six permutations')
    assert_zero(uncut(q)-bar(-q[:2,0],(0,0)))
    assert_zero(L(r) - Matrix.hstack(zeros(1,4),-I*external*slash(r),
                                     r[0]*external,r[1]*external))
    assert_zero(cut(q) - tensor(eye(4)[0,:],I*external*slash(q))*prop(-q))
    print('linear curvature, cut, left spinor and mixed ghost projections verified')
    assert_zero(three(-r,q,uncut(r),uncut(q))-I*det(r,q)*uncut(r+q))
    assert_zero(cut(r)*fermion(uncut(q))-det(r,q)*tensor(eye(4)[0,:],external*slash(r)))
    fused = (cut(r)*fermion(uncut(q))-cut(q)*fermion(uncut(r)))*prop(r+q)
    assert_zero(fused-I*det(r,q)*cut(r+q))
    print('ordinary and individual marked merging currents have the same determinant')
    assert_zero(L(r)*fermion(uncut(q))+I*det(r,q)*xi)
    assert sp.expand(insert(uncut(q),r,q)+I*det(r,q)/2)==0
    assert_zero(L(r)*fermion(uncut(q))*prop(q-r)+I*det(r,q)*L(r-q))
    assert_zero(Matrix([(I*L(r)*fermion(uncut(q))*(-mix.T)/2)[0]+I*det(r,q)/2]))
    # A mixed edge replaces the propagator. Before this last edge
    # the E branch carries one hatted letter, even after any merger.
    before=tensor(eye(4)[0,:],-I*external*slash(q))
    assert_zero(before*prop(q)-cut(q))
    assert not (before*mix.T)[0].expand()
    assert not (cut(r)*fermion(uncut(q))*mix.T)[0].expand()
    print('spinor transport and the two half-weight ghost paths verified')
    a = bar(pair(r,q)*q[:2,0]-pair(q,q)*r[:2,0],det(r,q)*q[4:6,0]/2)
    assert_zero(I*conversion(L(r),cut(q))/2-a)
    assert not dot(r-q,a).expand()
    j = bar((v[2],v[3]),(v[4],v[5]))
    assert_zero(three(r,q,j,uncut(q))+I*(det(r,q)*j+dot(2*q-r,j)*uncut(q)))
    print('full mixed current in both hat directions, transversality and vector transport verified')
    assert not sp.expand((j.T*curve*uncut(q))[0]-I*det(q,j[2:4,0]))
    assert sp.expand((cut(q)*tensor(eye(4)[1,:],external).T)[0]+pair(q,q))==0
    print('both terminal dual vertices verified')


if __name__=='__main__':
    main()
