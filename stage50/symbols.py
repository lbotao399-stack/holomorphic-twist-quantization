"""Check full Dirac Rarita-Schwinger multiplier symbols in Euclidean signature."""
import sympy as s
from itertools import product

I=s.I
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
gamma=[s.kronecker_product(pauli[0],x) for x in pauli]+[s.kronecker_product(pauli[1],s.eye(2))]
one=s.eye(4)
G5=gamma[0]*gamma[1]*gamma[2]*gamma[3]
def block(rows):
    return s.Matrix.vstack(*(s.Matrix.hstack(*row) for row in rows))
for i,j in product(range(4),repeat=2):
    assert gamma[i]*gamma[j]+gamma[j]*gamma[i]==2*one*int(i==j)
def matrices(v):
    p=s.Matrix(v)
    p2=p.dot(p)
    P=s.eye(4)-p*p.T/p2
    slash=sum((gamma[i]*p[i] for i in range(4)),s.zeros(4))
    u=[sum((P[i,j]*gamma[j] for j in range(4)),s.zeros(4)) for i in range(4)]
    actual,inv=[],[]
    for i in range(4):
        row=[];rowi=[]
        for j in range(4):
            # gamma^[i gamma^rho gamma^j] p_rho
            row.append(gamma[i]*slash*gamma[j]-p[i]*gamma[j]-p[j]*gamma[i]
                       +int(i==j)*slash)
            rowi.append((P[i,j]*one-u[i]*u[j]/2)*slash/p2)
        actual.append(row+[p[i]*one])
        inv.append(rowi+[p[i]*one/p2])
    actual.append([z*one for z in p]+[s.zeros(4)])
    inv.append([z*one/p2 for z in p]+[s.zeros(4)])
    K,N=block(actual).applyfunc(s.expand),(block(inv)*p2**2).applyfunc(s.expand)
    assert (K*N).applyfunc(s.expand)==(N*K).applyfunc(s.expand)==p2**2*s.eye(20)
    chiral=s.diag(G5,G5,G5,G5,-G5)
    assert K*chiral==-chiral*K and N*chiral==-chiral*N
    # Each chiral cross inverse is consequently the matching restriction.
    return K,N,p2
def check(v):
    K,N,B=matrices(v)
    h=s.Symbol('z') # eigenvalue of exterior Clifford multiplication
    f=h**2+2*B
    pair=block([[K,h*s.eye(20)],[-f*h*s.eye(20),N]])
    num=block([[N,-h*s.eye(20)],[f*h*s.eye(20),K]])
    assert (pair*num-(B+h*h)**2*s.eye(40)).applyfunc(s.expand).is_zero_matrix
    assert (K*N-(B+h*h)**2*s.eye(20)+h**2*f*s.eye(20)).applyfunc(s.expand).is_zero_matrix
    print('momentum',v,'pbar squared',B,'20 by 20 two-sided inverse, sterile identity and cut')
if __name__=='__main__':
    for p in [(0,0,0,1),(1,-3,0,2),(2,1,-1,-2),(3,2,7,9)]:
        check(p)
    # Polynomiality by covariant cancellation before choosing any frame.
    p=s.Matrix(s.symbols('p:4'))
    z=p.dot(p)
    slash=sum((gamma[i]*p[i] for i in range(4)),s.zeros(4))
    assert (slash*slash-z*one).applyfunc(s.expand).is_zero_matrix
    for i,j in product(range(4),repeat=2):
        poly=(z*int(i==j)-p[i]*p[j])*one-(z*gamma[i]*gamma[j]
                  -p[i]*slash*gamma[j]-p[j]*gamma[i]*slash+p[i]*p[j]*one)/2
        poly=(poly*slash).applyfunc(s.expand)
        for cell in poly:
            if cell:assert s.Poly(cell,*p).homogeneous_order()==3
    print("all 256 physical vector-spinor entries polynomial cubic or zero")
