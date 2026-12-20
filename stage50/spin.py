"""Source A.1 and B.1, without using the coefficient of Table C.3.
The array order is (undotted row, dotted column) for sigma.
"""
import itertools
import sympy as s

I = s.I
S = [s.eye(2), s.Matrix([[0,1],[1,0]]),
     s.Matrix([[0,-I],[I,0]]), s.diag(1,-1)]
g = [1,-1,-1,-1]
E = s.Matrix([[0,-1],[1,0]])  # lower epsilon
U = -E
B = [E*m.T*E.T for m in S]      # indices dotted then undotted
spin = range(2)
vec = range(4)
product = itertools.product
pairs = [(k,l) for k in vec for l in range(k)]
L = [[g[k]*g[l]*(S[k]*B[l]-S[l]*B[k])/4 for l in vec] for k in vec]
R = [[-g[k]*g[l]*(B[k]*S[l]-B[l]*S[k]).T/4 for l in vec] for k in vec]
for i,j in pairs:
    assert L[i][j].conjugate() == R[i][j]
for i,j,k,l in product(spin,repeat=4):
    assert sum(g[m]*S[m][i,j]*B[m][l,k] for m in vec) == 2*(i==k)*(j==l)

def act(A,T):
    return sum((A[i,j]*T[i][j] for i,j in pairs),s.zeros(2)).applyfunc(s.expand)

# F_{1 dot1, 1 dot2}^{kl} from (3.3), allowing every polarization of X.
X=s.symbols('X:5', real=True)
Y=s.symbols('Z:5', real=True)
for p,i,r,j in product(spin,repeat=4):
    F={(k,l):sum(B[k][t,m]*B[l][u,n]*(E[i,j]*E[t,u]*X[p+r+m+n]
                          +E[p,r]*E[m,n]*Y[i+j+t+u])/4
                 for t,u,m,n in product(spin,repeat=4)) for k,l in pairs}
    assert act(F,L)==-E[i,j]*s.Matrix(2,2,lambda a,b:X[p+r+a+b])*U.T/2
    assert act(F,R)==-E[p,r]*s.Matrix(2,2,lambda a,b:Y[i+j+a+b])*U.T/2
    if (p,i,r,j)==(0,0,0,1):
        print("F(1dot1,1dot2) on undotted rows:",act(F,L))
        print("F(1dot1,1dot2) on dotted rows:",act(F,R))
        A=act(F,L)
        # B.6: D_1(T_{1dot1,1dot2}^2)=-F_1^2. T^2=-W111.
        DW=A[0,1].coeff(X[0])
        assert DW==-s.Rational(1,2)
    if (p,i,r,j)==(0,0,1,0):
        Abar=act(F,R)
W=s.symbols("Y:4",real=True)
# reconstruct bar T_{kl}^{dot a} from the conjugate of (3.1).
T={(k,l,a):g[k]*g[l]*sum(B[k][m,i]*B[l][n,j]*E[j,i]*W[m+n+u]*U[a,u]/4
               for i,j,m,n,u in product(spin,repeat=5))
   for k,l,a in product(vec,vec,spin)}
for p,r,t in product(spin,repeat=3):
    # F_{p,r dot t}, with F_{p,b} the complex conjugate in Table B.1.
    F={(k,l):s.expand(sum(S[b][r,t]*(-I*g[k]*g[l]*T[k,l,a]*g[b]*S[b][p,a]
                    +I*(S[k][p,a]*g[l]*T[l,b,a]-S[l][p,a]*g[k]*T[k,b,a]))
                     for b,a in product(vec,spin))) for k,l in pairs}
    assert act(F,L)==s.zeros(2)
    assert act(F,R)==2*I*E[p,r]*s.Matrix(2,2,lambda a,b:W[t+a+b])*U.T
    if (p,r,t)==(1,0,0):
        print("F(2,1dot1) on dotted rows:",act(F,R))
    if (p,r,t)==(0,1,0):
        # B.7: D1 F(1dot1,2dot1)=D1dot1 F(1,2dot1)-D2dot1 F(1,1dot1).
        DXbar=act(F,R)[0,1].coeff(W[0])/Abar[0,1].coeff(Y[0])
assert DXbar==-4*I
assert (-DW)*DXbar==-2*I
print("B.6: D_1 W_111 / X_1111 =",DW)
print("B.7: D_1 Xbar_dot1111 / D_1dot1 Wbar_dot111 =",DXbar)
print("anticommutator via Bianchi:",(-DW)*DXbar,"via C.3:",(-DW)*(-8*I))
# Off-shell q^2 term in (2.6) after Lorentz projection
q=s.Matrix([0,1])
M={(k,l):g[k]*g[l]*(q.T*L[k][l]*E*q)[0]/2 for k,l in pairs}
print("off-shell q^2 coefficient of Mbar in s C, undotted:",act(M,L))
print("off-shell q^2 coefficient of Mbar in s C, dotted:",act(M,R))
assert act(M,L)==s.Matrix([[0,s.Rational(1,2)],[0,0]])
assert act(M,R)==s.zeros(2)
for j in range(31):
    # W_j -> X_j containing at least one 2, and bar X_j -> bar W_{j+1} likewise
    r1=(j+4)*(j+1)
    r2=(j+1)*(j+5)
    assert (j+5)*(j+1)-r1==j+1
    assert (j+2)*(j+5)-r2==j+5
    if j in (0,1,2,3,10,30):
        print("order",j,"two ranks",r1,r2,"surviving X and next bar W",j+1,j+5)
