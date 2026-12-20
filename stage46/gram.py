"""Construct the Gram forms using P, K, D and Poincare Ward identities. Then open S."""
import json
from pathlib import Path
import sympy as sp
from math import factorial as fact

here = Path(__file__).resolve().parent
folder = here.parent/'n4'/'engine_w2'/'out.nosync'/'w2'
def read(file):
    return json.loads((folder/(file+'.json')).read_text())

u, L = sp.symbols('u L', real=True)
def cv(x):
    return sp.sympify(x, locals={'log2':0, 'log3':L})
def mat(x):
    return sp.Matrix(cv(x)) if isinstance(x,str) else sp.Matrix([[cv(j) for j in r] for r in x])
def coeff(M):
    return M.applyfunc(lambda x: x.expand().coeff(u))
def tr(M):
    return M.subs(u,0) + u*coeff(M)
def inv(M):
    A = M.subs(u,0).inv()
    return A - u*(A*coeff(M)*A)
def zero(M):
    return tr(M).applyfunc(sp.expand).is_zero_matrix
def printm(label,M):
    print(label, M.applyfunc(sp.expand).tolist())

kern = read("S5_tw2_kern")
bar = read("S5_tw2_qbar")
D_w = read("S5_tw2_d1w")
K1v = read("S4_K1_twist")['K_1 matrices (V_N -> V_{N-1}, B bases)']
K1w = {t.split()[1]:t.split('K1 ')[1] for t in (here/'mixed_k.log').read_text().splitlines() if t.startswith('W ')}
def cols(x,kind,n):
    return mat(list(x[f'{kind} N{n}'].values())).T

def dim(t,n):
    return n+1 if t=='W' else n//2+1
def fold(t,n,k):
    return k if t=='W' else min(k,n-k)
def P(t,n):
    A = sp.zeros(dim(t,n+1),dim(t,n))
    for k in range(A.cols):
        for j in (k,k+1):
            A[fold(t,n+1,j),k] += 1
    return A
def treegram(t,n):
    return sp.diag(*[fact(i)**2*fact(n-i)**2*(8*(n-i+1) if t=='W' else (1+(2*i==n))) for i in range(dim(t,n))])
def D(t,n):
    return mat(D_w[str(n)]['D_1 on W_N']) if t=='W' else cols(kern,'D',n)
def K(t,n):
    A = sp.zeros(dim(t,n-1),dim(t,n))
    for k in range(A.cols):
        if k:
            A[fold(t,n-1,k-1),k] -= 2*k*k
        if k<n:
            A[fold(t,n-1,k),k] -= 2*(n-k)*(n-k+(t=='W'))
    return A + u*mat((K1w if t=='W' else K1v)[str(n)])
theta = sp.Rational(77,24)+L
def Q(n):
    A = sp.zeros(n+1,n//2+1)
    for k in range(A.cols):
        A[k,k] += 2
        A[n-k,k] += 2
    return A + u*(cols(kern,'Q',n) - (theta+L-sp.Rational(79,12))*A)
def Qb(n):
    A = sp.zeros((n+1)//2+1,n+1)
    for k in range(A.cols):
        A[fold('V',n+1,k),k] = 8
    return A + u*(cols(bar,'Qbar',n)-theta*A)
def S(n):
    A = sp.zeros(n//2+1,n+1)
    B = cols(kern,'S',n)
    for k in range(A.cols):
        j = fold('V',n,k)
        A[j,k] = -16*(n-k+1)
        B[j,k] += 16*(theta*(n-k+1)-3*L+sp.Rational(3,2))
    return A + u*B

basis, norm, spin, m = {}, {}, {}, {}
for t,stop in (('V',3),('W',2)):
    for n in range(stop+1):
        g = treegram(t,n)
        assert (g*D(t,n)).is_symmetric()
        B = {}
        if n:
            B = {k: P(t,n-1)*v for k,v in basis[t,n-1].items()}
            C = K(t,n)*P(t,n-1)
            if n>1:
                C -= P(t,n-2)*K(t,n-1)
            assert (coeff(C)+D(t,n-1)).is_zero_matrix, (t,n,C)
            assert C.subs(u,0)==-2*(2*n+(t=='W'))*sp.eye(C.cols)
        if len(B)<dim(t,n):
            if n:
                A = K(t,n)
                v = A.subs(u,0).nullspace()[0]
                v /= v[0]
                dv = A.subs(u,0).col_join(v.T*g).inv()*(-coeff(A)*v).col_join(sp.zeros(1,1))
                assert zero(A*(v+u*dv))
            else:
                v,dv = sp.ones(1),sp.zeros(1)
            B[n] = v+u*dv
            e = (D(t,n)*v)[0]
            assert (D(t,n)*v - e*v).is_zero_matrix
            spin[t,n] = 2+(t=='W')+2*n+u*e/2
            m[t,n] = sp.Symbol('m'+t+str(n))
            norm[t,n] = (v.T*g*v)[0]*(1+u*m[t,n])
            printm('primary '+t+str(n), B[n].T)
        basis[t,n] = B

def form(t,n,l=None):
    # l=None radial, otherwise separated axial reflection form at unit distance.
    radial = l is None
    if radial: l = n
    A,B = basis[t,n],basis[t,l]
    X,Y = map(lambda b:inv(sp.Matrix.hstack(*b.values())),(A,B))
    M = sp.zeros(X.rows,Y.rows)
    for i,k in enumerate(A):
        if k not in B: continue
        j = list(B).index(k)
        r,s = n-k,l-k
        val = fact(r)*sp.rf(spin[t,k],r) if radial else 4**k*(-2)**(r+s)*sp.rf(spin[t,k],r+s)
        M[i,j] = norm[t,k]*val
    G = tr(tr(X.T*M)*Y)
    if radial:
        assert G.subs(u,0)==treegram(t,n)
    return G

# Neither S nor the adjoint equation enters this solve.
conditions = []
for n in range(3):
    for l in range(3):
        Z = tr(Q(n).T*form('W',n,l)+form('V',n,l+1)*Qb(l))
        assert Z.subs(u,0).is_zero_matrix
        conditions += list(coeff(Z))
sol, = sp.solve(conditions,[m['W',k] for k in range(3)],dict=True)
assert len(sol)==3
print('reflection equations',len(conditions),'rank',len(sol))
for k in sorted(sol,key=str):
    print(k,'=',sp.expand(sol[k]))
assert sp.expand(sol[m['W',0]] - m['V',0] - 8*L + sp.Rational(27,4)) == 0
G = {key:form(*key).subs(sol) for key in basis}
for (t,n),g in G.items():
    if n:
        assert zero(P(t,n-1).T*g + G[t,n-1]*K(t,n)/2)
    printm('R '+t+str(n),treegram(t,n).inv()*coeff(g))
for n in range(3):
    residual = tr(Q(n).T*G['W',n]+G['V',n]*S(n))
    printm('Q dagger plus S, N='+str(n),residual)
    assert zero(residual)
    assert not zero(Q(n).T*G['W',n]-G['V',n]*S(n))
    assert not zero(Q(n).T*G['W',n]+G['V',n]*(S(n)+u*S(n).subs(u,0)))
    assert not zero(Q(n).T*treegram('W',n)+treegram('V',n)*S(n))
print('all checks pass including opposite sign, shifted S and omitted Gram correction controls')
