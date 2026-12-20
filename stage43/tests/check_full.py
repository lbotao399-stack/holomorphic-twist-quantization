"""Supertranslation, weight and hatted triangle checks in the Paper I frame."""
from itertools import product, permutations, combinations, combinations_with_replacement
from sympy import Matrix, diag, eye, zeros, I, sqrt, Rational, symbols, expand
from sympy.physics.matrices import msigma

up=Matrix([[0,1],[-1,0]])
down=-up
C=diag(up,down)
sigma=[I*eye(2)]+[msigma(i) for i in (1,2,3)]
gamma=[-I*Matrix.vstack(Matrix.hstack(zeros(2),s),
                        Matrix.hstack(up*s.T*up.T,zeros(2))) for s in sigma]
chi=diag(1,1,-1,-1)
directions=range(4)
def spin(i,j):
    return -I*(gamma[i]*gamma[j]-gamma[j]*gamma[i])/4

def eps(indices):
    if len(set(indices))!=len(indices):
        return 0
    return (-1)**sum(x>y for x,y in combinations(indices,2))

def free():
    for i,j in product(directions,repeat=2):
        assert gamma[i]*gamma[j]+gamma[j]*gamma[i]==2*(i==j)*eye(4)
        assert (C*gamma[i]).T==C*gamma[i]
    for i,j,k,l in product(directions,repeat=4):
        assert (chi*gamma[i]*gamma[j]*gamma[k]*gamma[l]).trace()==-4*eps([i,j,k,l])
    print("Clifford and gamma_5 trace, 16 and 256 ordered slots")
    # Coefficients are independent commuting variables. d[i] is the symbol
    # of a derivative, i q_i in the Fourier convention.
    x=Matrix(symbols("xi0:2"))
    y=Matrix(symbols("xib0:2"))
    z=Matrix.vstack(down*x,-y)
    d=Matrix(symbols("d0:4"))
    v=Matrix([(z.T*C*G*z)[0] for G in gamma])
    assert all(expand(v[i]+2*I*(x.T*sigma[i]*y)[0])==0 for i in directions)
    print("bar xi gamma^mu xi = -2 i xi sigma^mu bar xi, every component")
    # V, lambda, D, c, c', B', phi, psi, F, barphi, barpsi, barF
    M=zeros(20)
    for i in directions:
        M[i,9]=-d[i]
        M[i,4:8]=-I*z.T*C*gamma[i]
        M[4:8,i]=-2*sum((spin(j,i)*d[j]*z for j in directions),zeros(4,1))
        M[8,4:8]+=z.T*C*chi*gamma[i]*d[i]
    M[4:8,8]=chi*z
    M[9,0:4]=v.T
    M[10,11]=1
    M[11,10]=-v.dot(d)
    p=sum((s*k for s,k in zip(sigma,d)),zeros(2))
    for j,epsilon,K,L in ((12,-I,x,p*y),(16,I,y,p.T*x)):
        M[j,j+1:j+3]=epsilon*sqrt(2)*K.T
        M[j+1:j+3,j+3]=-I*sqrt(2)*down*K
        M[j+1:j+3,j]=sqrt(2)*epsilon/I*L
        M[j+3,j+1:j+3]=sqrt(2)*(up*L).T
    assert (M*M+v.dot(d)*eye(20)).applyfunc(expand)==zeros(20)
    print("free off-shell square on 20 components including c and nonminimal pair: zero residual")
    assert expand((M*M)[9,9]-v.dot(d))!=0
    print("opposite translation sign control on c: nonzero, -2 (bar xi gamma^mu xi) d_mu c")
    # Exchange the spin spaces with sigma^mu -> (sigma^mu)^T.
    # On the original spinor column this swaps lambda_a and barlambda_dot a.
    P=eye(20)
    P[2,2]=-1
    P[8,8]=-1
    P[4:8,4:8]=zeros(4)
    P[4:6,6:8]=-down
    P[6:8,4:6]=-up
    P[12:20,12:20]=zeros(8)
    P[12:16,16:20]=P[16:20,12:16]=diag(1,-1,-1,-1)
    assert P*P==eye(20)
    assert (P*M*P-M.xreplace({x[0]:y[0],x[1]:y[1],y[0]:x[0],y[1]:x[1],d[2]:-d[2]})).applyfunc(expand)==zeros(20)
    print("orientation reversal and chirality exchange intertwine all 20 components")
    # Pure chiral specialization in s09:eq:var
    m=M.subs({x[0]:0,x[1]:1,y[0]:0,y[1]:0})
    assert m[12,14]==-I*sqrt(2) and m[13,15]==I*sqrt(2)
    assert m[17:19,16]==sqrt(2)*p.T[:,1]
    assert m[19,17:19]==-sqrt(2)*p[1,:]*up
    print("chiral specialization of both matter multiplets")


def weights():
    # r_I=2/3. For unequal r the analytic bound is in MATCHING.
    out=[]
    for c,b,f,p,w,j,h in product(range(7),range(4),range(5),range(4),range(4),range(3),range(6)):
        if c+b+f+p==0:
            continue
        k3=3*c+2*f+p+6*w-3*j
        if k3 not in (-6,-3,0,3):
            continue
        if 6*b+2*f+4*p+3*h-3*j!=0:
            continue
        if 3*c+6*b+4*f+5*p+6*w+3*h!=12+k3:
            continue
        if (j+h)%2:
            continue
        out.append((k3//3,c,b,f,p,w,j,h))
    assert {t[-2] for t in out}=={2}
    # h=2, c=1,2 integrate to zero. c=3 is the anomaly.
    out=[t for t in out if t[-1]==0 or t[1]>=3]
    assert sorted(out)==[
        (-2,0,1,0,0,0,2,0),
        (-1,0,0,1,1,0,2,0),(-1,1,1,0,0,0,2,0),
        (0,0,0,3,0,0,2,0),(0,0,1,0,0,1,2,0),
        (0,1,0,1,1,0,2,0),(0,2,1,0,0,0,2,0),
        (1,0,0,1,1,1,2,0),(1,1,0,3,0,0,2,0),(1,1,1,0,0,1,2,0),
        (1,2,0,1,1,0,2,0),(1,3,0,0,0,0,2,2),(1,3,1,0,0,0,2,0)]
    print("free integrated retained cohomology, counts (c,b,gamma,beta,w,j,d_plus)")
    for k in range(-2,2):
        print(k,sorted(t[1:] for t in out if t[0]==k))
    # A chain of any number of massless irrelevant couplings cannot supply
    # a field-free term of form-degree p at total ghost 6.
    allowed=[]
    for p,nw,na,nxi in product(range(5),range(4),range(5),range(7)):
        if 2*nw+na+nxi!=6 or na!=p:
            continue
        if 2*na+nxi<=0:
            allowed.append((p,nw,na,nxi))
    assert allowed==[(0,3,0,0)]
    print("constant descent candidates (form, w, translation, SUSY)",allowed)

if __name__=='__main__':
    free()
    weights()
