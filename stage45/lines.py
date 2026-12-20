"""Stage 23 line matrices on functions. The first variable has momentum q."""
import sys
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'stage23'))
from manuscript_free import data,Q

t=s.symbols('t')
q2=sum(k*k for k in Q)
reverse={k:-k for k in Q}
def exact(A):
    return A.applyfunc(s.expand)
def rev(A):
    return A.xreplace(reverse)
def check(A):
    assert exact(A).is_zero_matrix,[(i,j,s.factor(v)) for (i,j),v in A.todok().items() if s.expand(v)][:3]

def seg(kind):
    d=data(kind)
    M,P,G=d['M'],d['Pi'],d['G0']
    n=len(d['names'])
    I=s.eye(n)
    Z=I-P
    H=d['GH']
    X=exact(P*G*Z+Z*G*P)
    A=exact(Z*G*Z)
    other=q2*d['h']
    K=s.zeros(n)
    for j in range(n//2):
        K[j,j+n//2]=K[j+n//2,j]=(-1)**(1+d['par'][j])
    signs=s.diag(*[(-1)**j for j in d['par']])
    check(M.T*K+signs*K*rev(M))
    for k,L in enumerate((H+A+(1-t)*X, H+(1-t)*A+t*other)):
        G=exact(L)
        dg=G.diff(t)
        check(M*G+G*M-q2*I)
        check(G**2)
        check(G*dg+dg*G)
        P=exact(-G.T*K)
        B=exact((G*dg).T*K)
        R=-P.diff(t)
        check(P.T-signs*rev(P))
        check(B.T-rev(B))
        # Q and the Wick operators on a quadratic monomial.
        check(M.T*P+signs*P*rev(M)+q2*K)
        check(M.T*B+signs*B*rev(M)+q2*R)
        check(M.T*R+signs*R*rev(M))
        for a in B:
            assert not a.xreplace({q:0 for q in Q})
        yield d,M,G,K,P,B,R

if __name__=='__main__':
    for name in ('chiral','vector'):
        for i,(d,M,G,K,P,B,R) in enumerate(seg(name)):
            print(name,i+1,"columns",M.cols,"nonzero K,P,B,-dotP",
                  [len(A.todok()) for A in (K,P,B,R)])
            print("gauge, graded symmetry and family differential: zero residual")
    d,M,G,K,P,B,R=next(seg('chiral'))
    for index in (4,7,8,10,11):
        print(d['names'][index])
        for tag,A in zip(('K','P','B','-dotP'),(K,P,B,R)):
            print(' ',tag,[(d['names'][j],s.factor(A[index,j])) for j in range(4) if A[index,j]])
    print('M psi_- dual')
    for tag,A in zip(('K','P','B','-dotP'),(K,P,B,R)):
        print(' ',tag,[s.factor(a) for a in (M[:,10].T*A)[:4]])
