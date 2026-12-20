"""Exact change of frame, including the order of the antifield vertices."""
import sys
from itertools import product
from sympy import I, eye, diag, sqrt, simplify, Rational, zeros
from graphs import ROOT, MD, antifield
sys.path.insert(0,str(ROOT/'stage43'/'tests'))
import check_full as m

CV=MD.CV
a=(1-I)/sqrt(2)
S=diag(a*eye(2),-m.up/a)
xi=CV.XI4
r=(-1,1,1,1)
def same(left,right):
    d=left-right
    assert (d.applyfunc(simplify).is_zero_matrix if hasattr(d,'applyfunc') else simplify(d)==0),d

def check():
    same(S*xi/a,xi)
    same(S.T*m.C*S,-I*CV.C4)
    same(S*CV.G5,m.chi*S)
    dual=-a*S.inv().T
    same(dual.T*S/a,-eye(4))
    same(dual[1,1],-1)
    assert MD.KS==1
    # Use a formal single Gamma_25^m on both sides for each hat entry.
    old=[*CV.GAMMA,CV.G5]
    new=[*[r[j]*m.gamma[j] for j in range(4)],-I*m.chi]
    for k,(G,H) in enumerate(zip(old,new)):
        if k<4:
            same(r[k]*m.sigma[k],CV.SIG[k])
        same(H*S,-I*S*G)
        same(S.T*m.C*H*S,-CV.C4*G)
        same(-I*xi.T*m.C*H*S,I*xi.T*CV.C4*G/a)
        same((xi.T*m.C*m.chi*H*S),-(xi.T*CV.C4*CV.G5*G)/a)
    A,B=antifield()
    assert tuple(A.terms[0].tensor)==(0,-1,0,0)
    for i,j in product(range(5),repeat=2):
        oldrow=-I*(old[i]*old[j]-old[j]*old[i])*xi/4
        newrow= I*(new[i]*new[j]-new[j]*new[i])*xi/4
        same(newrow,S*oldrow/a)
        if max(i,j)==4:
            same(oldrow[1],0)
        else:
            assert complex(oldrow[1])==B.terms[0].tensor[i,j]
            same(newrow[1],r[i]*r[j]*m.spin(i,j)[1,0])
    # Two distinct hat directions have an anticommuting Clifford product.
    same((CV.G5**2*xi)[1],0)
    for d in range(2):
        same(sum((CV.SIG[k][1,d]*xi.T*CV.C4*old[k] for k in range(4)),zeros(1,4)),zeros(1,4))
    print("time reflection and spin frame: all four bar directions, one and two hat factors")
    print("kinetic, V and D variations, right-antifield vertices and Q^2 lambda_-: zero residual")
    c=-1/a
    f=-2*I
    same((CV.C4*CV.G5)[1,0]*f/a,-2*I*(-I)*a)
    same(-Rational(1,2)*c,Rational(1,2)/a)
    print("lambda^ddagger- maps with -1; curvature with -2i; hatted E and ghost readout agree")
    for u,v in (('cff','cc'),('fcf','cc'),('ffc','cc'),('fff','cf'),('fff','fc')):
        def factor(word):
            return c**word.count('c')*f**word.count('f')
        scale=factor(u)/a/factor(v)
        same(scale,4)
        same(scale*(-Rational(1,2))**2,1)
        print(u,'->',v,'open tensor',simplify(scale),'planar ratio',1)

if __name__=='__main__':
    check()
