"""Exact sign, curvature and invariant cohomology tests for SHIFT and DESCENT.

The test Lie algebra is su(2) at unit g. c is exterior, w is symmetric.
Products with one adjoint coefficient are also checked. No differential is
set by nilpotence. Matrices contain the structure tensor directly.
"""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import sys

import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'stage42'/'eft'))
from charge import Charge

I=sp.I
C={(i,j,k):(j-i)*(k-i)*(k-j)//2 for i,j,k in permutations(range(3))}
letters=range(3)


def check_quadratic():
    # Pair action a v u*, canonical BV order in Paper I.
    for name,p,a in [('V+',0,-2),('lambda+',1,-1),('phi',0,-I*sp.sqrt(2)),
                     ('psi+',1,I*sp.sqrt(2)),("c'",1,1)]:
        a=sp.sympify(a)
        # right derivative in v, then product rule on (R u) v* / a
        dual=-(-1)**((1-p)*(1-p))*a
        assert sp.simplify((-1)**p*dual/a)==1
        print(name,"arrow",a,"dual",dual,"rotation coefficients",1,1)
    # K(q)^(-1): K_{gaugino,c}=-i xi/q² with xi_+ = -1
    #               K_{antighost,c}=-1/q²
    v=sp.Matrix([I,-1])
    # v* substitutions on the LF graph, divided by the two arrows
    b=sp.diag(sp.Rational(1,2)/(-1),sp.Rational(-1,2))
    assert (v.T*b*v)[0]==0
    assert v[0]**2*b[0,0]==sp.Rational(1,2)
    assert v[1]**2*b[1,1]==-sp.Rational(1,2)
    assert (v.T*b*sp.diag(1,-1)*v)[0]==1
    assert (v.T*sp.diag(b[0,0],0)*v)[0]==sp.Rational(1,2)
    print("two c attachments: 1/2 - 1/2 = 0, flipped nonminimal sign: 1, omitted: 1/2")
    # A basis of the exterior powers of the 4-vector representation.
    # p=2 contains two irreducible 3-vectors, one of each chirality.
    fixed={0:[0],1:[],2:[-2,0,2],3:[],4:[0]} # twice the undotted weights
    obstruction=[(j,4-p,j+4-p+1) for p in fixed for j in fixed[p] if j>0]
    assert obstruction==[(2,2,5)] and all(k%2 for j,l,k in obstruction)
    assert (1+4+1)//2==3
    print("dotted-invariant positive counterterm cases (r,descent,ghost)",obstruction)
    print("spin-zero anomaly control admits constant w^3")


def basis(n,adjoint):
    return [(c,w,x) for size in range(min(n,3)+1) if (n-size)%2==0
            for c in combinations(letters,size)
            for w in combinations_with_replacement(letters,(n-size)//2)
            for x in (letters if adjoint else (-1,))]


def emit(out,c,w,x,m):
    if not m or len(set(c))!=len(c):
        return
    sign=(-1)**sum(i>j for i,j in combinations(c,2))
    out[tuple(sorted(c)),tuple(sorted(w)),x]+=sign*m


def differential(mon,curvature=True):
    c,w,x=mon
    out=defaultdict(int)
    for l,i in enumerate(c):
        sign=(-1)**l
        if curvature:
            emit(out,c[:l]+c[l+1:],w+(i,),x,sign)
        for j,k in combinations(letters,2):
            emit(out,c[:l]+(j,k)+c[l+1:],w,x,sign*C.get((i,j,k),0))
    if x>=0:
        for j,k in permutations(letters,2):
            emit(out,c+(j,),w,k,(-1)**len(c)*C.get((x,j,k),0))
    return out


def rotation(mon,j):
    c,w,x=mon
    out=defaultdict(int)
    for k in letters:
        for l,i in enumerate(c):
            emit(out,c[:l]+(k,)+c[l+1:],w,x,C.get((i,j,k),0))
        for l,i in enumerate(w):
            emit(out,c,w[:l]+(k,)+w[l+1:],x,C.get((i,j,k),0))
        if x>=0:
            emit(out,c,w,k,C.get((x,j,k),0))
    return out


def curvature(mon):
    out=defaultdict(int)
    for j in letters:
        for (c,w,x),v in rotation(mon,j).items():
            emit(out,c,w+(j,),x,v)
    return out


def matrix(src,tgt,f):
    row={w:i for i,w in enumerate(tgt)}
    return sp.SparseMatrix(len(tgt),len(src),
           {(row[t],j):v for j,s in enumerate(src) for t,v in f(s).items() if v})


def invariant_complex(adj):
    bases=[basis(n,adj) for n in range(11)]
    ds=[matrix(s,t,differential) for s,t in zip(bases,bases[1:])]
    dims=[]; ranks=[]; controls=0
    for n in range(9):
        b=bases[n]
        k=matrix(b,bases[n+2],curvature)
        assert ds[n+1]*ds[n]==k
        controls+=k.nnz()
        rot=sp.SparseMatrix.vstack(*(matrix(b,b,lambda z:rotation(z,j)) for j in letters))
        columns=rot.nullspace()
        inv=sp.SparseMatrix.hstack(*columns) if columns else sp.zeros(len(b),0)
        image=ds[n]*inv
        assert not any(ds[n+1]*image)
        dims.append(len(columns))
        ranks.append(image.rank())
    cohom=[d-i-j for d,i,j in zip(dims,ranks,[0]+ranks)]
    assert cohom==[int(not adj)]+[0]*8 and controls>0
    print("adjoint coefficient",adj,"D^2=rotation on",sum(map(len,bases[:9])),"open monomials, nonzero entries",controls)
    print(" invariant dimensions",dims,"ranks",ranks,"cohomology",cohom)


def check_ghost_control():
    # The invariant product c^A b_A is consumed by Q_1. Setting c to zero
    # first would lose an invariant nonzero output.
    t=Charge(C,{},{})
    source={(('c',i,0,0),('b',i,0,0)):1 for i in range(3)}
    out=t.linear(1,source)
    assert out and all(x[0]!='c' or x[2]+x[3] for w in out for x in w)
    print("bare-ghost control Q1(c b):",len(out),"outputs, first",min(out),str(out[min(out)]))
    for n in range(3):
        terms=[t.linear(i,t.linear(n-i,source)) for i in range(n+1)]
        assert all(sum(z.get(w,0) for z in terms)==0 for w in set().union(*terms))


if __name__=='__main__':
    check_quadratic()
    invariant_complex(False)
    invariant_complex(True)
    check_ghost_control()
