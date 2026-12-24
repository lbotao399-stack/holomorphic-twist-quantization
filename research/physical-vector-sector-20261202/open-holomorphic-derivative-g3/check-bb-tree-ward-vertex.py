#!/usr/bin/env python3
"""Check physical cubic Ward vertices at tree level from the component tensors."""
from itertools import permutations,product
from importlib.machinery import SourceFileLoader
from pathlib import Path
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
A=SourceFileLoader("bb_audit",str(d/"audit-bb-plus-and-gauge-antifields.py")).load_module()
B,L,M=A.B,A.L,A.M
sigma=np.array([M.C4@t for t in M.GAM])
# Canonical color order (exterior gluino, exterior vector 1, exterior vector 2).
# Signed real SU(2); two exterior vector transformations differ by a color interchange.
def tree(p,q,V,W,l):
    r=-p-q
    spin=M.QV_bar_spinor()@l
    head=0j
    for a,b,c in permutations(range(3)):
        eps=(b-a)*(c-a)*(c-b)//2
        vv=(spin,V,W)
        mm=(p,q,r)
        head+=-1j*eps*(vv[a]@vv[c])*(mm[a]@vv[b])
    vec=[np.zeros(4,complex),np.zeros(4,complex),np.zeros(4,complex)]
    for j in (0,1):
        w=A.U.jrigid(j).terms[0].tensor
        # Both exterior assignments of V give twice the canonical anticommutator coefficient.
        vec[0][j]=2*V@w@W
        vec[1][j]=2j*q@w@V
        vec[2][j]=2j*r@w@W
    # Cubic gluino gauge action: vary the second ordered odd slot.
    # Canonical f_(lambda,V1,s_lambda(V2))=1, swapped V labels gives -1.
    cubic=-l@np.einsum("m,mij->ij",V,sigma)@vec[2]+l@np.einsum("m,mij->ij",W,sigma)@vec[1]
    # Quadratic gluino Euler from contracted source cancellation.
    quad=l@(1j*np.einsum("m,mij->ij",p,sigma))@vec[0]
    return tuple(map(L.num,(head,cubic,quad)))

def main():
    table=[]
    for h in np.eye(8,dtype=int):
        p,q=h[:4],h[4:]
        for V,W in product(np.eye(4,dtype=int),repeat=2):
            for l in np.eye(4,dtype=int)[2:4]:
                table.append(tree(np.array(p),np.array(q),V,W,l))
    null=S.Matrix(table).nullspace()
    print("row count",len(table),"nonzero",sum(any(r) for r in table),"nullspace",null)
    assert null==[S.Matrix((1,1,1))]
    if null:
        for v in null:
            assert v[0]!=0
            print("relative coefficients",v/v[0])
    # Generator's sign on the shifted antighost follows separately
    # from cancellation of the variation of the gauge-fixing square.
    ext=np.eye(4,dtype=int)
    for q,V,l in product(ext,ext,ext[2:]):
        spin=M.QV_bar_spinor() @ l
        gauge_fix=-(q@V)*(q@spin)
        mix=M.mixing().terms[0].tensor
        mixed=(1j*q@V)*(l@mix@q)
        assert L.num(gauge_fix+mixed)==0,(q,V,l)
    print("Shifted antighost sign: s0 cbar = + div V with engine weight exp(S)")
if __name__=="__main__":
    main()
