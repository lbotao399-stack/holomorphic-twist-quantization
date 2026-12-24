#!/usr/bin/env python3
"""Exact held-out color readout of the independent fixed-kinematics SU(2) tensors."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json
import sympy as S

def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('receipts',type=Path);a.add_argument('out',type=Path)
    p=a.parse_args()
    hashes={}
    def read(n):
        blob=(p.receipts/(n+'.json')).read_bytes()
        hashes[n]=sha256(blob).hexdigest()
        return json.loads(blob)
    base=read('su2-antisymmetric-g5-color-basis')
    mark=read('g5-marked-all-su2-compressed')
    ordinary=read('g5-ordinary-su2-uv')
    tree=read('g5-incoming-vector-su2-uv-bank')
    basis=base['rank6_basis']
    assert len(basis)==15 and all(not eps for eps,_ in basis)
    def row(q):
        return S.Matrix([[prod(int(q[a]==q[b]) for a,b in pairs) for _,pairs in basis]])
    def physical(abtail):
        a,b,*tail=abtail
        if a==b:return S.zeros(1,15)
        c=6-a-b
        s=(-1)**sum(x>y for i,x in enumerate((a,b,c)) for y in (a,b,c)[i+1:])
        return s*row((c,*tail))
    mat=S.Matrix.vstack(*(physical(q) for q in base['physical_rank7_probes']))
    inverse=mat.inv()
    assert mat==S.Matrix(base['projection_matrix']) and inverse==S.Matrix(base['inverse'])
    assert base['physical_rank7_probes']==mark['physical_rank7_probes']==[r['physical_colors'] for r in ordinary['rows']]
    v=lambda x:S.Matrix(list(map(S.sympify,x)))
    vectors=S.Matrix.hstack(v(tree['tree_color_vector_signed_curvature_source']),
                            v(mark['literal_probe_values']),
                            v([r['ordinary_bare_pole_then_explicit_hat'][0] for r in ordinary['rows']]),
                            v([r['ordinary_bare_pole_then_explicit_hat'][1] for r in ordinary['rows']]))
    coeff=(inverse*vectors).applyfunc(S.expand)
    assert list(coeff[:,1])==list(v(mark['literal_rank6_invariant_coefficients']))
    q=(3,1,1,1,2,1,1)
    weights=list(physical(q)*inverse)
    assert [(i,int(w)) for i,w in enumerate(weights) if w]==[(1,1),(3,-1),(4,-1),(7,-1),(12,-1)]
    signed,marked,pole,hat=map(S.expand,physical(q)*coeff)
    assert (signed,marked,pole,hat)==(0,S.Rational(1,8),0,S.Rational(35,96))
    null=0
    relevant=0
    for q6 in product((1,2,3),repeat=6):
        t,m=map(S.expand,row(q6)*coeff[:,:2])
        if not t:
            null+=1
            relevant+=m!=0
    p.out.write_text(json.dumps({'scope':'Color evaluation at the original exterior kinematics, not a new graph integration. Barred target is conditional on direct counterterm audit.',
        'physical_colors':q,'ordered_zero_based_probe_weights':weights,
        'signed_curvature_tree':str(signed),'literal_marked':str(marked),
        'literal_ordinary_bare_pole':str(pole),'literal_ordinary_explicit_hat':str(hat),
        'conditional_literal_barred':str(marked-hat),'adjoint_rank6_coordinates_with_tree_zero':null,
        'adjoint_rank6_coordinates_with_tree_zero_and_marked_nonzero':relevant,
        'input_sha256':hashes},indent=2,default=str)+'\n')
    print(signed,marked,pole,hat,marked-hat,null,relevant)
if __name__=='__main__':main()
