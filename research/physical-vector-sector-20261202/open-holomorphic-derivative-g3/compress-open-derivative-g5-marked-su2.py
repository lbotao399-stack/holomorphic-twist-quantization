#!/usr/bin/env python3
"""Reduce the complete fixed-kinematics marked vector to 15 SU(2) tensors."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import sympy as S

def column(basis,colors):
    x,y,z=(colors[j] for j in basis[0]) if basis[0] else (0,0,0)
    e=(y-x)*(z-x)*(z-y)//2 if basis[0] else 1
    return e*int(all(colors[j]==colors[k] for j,k in basis[1]))

def main():
    p=ArgumentParser()
    for n in ('unrestricted','antisymmetric','marked','out'):p.add_argument(n,type=Path)
    a=p.parse_args()
    u=json.loads(a.unrestricted.read_text())['7']
    b=json.loads(a.antisymmetric.read_text())
    m=json.loads(a.marked.read_text())
    assert m['complete'] and m['words']==m['verified_fixed_probe_rows']==157
    assert m['probes']==u['probes'] and b['checked_marked_words']==157
    assert b['exact_marked_antisymmetry_components']==157*3**7
    raw=[S.expand(-sum(S.sympify(row[1][i]) for row in m['rows'])/4)
         for i in range(len(u['probes']))]
    assert list(map(S.sympify,m['probe_values_literal']))==raw
    exact=S.Matrix(u['inverse'])*S.Matrix(raw)
    assert list(map(S.sympify,m['invariant_basis_coefficients_literal']))==list(exact)
    assert raw[m['fixed_probe_index']]==-S.Rational(943,192)-187*S.I/32
    probes=b['physical_rank7_probes']
    values=S.Matrix([[column(t,c) for t in u['basis']] for c in probes])*exact
    coefficients=S.Matrix(b['inverse'])*values
    all_colors=list(product((1,2,3),repeat=7))
    rank7=S.Matrix([[column(t,c) for t in u['basis']] for c in all_colors])
    sign=lambda x,y,z:(y-x)*(z-x)*(z-y)//2
    lifted=S.Matrix([[sum(sign(A,B,c)*column(t,(c,*E)) for c in (1,2,3)) for t in b['rank6_basis']]
                     for A,B,*E in all_colors])
    assert rank7*exact==lifted*coefficients
    def fmt(v):return str(S.expand(v))
    out={'scope':'Full marked primitive in SU(2) at the fixed physical momentum and polarization configuration, not the ordinary Ward sum at all colors.',
         'units':'literal g^5/(4 pi)^2','ordered_words':m['words'],'basis_dimension':len(coefficients),
         'rank6_basis_after_two_input_color_bracket':b['rank6_basis'],'physical_rank7_probes':probes,
         'literal_probe_values':list(map(fmt,values)),
         'literal_rank6_invariant_coefficients':list(map(fmt,coefficients)),
         'exact_full_tensor_component_checks':len(all_colors),
         'exact_marked_antisymmetry_components':b['exact_marked_antisymmetry_components'],
         'input_sha256':{x.name:sha256(x.read_bytes()).hexdigest() for x in (a.unrestricted,a.antisymmetric,a.marked)}}
    a.out.write_text(json.dumps(out,indent=1)+'\n')
    print(out['basis_dimension'],out['literal_rank6_invariant_coefficients'],flush=True)
if __name__=='__main__':main()
