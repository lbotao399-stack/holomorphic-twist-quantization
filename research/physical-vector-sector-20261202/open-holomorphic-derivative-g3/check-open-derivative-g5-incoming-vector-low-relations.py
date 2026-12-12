#!/usr/bin/env python3
"""Compare the independently integrated highest-power incoming vector source words."""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import json
import sympy as S

def main():
    p=ArgumentParser()
    for n in ('basis','input','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    basis=json.loads(a.basis.read_text())
    inp=json.loads(a.input.read_text())
    points=inp['probes']
    assert points==basis['physical_rank7_probes'] and len(points)==15
    got={(tuple(c),k,g,w):tuple(map(S.sympify,v)) for c,k,g,w,_,v in inp['rows']}
    invariant=[]
    for c in map(tuple,points):
        p,h=got[c,'connection',3,'cc']
        q,e=got[c,'connection',3,'q']
        z=got[c,'partial',3,'q']
        assert q+2*p==0 and 3*h+p==0 and e==0 and list(z)==[0,0],c
        invariant.append(p)
    mat=S.Matrix(basis['projection_matrix'])
    coeff=S.Matrix(basis['inverse'])*S.Matrix(invariant)
    assert mat*coeff==S.Matrix(invariant)
    j={'scope':'Fixed external polarizations; three independently integrated incoming pure-vector words only. Coefficients in signed curvature source normalization; divide by -4 for the literal insertion.',
       'exact_coordinate_identities':75,
       'rank6_invariant_coefficients_of_connection_double_cubic_pole':list(map(str,coeff)),
       'consequences':{'connection_quartic_pole':'minus twice the double-cubic pole',
         'connection_double_cubic_explicit_hatted_finite':'minus one third of its pole',
         'connection_quartic_explicit_hatted_finite':'zero','partial_quartic_both':'zero'},
       'input_sha256':sha256(a.input.read_bytes()).hexdigest()}
    a.output.write_text(json.dumps(j,indent=1)+'\n')
    print(j,flush=True)
if __name__=='__main__':main()
