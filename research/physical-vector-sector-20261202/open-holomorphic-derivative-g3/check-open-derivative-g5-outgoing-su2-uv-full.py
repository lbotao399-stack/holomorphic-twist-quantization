#!/usr/bin/env python3
"""Check the full angular outgoing bank and reconstruct its 15 invariant coefficients."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sympy as S

def main():
    p=ArgumentParser()
    for n in ('basis','bank','ledger','out'):p.add_argument(n,type=Path)
    a=p.parse_args()
    bank=json.loads(a.bank.read_text())
    base=json.loads(a.basis.read_text())
    led=json.loads(a.ledger.read_text())
    assert bank['probes']==base['physical_rank7_probes']
    inv=S.Matrix(base['inverse']); m=S.Matrix(base['projection_matrix'])
    assert inv*m==S.eye(15)==m*inv
    probes=bank['probes']; key=probes.index([1,2,1,2,3,1,2])
    rows={(f,tuple(w),o,n):[list(map(S.sympify,r)) for r in v] for (f,w,o,n),*v in bank['rows']}
    assert len(rows)==83 and bank['fixed_probe_checks']==166
    counts=Counter((f,len(w)+1) for f,w,o,n in rows)
    reverse=[]
    for q,v in sorted(rows.items()):
        f,w,o,n=q
        r=(f,w[::-1],o,n)
        if q<r and r in rows:
            assert rows[r]==v,(q,r,v,rows[r])
            reverse.append([q,r])
    exact={}
    for family in ('rigid','gauge'):
        sums=[S.Matrix([S.expand(-sum((row[j][i] for q,row in rows.items() if q[0]==family),S.S.Zero)/4)
                       for i in range(15)]) for j in (0,1)]
        assert [list(map(S.sympify,r)) for r in bank['literal_pole_then_hat'][family]]==[list(r) for r in sums]
        assert sums[0][key]==S.sympify(led['ordinary_'+family+'_outgoing_pole'])
        coeff=[inv*r for r in sums]
        assert all(m*c==r for c,r in zip(coeff,sums))
        exact[family]={'historic_probe':list(map(str,(r[key] for r in sums))),
                       'literal_pole_then_explicit_hatted_rank6_invariant_coefficients':[list(map(str,c)) for c in coeff]}
    o={'scope':'Both ultraviolet outgoing partners at all independent SU(2) colors, fixed kinematics and polarizations. Literal g^5/(4 pi)^2 before the outgoing minus sign. Not the full Ward sum.',
       'exact_original_fixed_color_comparisons':bank['fixed_probe_checks'],
       'exact_reflected_pairs':reverse,'exact_reflected_complex_coordinates':len(reverse)*30,
       'counts_by_family_and_original_internal_lines':[[f,n,v] for (f,n),v in sorted(counts.items())],
       'rank6_basis_after_two_input_color_bracket':base['rank6_basis'],
       'family_results':exact,'bank_sha256':sha256(a.bank.read_bytes()).hexdigest()}
    a.out.write_text(json.dumps(o,indent=1)+'\n')
    print({k:v for k,v in o.items() if k not in ('exact_reflected_pairs','rank6_basis_after_two_input_color_bracket','family_results')},flush=True)
if __name__=='__main__':main()
