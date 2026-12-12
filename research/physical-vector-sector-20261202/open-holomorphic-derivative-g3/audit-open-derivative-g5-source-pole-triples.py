#!/usr/bin/env python3
"""Cross-check distinct strict-barred subtraction slots without marked amplitudes."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sympy as S

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('banks',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    hashes={}
    def read(name):
        raw=(args.banks/(name+'.json')).read_bytes()
        hashes[name]=sha256(raw).hexdigest()
        return json.loads(raw)
    v=read('g5-incoming-vector-su2-uv-bank')
    m=read('g5-nonlinear-source-minus-su2-uv')
    o=read('g5-outgoing-su2-uv-full')
    b=read('g5-bulk-action-counterterm-all-su2')
    a=read('g5-ordinary-su2-uv')
    assert o['probes']==[p for p,_ in m['physical_probe_sewings']]==[r['physical_colors'] for r in b['rows']]
    q=S.sympify
    vector_ratio=q(v['literal_total_over_signed_curvature_tree'][0])
    rows=[]
    for i,c in enumerate(o['probes']):
        # Minimal local source subtractions use the opposites of their
        # own independently computed poles, not a Ward-derived residue.
        resolved_in=vector_ratio*q(v['tree_color_vector_signed_curvature_source'][i])
        nonlinear_in=q(m['literal_sum_at_each_probe'][i][0])
        assert a['rows'][i]['physical_colors']==c
        nonlinear_in+=q(a['rows'][i]['rigid_minus_pole_then_hat'][0])
        outgoing=sum(q(o['literal_pole_then_hat'][part][0][i]) for part in ('rigid','gauge'))
        action=q(b['rows'][i]['literal_action_pole'])
        row=list(map(S.expand,[-resolved_in-nonlinear_in,action,outgoing]))
        assert S.expand(sum(row))==0,(c,row)
        rows.append(row)
    matrix=S.Matrix(rows)
    assert matrix.nullspace()==[S.ones(3,1)]
    # A complex witness establishes rank two even before imposing real lifts.
    assert matrix.extract([0,2],[0,1]).det()!=0
    out={'scope':'Strict-barred signed projected subtraction coefficients, not finite source-partner matching.',
         'columns':['incoming source subtraction','independent action counterterm','minus outgoing source subtraction'],
         'units':'g^5/[(4 pi)^2 epsilon]',
         'inputs_sha256':hashes, 'rank':2,'common_lift_null_vector':[1,1,1],
         'rank_two_minor_first_and_third_probe':str(matrix.extract([0,2],[0,1]).det()),
         'rows':[[c,list(map(str,r))] for c,r in zip(o['probes'],rows)]}
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print(out['rows'][0],out['rows'][2],out['rank_two_minor_first_and_third_probe'])
if __name__=='__main__':
    main()
