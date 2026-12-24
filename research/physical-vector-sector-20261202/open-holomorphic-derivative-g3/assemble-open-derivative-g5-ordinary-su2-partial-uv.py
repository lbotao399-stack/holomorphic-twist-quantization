#!/usr/bin/env python3
"""Assemble only independently integrated ordinary UV color packets."""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('banks',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    def read(tag):return json.loads((a.banks/(tag+'.json')).read_text())
    v=read('g5-incoming-vector-su2-uv-bank')
    b=read('g5-bulk-su2-uv')
    o=read('g5-outgoing-su2-uv-full')
    m=read('g5-nonlinear-source-minus-su2-uv')
    probes=b['probes']
    assert probes==o['probes']==[p for p,_ in m['physical_probe_sewings']]
    trees=v['tree_color_vector_signed_curvature_source']
    ratios=list(map(S.sympify,v['literal_total_over_signed_curvature_tree']))
    g=o['literal_pole_then_hat']
    assert S.sympify(trees[0])==2
    rows=[]
    for i,c in enumerate(probes):
        subtotal=[S.expand(ratios[j]*S.sympify(trees[i])
                            +S.sympify(b['literal_pole_and_explicit_hat'][i][j])
                            +S.sympify(m['literal_sum_at_each_probe'][i][j])
                            -sum(S.sympify(g[k][j][i]) for k in ('rigid','gauge'))) for j in range(2)]
        rows.append([c,list(map(str,subtotal))])
    assert rows[0][1][0]=='65/16 + 41*I/16'
    assert rows[1][1]==['0','0']
    fixed=read('g5-color-fixed-ordinary-complete-local-matching')
    known=[fixed[k] for k in ('literal_ordinary_pole','literal_ordinary_explicit_hat')]
    remainder=[str(S.expand(S.sympify(t)-S.sympify(s))) for t,s in zip(known,rows[0][1])]
    assert remainder==['-65/16 - 41*I/16','0']
    a.output.write_text(json.dumps({'scope':'Only pure-vector incoming, explicit minus-source exterior pair, bulk and outgoing. Not complete ordinary Ward amplitudes.',
        'literal_units':'g^5/(4 pi)^2','signs':'incoming plus bulk minus outgoing',
        'omitted':'Incoming rigid pairs, gluino pairs, vector-antifield pairs and triples, all incoming linear mixed/antifield terms, and finite barred channels.',
        'fixed_full_minus_partial_only_as_regression':remainder,
        'pole_and_explicit_hat':rows},indent=1)+'\n')
    print(rows[0],rows[1])
if __name__=='__main__':main()
