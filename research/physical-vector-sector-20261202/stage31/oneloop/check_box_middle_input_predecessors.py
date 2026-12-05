#!/usr/bin/env python3
"""Assemble the ordinary UV variation from the complete middle-slot preimage."""
import json
import sympy as sp
from covariant_bb_g3_quadratic_source_box import BoxModes, B, C, E

names=('V1','V2','D','lambda_+^ddagger','lambda_-^ddagger')
md=BoxModes()
columns,_=md.lifted(E.DATA,'M',['p2'])
target=md.gen('bar_lambda_dot-','p2')
actual={md.describe((v,))[0][:-4]:col[target].sym()
        for v,col in columns.items() if target in col}
assert set(actual)==set(names)
reports={}
total=0
for field in names:
    report=json.loads((E.OUT/f'physical_bb_g3_V1_{field}_V0_input_log.json').read_text())
    assert report['input_fields']==['V1(p1)',field+'(p2)','V0(p3)']
    value=sp.sympify(report['input_log_sum'])
    term=sp.expand(actual[field]*value)
    assert term==sp.expand(sp.sympify(report['free_BV_variation_from_this_precursor']))
    if field in ('D','lambda_+^ddagger'):
        assert all(sp.sympify(x)==0 for data in report['topology_coefficients'].values() for x in data.values())
    reports[field]=report
    total+=term
assert sp.expand(total+12*E.GSYM**3*(sp.I*B[0]-B[3]))==0
E.dump(E.OUT/'physical_bb_g3_middle_input_predecessors.json',
       {'free_predecessors':actual,'by_precursor':reports,'variation':sp.expand(total)})
print(sp.expand(total))
