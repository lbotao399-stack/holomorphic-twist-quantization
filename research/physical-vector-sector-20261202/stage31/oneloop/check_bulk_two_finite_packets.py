#!/usr/bin/env python3
"""Check a common three-point primitive on two separate bulk projections."""
import json
from pathlib import Path
import sympy as sp

out=Path(__file__).resolve().parent/'out'
rigid=json.loads((out/'physical_bulk_g3_rigid_variations.json').read_text())
gauge=json.loads((out/'physical_bulk_g3_ghost_gaugino_local_variations.json').read_text())
g,L,a=sp.symbols('g log3_2 a')
cr=(a-9*L+sp.Rational(1,2),a-8*L,a-6*L)
cg=(a-8*L,a,a)
v=lambda operands,weights:sp.expand(sum(g*g*w*sp.sympify(t) for w,t in zip(weights,operands)))
assert v(rigid['tree_variations'].values(),cr+(0,))==sp.sympify(rigid['finite'])
assert v(gauge['basis_variations'].values(),cg)==sp.sympify(gauge['target'])
assert not sp.sympify(rigid['power'])
print('Joint primitive coefficients on the two fixed projections:',cr,cg)
