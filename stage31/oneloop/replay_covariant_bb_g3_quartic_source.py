#!/usr/bin/env python3
"""Independent simplex check of the affine unmarked bubble numerators."""
import json
from pathlib import Path

import sympy as sp


def main():
    data = json.loads((Path(__file__).parent / 'out/covariant_bb_g3_quartic_source.json').read_text())
    q, b = sp.symbols('q0:4'), sp.symbols('b0:4')
    g = sp.Symbol('g')
    checked = 0
    for row in data['per_bulk_attachment'].values():
        numerator = {tuple(x['fields']): sp.sympify(x['coefficient']) for x in row['ordinary_numerator']}
        actual = {tuple(x['fields']): sp.sympify(x['coefficient']) for x in row['ordinary_log']}
        expected = {}
        for fields, coefficient in numerator.items():
            coefficient = sp.expand(coefficient)
            assert sp.Poly(coefficient, *q, *b).total_degree() <= 1, coefficient
            assert sp.expand(coefficient - coefficient.coeff(g, 3) * g**3) == 0
            integrated = sp.expand(coefficient.subs(dict(zip(q, (p/2 for p in b))), simultaneous=True))
            if integrated:
                expected[fields] = integrated
            checked += 1
        assert expected == actual
        assert not row['ordinary_power']
        for k in ('first', 'second'):
            assert not row[k + '_mark_numerator'] and not row[k + '_mark_finite'] and not row[k + '_mark_power']
    print(f'Checked {checked} affine ordinary numerators and six separately marked nulls.')


if __name__ == '__main__':
    main()
