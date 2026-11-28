#!/usr/bin/env python3
"""Open both original matter indices of the exact BMHV source triangles.

The source coefficient is an arbitrary matrix of polynomial spectators.
Every matrix word, original spinor entry and first external-momentum
coefficient is retained.  No cyclic trace identity is available or used.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path

import sympy as sp

import chiral_backend as C
from chiral_konishi import accumulate, serialize

HERE = Path(__file__).resolve().parent
WORDS = tuple((order, first, second)
              for order in ('AB', 'BA') for first in (False, True) for second in (False, True))


def word_name(word):
    order, first, second = word
    return 'rho_' + order[0] + ('^T' if first else '') + '*rho_' + order[1] + ('^T' if second else '')


class OpenColourRing(C.M.MatterRing):
    def __init__(self, word, emax):
        super().__init__(C.E.Model, C.FirstJetEngine(2, emax))
        self.word = word
        self.contractions = set()

    def colour(self, terms, line_pairs, assign, externals):
        names = {}
        for j, (a, b) in enumerate(line_pairs):
            names[a] = names[b] = 'e' + str(j)
        for slot, external in assign.items():
            names[slot] = externals[external][2]
        matrices, deltas, source = [], [], None
        for vi, term in enumerate(terms):
            local = {slot.col: names[(vi, si)] for si, slot in enumerate(term.slots)}
            for item in term.colour:
                mapped = tuple(local.get(x, x) for x in item[1:])
                if item[0] == 'd':
                    deltas.append(mapped)
                elif item[0] == 'source_derivative':
                    assert source is None
                    source = mapped
                else:
                    assert item[0] in ('T', 'V', 'A')
                    matrices.append((item[0],) + mapped)
        parents = {}
        def find(value):
            while value in parents:
                value = parents[value]
            return value
        for a, b in deltas:
            a, b = find(a), find(b)
            if a != b:
                parents[a] = b
        assert source is not None and len(matrices) == 2
        start, end = map(find, source)
        matrices = [(kind, find(gauge), find(row), find(col)) for kind, gauge, row, col in matrices]
        assert {matrix[1] for matrix in matrices} == {'A', 'B'}
        expansion = {'T': [(1, False)],
                     'V': [(sp.Rational(1, 2), False), (-sp.Rational(1, 2), True)],
                     'A': [(sp.Rational(1, 2), False), (sp.Rational(1, 2), True)]}
        coefficients = defaultdict(lambda: sp.Integer(0))
        for first, second in itertools.product(expansion[matrices[0][0]], expansion[matrices[1][0]]):
            edges = []
            coefficient = 1
            for matrix, (factor, transposed) in zip(matrices, (first, second)):
                _, gauge, row, col = matrix
                if transposed:
                    row, col = col, row
                edges.append((gauge, row, col))
                coefficient *= factor
            remaining, current, letters, transposes = list(edges), start, [], []
            while remaining:
                adjacent = [(i, edge) for i, edge in enumerate(remaining) if current in edge[1:]]
                assert len(adjacent) == 1, (source, matrices, remaining)
                index, (gauge, row, col) = adjacent[0]
                reverse = current == col
                letters.append(gauge)
                transposes.append(reverse)
                current = row if reverse else col
                remaining.pop(index)
            assert current == end
            word = (''.join(letters), *transposes)
            assert word in WORDS
            coefficients[word] += coefficient
        self.contractions.add(tuple((kind, gauge, row == start, col == end)
                                    for kind, gauge, row, col in matrices))
        coefficient = coefficients[self.word]
        return None if coefficient == 0 else (C.E.QQ_I.from_sympy(coefficient), word_name(self.word))


def calculate(kind, component):
    source = C.source(component)
    # The first endpoint is the original matter-fermion representation
    # index i; the second is the original barred-scalar index j.
    source.terms[0].colour = [('source_derivative', 'y', 'x')]
    defect = C.supersymmetry_defect() if kind == 'susy' else C.gauge_defect()
    yukawa = C.yukawa_bar()
    external = [('L', 0, 'A'), ('L', 1, 'B')] if kind == 'susy' else [('c', 0, 'A'), ('L', 1, 'B')]
    shape = (4, 4) if kind == 'susy' else (4,)
    total, enumerated = {}, []
    for word in WORDS:
        ring = OpenColourRing(word, int(kind == 'gauge'))
        for sequence in ((defect, yukawa), (yukawa, defect)):
            local = {}
            accumulate(local, ring.run(source, list(sequence), external, order=2))
            accumulate(total, local, weight=1)
        enumerated.append({'word': word_name(word), 'angular_half_ranks': sorted(ring.E.uv_degrees_seen),
                           'directed_index_patterns': len(ring.contractions)})
    result = serialize(total, shape)
    assert all(entry['pole'] == '0' for row in result for entry in row['entries'])
    return {'kind': kind, 'original_source_component': component,
            'units': 'sqrt(2)*g^2/(16*pi^2)',
            'source_index_coefficient': 'partial barh_i / partial barphi_j',
            'matrix_word_indices': '(word)^i_j; no trace or transpose identification',
            'source_first_Ward_sign': -1,
            'enumeration': enumerated, 'complete_output': result}


def certificate():
    results = [calculate(kind, component)
               for kind, component in itertools.product(('susy', 'gauge'), (0, 1))]
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name
    zero_powers = (0,) * 8
    for row in results:
        lookup = {(entry['colour'], tuple(entry['external_momentum_powers'])):
                  {tuple(value['index']): sp.sympify(value['finite']) for value in entry['entries']}
                  for entry in row['complete_output']}
        component, kind = row['original_source_component'], row['kind']
        if kind == 'susy':
            for word, spinor, other in itertools.product(WORDS, range(4), range(4)):
                target = (sp.I * C.CV.EPS_UP[spinor - 2, other - 2]
                          if component == 0 and spinor >= 2 and other >= 2
                          and word in (('AB', True, False), ('BA', True, False)) else 0)
                actual = lookup.get((word_name(word), zero_powers), {}).get((spinor, other), 0)
                check(f'susy_{component}_{word_name(word)}_{spinor}_{other}', actual == target)
        else:
            for word, leg, mu, spinor in itertools.product(WORDS, range(2), range(4), range(4)):
                powers = [0] * 8
                powers[4 * leg + mu] = 1
                target = (sp.I / 2 * (sp.eye(4)[component, :] * C.CV.GAMMA[mu] * sp.diag(0, 0, 1, 1))[spinor]
                          if leg == 0 and word in (('AB', False, False), ('AB', True, False)) else 0)
                actual = lookup.get((word_name(word), tuple(powers)), {}).get((spinor,), 0)
                check(f'gauge_{component}_{word_name(word)}_{leg}_{mu}_{spinor}', actual == target)
        check(f'no_ordinary_pole_{kind}_{component}',
              all(value['pole'] == '0' for entry in row['complete_output'] for value in entry['entries']))
    return {'title': 'Original BMHV matter triangles with both source colour indices open',
            'arithmetic': 'Exact QQ(i)[n], all directed matrix words and original tensor entries',
            'results': results, 'check_count': len(checks), 'all_checks_pass': all(checks.values()),
            'checks': checks,
            'scope': 'Exact direct supersymmetry and ordinary-BRST triangles. Applying them to a nonlinear source additionally requires the completed-source, partner, bridge and spectator census described separately.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    content = json.dumps(result, indent=2) + '\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == content, 'chiral_open_colour.json differs'
    else:
        path.write_text(content)
    print(json.dumps({'check_count': result['check_count'], 'all_checks_pass': result['all_checks_pass']}))


if __name__ == '__main__':
    main()
