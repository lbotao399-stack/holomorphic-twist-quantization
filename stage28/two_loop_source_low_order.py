#!/usr/bin/env python3
"""Lowest-coupling ordinary source counterterms for the completed f^3.

Keep the original vector and Majorana tensors.  This packet concerns the
ordinary source counterterm, not the evanescent Ward source.  It proves
its g^0 and g^1 coefficients vanish through one rigid supersymmetry
ghost, including the original antifield vertices and gauge-fixing mixing.
"""
from __future__ import annotations

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'stage25'))
import conventions as CV


def pairings(slots, fields):
    if not slots:
        yield []
        return
    first, rest = slots[0], slots[1:]
    for j, other in enumerate(rest):
        a, b = fields[first], fields[other]
        if not (a == b and a in {'V', 'L', 'D'} or {a, b} == {'c', 'cb'}):
            continue
        for tail in pairings(rest[:j] + rest[j + 1:], fields):
            yield [(first, other), *tail]


def connected(number, lines, omitted=None):
    neighbours = {i: set() for i in range(number)}
    for i, (a, b) in enumerate(lines):
        if i != omitted:
            neighbours[a[0]].add(b[0])
            neighbours[b[0]].add(a[0])
    reached, queue = {0}, [0]
    while queue:
        for item in neighbours[queue.pop()]:
            if item not in reached:
                reached.add(item)
                queue.append(item)
    return len(reached) == number


def census(vertices):
    fields = {(i, j): field for i, row in enumerate(vertices) for j, field in enumerate(row)}
    result = Counter()
    for external in itertools.combinations(fields, 2):
        if any(field.endswith('_antifield') and slot not in external
               for slot, field in fields.items()):
            continue
        remaining = [slot for slot in fields if slot not in external]
        for lines in pairings(remaining, fields):
            if len(lines) - len(vertices) + 1 != 1:
                continue
            if not connected(len(vertices), lines):
                continue
            if not all(connected(len(vertices), lines, j) for j in range(len(lines))):
                continue
            species = ','.join(sorted(fields[slot] for slot in external))
            topology = 'source_tadpole' if len(vertices) == 1 else 'two_line_bubble'
            result[(species, topology)] += 1
    return [{'external_fields': key[0], 'topology': key[1], 'labelled_attachments': value}
            for key, value in sorted(result.items())]


def sparse(matrix):
    return {'shape': list(matrix.shape), 'unlisted_entries': '0',
            'entries': [[i, j, str(sp.expand(matrix[i, j]))]
                        for i, j in itertools.product(range(matrix.rows), range(matrix.cols))
                        if sp.expand(matrix[i, j]) != 0]}


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    transform = sp.Matrix([
        [-sp.Rational(1, 2) * (CV.SIG[nu][0, 0] * CV.SIG[mu][0, 1]
                               - CV.SIG[nu][0, 1] * CV.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])
    p = sp.Matrix(sp.symbols('p0:4'))
    k = sp.Matrix(sp.symbols('k0:4'))
    a, covariance = sp.symbols('mean_coefficient covariance')
    hp, hk, hq = transform * p, transform * k, transform * (p - k)
    for i, j in itertools.product(range(4), repeat=2):
        check(f'original_curvature_antisymmetry_{i}_{j}', transform[i, j] + transform[j, i] == 0)
        check(f'original_curvature_null_plane_{i}_{j}', (transform.T * transform)[i, j] == 0)
    check('source_transversality', sp.expand(p.dot(hp)) == 0)
    check('different_source_momenta_mutually_null', sp.expand(hk.dot(hq)) == 0)

    # Complete three-vector vertex with all three incoming momenta k,p-k,-p.
    # No source-colour symmetry is used: this is the single full F_ABC tensor.
    cubic = sp.zeros(4, 1)
    for rho, mu, nu in itertools.product(range(4), repeat=3):
        vertex = ((1 if mu == nu else 0) * (2 * k - p)[rho]
                  + (1 if nu == rho else 0) * (2 * p - k)[mu]
                  + (1 if rho == mu else 0) * (-p - k)[nu])
        cubic[rho] += hk[mu] * hq[nu] * vertex
    cubic = cubic.applyfunc(sp.expand)
    for rho in range(4):
        check(f'complete_VVV_bubble_numerator_{rho}',
              sp.expand(cubic[rho] + 2 * k.dot(hp) * hp[rho]) == 0)
        check(f'complete_VVV_integrated_tensor_{rho}',
              sp.expand(cubic[rho].subs({k[i]: a * p[i] for i in range(4)}, simultaneous=True)) == 0)
    check('hatted_external_vector_bubble_zero', sp.expand(hk.dot(hq)) == 0)
    check('unintegrated_VVV_numerator_retained', any(value != 0 for value in cubic))

    # The two-vector original Lambda-antifield supersymmetry vertex is
    # proportional to Sigma^{mu nu} Xi.  Keep its entire 4x4 matrix here.
    antifield_matrix = sp.zeros(4)
    integrated_antifield = sp.zeros(4)
    for mu, nu in itertools.product(range(4), repeat=2):
        sigma = (CV.GAMMA[mu] * CV.GAMMA[nu] - CV.GAMMA[nu] * CV.GAMMA[mu]) / 4
        antifield_matrix += sigma * hk[mu] * hq[nu]
        averaged = a * (1 - a) * hp[mu] * hp[nu] - covariance * (transform * transform.T)[mu, nu]
        integrated_antifield += sigma * averaged
    for i, j in itertools.product(range(4), repeat=2):
        check(f'complete_antifield_bubble_integrated_{i}_{j}', sp.expand(integrated_antifield[i, j]) == 0)
    check('unintegrated_antifield_matrix_retained',
          any(sp.expand(value) != 0 for value in antifield_matrix))

    # The three source-only contraction types, including crossed pairs.
    nonlinear = sp.Matrix([
        [sp.I * (CV.SIG[mu][0, 0] * CV.SIG[nu][0, 1]
                 - CV.SIG[mu][0, 1] * CV.SIG[nu][0, 0]) / 2
         for nu in range(4)] for mu in range(4)])
    check('two_linear_curvatures_tadpole_zero', sp.expand(hk.dot(hk)) == 0)
    check('within_nonlinear_curvature_tadpole_zero', sp.trace(nonlinear) == 0)
    crossed = nonlinear * hk
    for mu in range(4):
        check(f'crossed_nonlinear_linear_tadpole_parity_{mu}',
              sp.expand(crossed[mu] + crossed[mu].subs({k[i]: -k[i] for i in range(4)}, simultaneous=True)) == 0)

    ordinary = [
        ('VVV', ('V', 'V', 'V'), 0),
        ('LambdaLambdaV', ('L', 'L', 'V'), 0),
        ('antighost_V_ghost', ('cb', 'V', 'c'), 0),
        ('V_antifield_gauge', ('V_antifield', 'V', 'c'), 0),
        ('Lambda_antifield_gauge', ('L_antifield', 'L', 'c'), 0),
        ('D_antifield_gauge', ('D_antifield', 'D', 'c'), 0),
        ('ghost_antifield_gauge', ('c_antifield', 'c', 'c'), 0),
        ('Lambda_antifield_supersymmetry', ('L_antifield', 'V', 'V'), 1),
        ('D_antifield_supersymmetry', ('D_antifield', 'V', 'L'), 1),
    ]
    sources = [
        ('three_linear_curvatures', ('V', 'V', 'V'), 0),
        ('one_completed_source_antifield', ('L_antifield', 'V', 'V'), 1),
    ]
    records = []
    for source_name, source_fields, source_xi in sources:
        for name, fields, vertex_xi in ordinary:
            for mixing in (0, 1):
                if source_xi + vertex_xi + mixing > 1:
                    continue
                vertices = [source_fields, fields] + ([('cb', 'L')] if mixing else [])
                rows = census(vertices)
                allowed = (not mixing and
                           ((name == 'VVV') or
                            (source_xi == 0 and name == 'Lambda_antifield_supersymmetry')))
                check(f'complete_species_census_{source_name}_{name}_mix{mixing}', bool(rows) == allowed)
                if rows:
                    check(f'only_full_bubbles_{source_name}_{name}',
                          all(row['topology'] == 'two_line_bubble' for row in rows))
                records.append({'source': source_name, 'action_vertex': name,
                                'gauge_fixing_mixing': bool(mixing),
                                'rigid_ghost_degree': source_xi + vertex_xi + mixing,
                                'one_particle_irreducible_attachments': rows})

    for source_name, fields, xi in [
        ('one_nonlinear_curvature', ('V', 'V', 'V', 'V'), 0),
        ('one_nonlinear_curvature_and_source_antifield', ('L_antifield', 'V', 'V', 'V'), 1),
    ]:
        for mixing in (0, 1):
            if xi + mixing > 1:
                continue
            rows = census([fields] + ([('cb', 'L')] if mixing else []))
            check(f'nonlinear_source_census_{source_name}_mix{mixing}', bool(rows) == (mixing == 0))
            records.append({'source': source_name, 'action_vertex': None,
                            'gauge_fixing_mixing': bool(mixing),
                            'rigid_ghost_degree': xi + mixing,
                            'one_particle_irreducible_attachments': rows})

    check('linear_antifield_action_vertex_cannot_be_in_1PI_graph',
          not connected(2, [((0, 0), (1, 0))], omitted=0))

    return {
        'scope': 'Ordinary one-loop source counterterms of the original completed f^A f^B f^C at coupling g^0 and g^1, through one rigid supersymmetry ghost, vanish as full original tensors. This removes their mixed bracket with a one-loop bulk counterterm at g^3; it does not identify the higher-coupling source/partner forest.',
        'full_momentum_statement': 'The one-loop bubble denominator may depend on all barred and hatted components of its external momentum. Barred covariance still gives the vector integral proportional to the barred external momentum and the rank-two integral a combination of the barred metric and its outer square. No hatted component is set to zero in this argument.',
        'counterterm_statement': 'Every proper one-loop source graph in this coupling/ghost degree is zero before Laurent expansion. Singular, evanescent and finite coefficients at these degrees are consequently zero in the zero-finite-source prescription.',
        'source_word_positions': 'Every position of the nonlinear curvature or completed-source antifield is covered by the same identities, with all original colour labels retained.',
        'unintegrated_VVV_tensor': sparse(cubic),
        'unintegrated_antifield_vertex_matrix': sparse(antifield_matrix),
        'census': records,
        'remaining_source_terms': '(S_d,delta O^(1) at g^2 or higher)-delta P^(1), their evanescent finite terms, and the second-order source/partner counterterms remain to be matched.',
        'check_count': len(checks), 'all_checks_pass': all(checks.values()), 'checks': checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    content = json.dumps(result, indent=2) + '\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == content, 'two_loop_source_low_order.json differs'
    else:
        path.write_text(content)
    print(json.dumps({'check_count': result['check_count'], 'all_checks_pass': result['all_checks_pass']}))


if __name__ == '__main__':
    main()
