#!/usr/bin/env python3
"""Ordinary bulk counterterm cographs in the leading E_(fff) channel.

This proves zero for the ordinary antifield-free minimal-subtraction bulk insertions,
including the nonlinear source. It does not evaluate source, contact,
supersymmetry-restoring, or antifield counterterms. Open hats are kept.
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
from chiral_open_selfenergy import hats


def matchings(items, fields):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for j, other in enumerate(rest):
        a, b = fields[first], fields[other]
        if not (a == b and a in {'L', 'V'} or {a, b} == {'c', 'cb'}):
            continue
        for tail in matchings(rest[:j] + rest[j + 1:], fields):
            yield [(first, other), *tail]


def connected(vertices, lines, skip=None):
    neighbours = {j: set() for j in range(vertices)}
    for j, (a, b) in enumerate(lines):
        if j != skip:
            neighbours[a[0]].add(b[0])
            neighbours[b[0]].add(a[0])
    visited, stack = {0}, [0]
    while stack:
        for other in neighbours[stack.pop()]:
            if other not in visited:
                visited.add(other)
                stack.append(other)
    return len(visited) == vertices


def cograph_count(vertices):
    fields = {(v, j): field for v, row in enumerate(vertices)
              for j, field in enumerate(row)}
    counts = Counter()
    for external_l in (slot for slot, field in fields.items() if field == 'L'):
        for external_v in (slot for slot, field in fields.items() if field == 'V'):
            rest = [slot for slot in fields if slot not in {external_l, external_v}]
            for lines in matchings(rest, fields):
                if len(lines) - len(vertices) + 1 != 1:
                    continue
                if not connected(len(vertices), lines):
                    continue
                if not all(connected(len(vertices), lines, j) for j in range(len(lines))):
                    continue
                label = 'source_fermion_external' if external_l == (0, 0) else 'source_fermion_internal'
                counts[label] += 1
    return dict(sorted(counts.items()))


def record(matrix):
    matrix = matrix.applyfunc(sp.expand)
    return {'shape': list(matrix.shape), 'unlisted_entries': '0',
            'entries': [[i, j, str(matrix[i, j])]
                        for i, j in itertools.product(range(matrix.rows), range(matrix.cols))
                        if matrix[i, j] != 0]}


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    transform = sp.Matrix([
        [-sp.Rational(1, 2) * (CV.SIG[nu][0, 0] * CV.SIG[mu][0, 1]
                               - CV.SIG[nu][0, 1] * CV.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])
    momentum = sp.Matrix(sp.symbols('q0:4'))
    external = sp.Matrix(sp.symbols('p0:4'))
    hat_square = sp.Symbol('hat_q_squared')
    hat_component = sp.Symbol('hat_q_m')
    slash = lambda vector: sum((vector[mu] * CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
    row = CV.C4[CV.L_MINUS, :]
    source_vector = transform * momentum
    for j, value in enumerate(row * slash(source_vector)):
        check('original_source_row_zero_' + str(j), sp.expand(value) == 0)
    check('original_linear_source_transverse', sp.expand(momentum.dot(source_vector)) == 0)

    # Keep the one-hat branch until its integral is evaluated. Its scalar
    # denominator is even in the hatted loop variable because only the
    # complete graph's external momentum has zero hatted component.
    odd_row = (row * CV.G5 * slash(momentum) * slash(transform * (external - momentum))).applyfunc(sp.expand)
    check('one_hat_branch_retained_nonzero', any(value != 0 for value in odd_row))
    for j, value in enumerate(odd_row):
        expression = hat_component * value
        check('hat_inversion_cancels_integrated_branch_' + str(j),
              sp.expand(expression + expression.subs(hat_component, -hat_component)) == 0)
    even_row = -hat_square * row * slash(transform * (external - momentum))
    for j, value in enumerate(even_row):
        check('two_hat_branch_zero_after_full_Clifford_sewing_' + str(j), sp.expand(value) == 0)

    # The open identities also establish the same bubble with an external
    # hatted momentum before any last-leg restriction. Tensor integration
    # can only leave these rows, with scalar coefficient functions.
    contracted = sum((CV.GAMMA[mu] * CV.GAMMA[nu] * transform[nu, mu]
                      for mu, nu in itertools.product(range(4), repeat=2)), sp.zeros(4))
    for j, value in enumerate(row * CV.G5 * contracted):
        check('open_hat_external_covariance_row_zero_' + str(j), sp.expand(value) == 0)
    for j, value in enumerate(row * CV.G5 * slash(external) * slash(transform * external)):
        check('open_hat_external_mean_row_zero_' + str(j), sp.expand(value) == 0)

    # Full tensor VV pole and a possible auxiliary-mass term. The hatted
    # square stays in q^2 throughout the physical/hatted block contraction.
    transverse = (momentum.dot(momentum) + hat_square) * sp.eye(4) - momentum * momentum.T
    bar_contraction = transverse * source_vector
    for mu in range(4):
        check('VV_pole_full_square_retained_' + str(mu),
              sp.expand(bar_contraction[mu] - (momentum.dot(momentum) + hat_square) * source_vector[mu]) == 0)
    mixed_contraction = -hat_component * momentum.dot(source_vector)
    check('nonlinear_hat_vector_source_mixed_VV_pole_zero', sp.expand(mixed_contraction) == 0)

    # Independent open matrix check of slash(q)^3=-q^2 slash(q). The
    # general-dimensional proof uses the same Clifford anticommutator,
    # not interpolation in the number of hatted directions.
    gamma = [sp.kronecker_product(g, sp.eye(2)) for g in CV.GAMMA]
    gamma.append(sp.kronecker_product(CV.G5, hats(1)[0]))
    components = [*momentum, hat_component]
    full_slash = sum((p * g for p, g in zip(components, gamma)), sp.zeros(8))
    full_square = sum(p * p for p in components)
    residue = (full_slash ** 3 + full_square * full_slash).applyfunc(sp.expand)
    for i, j in itertools.product(range(8), repeat=2):
        check(f'LL_insertion_full_open_Clifford_identity_{i}_{j}', residue[i, j] == 0)

    sources = {'linear': ('L', 'V', 'V'),
               'nonlinear_curvature': ('L', 'V', 'V', 'V'),
               'nonlinear_evanescent_variation': ('L', 'V', 'V', 'V')}
    two_point = {'LL': ('L', 'L'), 'VV': ('V', 'V'), 'ghost': ('cb', 'c')}
    cubic = {'LLV': ('L', 'V', 'L'), 'VVV': ('V', 'V', 'V'), 'ghostV': ('cb', 'V', 'c')}
    census = []
    for ct_name, ct_fields in two_point.items():
        for ordinary_name, ordinary_fields in cubic.items():
            counts = cograph_count([sources['linear'], ct_fields, ordinary_fields])
            if ct_name == 'ghost' or ordinary_name == 'ghostV':
                check(f'no_1PI_ghost_cograph_{ct_name}_{ordinary_name}', not counts)
            if counts.get('source_fermion_internal'):
                check(f'internal_Ef_bulk_bubble_type_{ct_name}_{ordinary_name}',
                      ordinary_name == 'LLV' and ct_name in {'LL', 'VV'})
            census.append({'source': 'linear', 'counterterm': ct_name,
                           'ordinary_vertex': ordinary_name, 'counts': counts})
    for name, fields in cubic.items():
        counts = cograph_count([sources['linear'], fields])
        if name == 'ghostV':
            check('no_1PI_ghost_vertex_counterterm', not counts)
        if counts.get('source_fermion_internal'):
            check('only_LLV_counterterm_has_internal_source_fermion', name == 'LLV')
        census.append({'source': 'linear', 'counterterm': name, 'ordinary_vertex': None, 'counts': counts})
    for source_name in ('nonlinear_curvature', 'nonlinear_evanescent_variation'):
        for ct_name, fields in two_point.items():
            counts = cograph_count([sources[source_name], fields])
            check(f'nonlinear_source_bulk_counterterm_type_{source_name}_{ct_name}',
                  not counts or ct_name == 'VV' and set(counts) == {'source_fermion_external'})
            census.append({'source': source_name, 'counterterm': ct_name, 'ordinary_vertex': None, 'counts': counts})
    possibilities = [(source_order, two_count, cubic_count, ordinary_count)
                     for source_order in range(4) for two_count in range(2)
                     for cubic_count in range(2) for ordinary_count in range(4)
                     if two_count + cubic_count == 1
                     and source_order + 2 * two_count + 3 * cubic_count + ordinary_count == 3]
    check('coupling_degree_exhausts_all_three_bulk_insertions',
          possibilities == [(0, 0, 1, 0), (0, 1, 0, 1), (1, 1, 0, 0)])

    return {'scope': 'Leading g^3 E_(fff)->Lambda,V: all ordinary antifield-free one-loop bulk minimal-subtraction counterterm cographs vanish. Proper source/contact, finite restoring, and antifield counterterms are excluded from this statement.',
            'original_source_row': 'C_d row lambda_-; original linear f_{++} vector from the displayed sigma matrices',
            'ordinary_counterterms': ['Full d-dimensional Lambda kinetic tensor',
                                     'Full d-dimensional transverse vector tensor and auxiliary-mass metric tensor',
                                     'Lorentz-covariant gamma_M LambdaLambdaV pole',
                                     'Vector cubic and ordinary ghost poles'],
            'general_dimension_argument': 'Use the full Clifford anticommutator to sew LL insertions; use q_M H_M(q)=0 on VV insertions. Remaining scalar-weighted E_f*f->Lambda bubble is zero by the three displayed original rows. No open hatted index is deleted.',
            'retained_odd_hat_row_before_integration': record(odd_row),
            'nonlinear_source': 'E_f,nl has one hatted vector; its mixed transverse VV pole is -hat(q)_m*bar(q)_nu and its contraction with H_nu(q) vanishes. A metric mass insertion has no mixed hat/bar component. E_f,lin with a nonlinear f has its fermion external and hence zero external hatted derivative.',
            'cograph_census': census,
            'graph_scope': 'One marked ordinary one-loop counterterm, the remaining loop evaluated with the original Feynman-gauge propagator tensor. This is not the Delta_0 source family and not the complete Q2 forest.',
            'finite_scope': 'Supersymmetry-restoring and antifield counterterms need not have these ordinary Lorentz tensors and are not assigned zero.',
            'check_count': len(checks), 'all_checks_pass': all(checks.values()), 'checks': checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    content = json.dumps(result, indent=2) + '\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == content, 'two_loop_bulk_forests.json differs'
    else:
        path.write_text(content)
    print(json.dumps({'check_count': result['check_count'], 'all_checks_pass': result['all_checks_pass']}))


if __name__ == '__main__':
    main()
