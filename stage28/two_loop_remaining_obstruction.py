#!/usr/bin/env python3
"""Exact bounded obstruction to extending the mixed-channel zero theorem.

This enumerates original graphs and open Clifford branches and evaluates
one unintegrated original numerator, retaining every source/output spinor
entry. It does not evaluate a loop integral or assert a nonzero full sum.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import sympy as sp

import two_loop_mixed_run as RUN
import two_loop_mixed_hat_certificate as HAT
import two_loop_mixed_chirality as CHIRALITY
import two_loop_mixed_contraction_order as ORDER

HERE = Path(__file__).resolve().parent
ENGINE = RUN.ENGINE
FV = ENGINE.EXACT.FV
POINT = ((1, 2, -1, 3), (2, -1, 3, 2))
LINES = (((0, 1), (1, 0)), ((0, 2), (2, 0)),
         ((1, 1), (2, 2)), ((1, 2), (3, 0)),
         ((2, 1), (3, 1)))
ASSIGNMENT = (((0, 0), 1), ((3, 2), 0))
KEY = ('Delta0', (0, 0), 0, (0, 1, 1), LINES, ASSIGNMENT)


def original_data(kind, dots):
    product = FV.exact_product
    bars = [FV.spinor_component(2 + dot, colour)
            for dot, colour in zip(dots, 'ABE')]
    gg, delta = ENGINE.EXACT.EX.exact_vertices()
    if kind == 'fbarlambda2':
        source = product(product(FV.f_part('A'), bars[1], 'fb').terms,
                         bars[2], 'fbb')
        evanescent = product(product(FV.E_f('A'), bars[1], 'Efb').terms,
                             bars[2], 'Efbb')
    else:
        assert kind == 'barlambda3'
        source = product(product(bars[0], bars[1], 'bb').terms,
                         bars[2], 'bbb')
        evanescent = ENGINE.B.Vertex('E_bbb', [], 0)
    return {
        'E': (evanescent, ()), 'Delta0': (source, (delta,)),
        'pool': [gg, FV.three_gluon(), ENGINE.EXACT.ghost_gluon(),
                 ENGINE.four_gluon()],
        'family_signs': {'E': 1, 'Delta0': 1 if kind == 'fbarlambda2' else -1}}


def signature(term):
    return ([(slot.f, slot.col, slot.hat, slot.label) for slot in term.slots],
            term.order, term.mom_slots, term.hat_mom, term.bilinears, term.colour)


def certificate():
    checks = {}

    def check(name, value):
        checks[name] = bool(value)
        assert value, name

    cases = {}
    for kind, output, externals in (
        ('fbarlambda2', 'Lambda_V', [('L', 0, 'C'), ('V', 1, 'D')]),
        ('fbarlambda2', 'Lambda_D', [('L', 0, 'C'), ('D', 1, 'D')]),
        ('barlambda3', 'Lambda_Lambda', [('L', 0, 'C'), ('L', 1, 'D')]),
        ('barlambda3', 'V_V', [('V', 0, 'C'), ('V', 1, 'D')]),
        ('barlambda3', 'c_cbar', [('c', 0, 'C'), ('cb', 1, 'D')]),
        ('barlambda3', 'V_D', [('V', 0, 'C'), ('D', 1, 'D')]),
        ('barlambda3', 'D_D', [('D', 0, 'C'), ('D', 1, 'D')]),
    ):
        data = original_data(kind, (0, 0, 0))
        # Dotted components change the literal original tensors, not the
        # species, graph, coupling, colour, derivative or Clifford data.
        for dots in itertools.product((0, 1), repeat=3):
            changed = original_data(kind, dots)
            for family in ('E', 'Delta0'):
                check(f'{kind}_{output}_all_dots_{dots}_{family}_graph_metadata',
                      [signature(t) for t in data[family][0].terms] ==
                      [signature(t) for t in changed[family][0].terms])
        tasks, original, jobs = RUN.canonical_graphs(data, externals=externals)
        counts = Counter()
        lengths = Counter()
        for graph, (key, multiplicity) in enumerate(tasks):
            reason = RUN.zero_reason(data, key)
            if reason:
                counts[reason] += 1
                continue
            terms = RUN.terms_for_key(data, key)
            lines, assignment = key[-2:]
            momenta, loops = ENGINE.OLD.route(terms, list(lines), dict(assignment), 2)
            momenta, classes, mode = ENGINE.OLD.theta_basis(
                list(lines), momenta, 2, loops)
            possible = [i for i, (a, b) in enumerate(lines)
                        if terms[a[0]].slots[a[1]].f == 'L' and any(momenta[a][:2])]
            for bits in itertools.product((0, 1), repeat=len(possible)):
                hatted = {i for i, bit in zip(possible, bits) if bit}
                paths, nodes, constants, external = HAT.chains(
                    terms, lines, assignment, hatted)
                original_paths = CHIRALITY.paths(terms, lines, assignment, hatted)
                opened = [path for path in paths if not path['closed']]
                pairs = [path for path in opened
                         if all(endpoint in constants for endpoint in path['endpoints'])]
                name = f'{kind}_{output}_graph{graph}_branch' + ''.join(map(str, bits))
                check(name + '_compulsory_constant_pair', bool(pairs))
                counts['complete_propagator_branches'] += 1
                lens = tuple(sorted(len(path['word']) for path in opened))
                total = sum(len(path['word']) for path in paths)
                lengths[key[0], lens, total] += 1
                if all(len(path['word']) % 2 == 0 for path in paths):
                    # The complete original local chirality constraints
                    # force an even-word constant pair to zero.
                    count_pairs = 0
                    for path in original_paths:
                        if path['closed'] or path['endpoint_types'].count('constant') != 2:
                            continue
                        count_pairs += 1
                        first, second = path['constant_word_lengths']
                        additional = path['word_length'] - first - second
                        propagated = (-1) ** (
                            path['counts'].get('propagator', 0) +
                            path['counts'].get('vertex', 0) + additional)
                        endpoints = (-1) ** (first + second)
                        check(name + f'_metric_constant_pair{count_pairs}_zero',
                              propagated != endpoints)
                    check(name + '_metric_pair_present', count_pairs > 0)
                    counts['scalar_metric_branches_zero_by_original_chirality'] += 1
                if total % 2 == 0 and sum(length >= 3 for length in lens) >= 2:
                    # Necessary rank capacity only. No numerator or
                    # integrated nonzero claim is made for this count.
                    counts['branches_with_rank_three_pair_capacity'] += 1
        cases[kind + '_' + output] = {
            'source': kind, 'external_fields': externals,
            'source_first_Delta0_sign': data['family_signs']['Delta0'],
            'original_contractions_per_source_dotted_assignment': original,
            'canonical_graphs_per_source_dotted_assignment': len(tasks),
            'vertex_term_jobs': jobs, 'counts': dict(counts),
            'complete_open_word_census': [
                {'family': family, 'open_lengths': lens, 'all_letters': total,
                 'branches': count}
                for (family, lens, total), count in sorted(lengths.items())]}

    # Original local matrix identities are checked for all source dots,
    # and for every original action-breaking/gaugino-vector tensor entry.
    chi = (1, 1, -1, -1)
    for kind in ('fbarlambda2', 'barlambda3'):
        for dots in itertools.product((0, 1), repeat=3):
            data = original_data(kind, dots)
            terms = (list(data['E'][0].terms) + list(data['Delta0'][0].terms) +
                     list(data['Delta0'][1][0].terms) + list(data['pool'][0].terms))
            for number, term in enumerate(terms):
                axis = {slot: i for i, slot in enumerate(
                    j for j, field in enumerate(term.slots) if field.axis())}
                values = term.tensor.objects()
                nonzero = [index for index in np.ndindex(values.shape) if values[index]]
                for bilinear, (left, right, word) in enumerate(term.bilinears):
                    expected = -((-1) ** len(word))
                    if left == 'c' or right == 'c':
                        slot = right if left == 'c' else left
                        actual = all(chi[index[axis[slot]]] == expected for index in nonzero)
                    else:
                        actual = all(chi[index[axis[left]]] * chi[index[axis[right]]] == expected
                                     for index in nonzero)
                    check(f'{kind}_dots{dots}_term{number}_bilinear{bilinear}', actual)

    witness = {}
    for kind in ('fbarlambda2', 'barlambda3'):
        externals = [('L', 0, 'C'), ('V' if kind == 'fbarlambda2' else 'L', 1, 'D')]
        source_dots = ([(0, a, b) for a, b in itertools.product((0, 1), repeat=2)]
                       if kind == 'fbarlambda2' else
                       list(itertools.product((0, 1), repeat=3)))
        measured = []
        for dots in source_dots:
            data = original_data(kind, dots)
            tasks, original, jobs = RUN.canonical_graphs(data, externals=externals)
            check(f'{kind}_{dots}_literal_witness_in_complete_census',
                  dict(tasks)[KEY] == 8)
            terms = RUN.terms_for_key(data, KEY)
            momenta, loops = ENGINE.OLD.route(terms, list(LINES), dict(ASSIGNMENT), 2)
            momenta, classes, mode = ENGINE.OLD.theta_basis(
                list(LINES), momenta, 2, loops)
            check(f'{kind}_{dots}_exact_witness_hat_routing',
                  [momenta[left][:2] for left, right in LINES] ==
                  [(1, 0), (-1, 0), (1, -1), (0, 1), (0, -1)])
            for component in (range(4) if kind == 'fbarlambda2' else (None,)):
                external_momenta = (
                    POINT[0], tuple(int(i == component) for i in range(4))
                    if component is not None else POINT[1])
                engine = ORDER.OrderedExactTwoLoop(external_momenta, external_degree=3)
                engine.E.set_lines(len(LINES))
                numerator = engine.numerator(
                    terms, list(LINES), dict(ASSIGNMENT), momenta, externals)
                check(f'{kind}_{dots}_{component}_original_numerator_exists',
                      numerator is not None)
                chosen = [(polynomial, hat) for polynomial, hat in numerator[-1]
                          if sorted(item[2][1] for item in hat['K'] if item[2][0] == 'l')
                          == [0, 1, 2, 3]]
                check(f'{kind}_{dots}_{component}_unique_four_hat_branch', len(chosen) == 1)
                polynomial, hat = chosen[0]
                values = np.full((4, 4), sp.S.Zero, dtype=object)
                for key, tensor in polynomial.t.items():
                    check(f'{kind}_{dots}_{component}_no_loop_momentum_in_barred_tensor',
                          not any(key[1]) and sum(key[2]) == int(component is not None))
                    for index in np.ndindex((4, 4)):
                        values[index] += sp.sympify(str(tensor.objects()[index]))
                expected = np.full((4, 4), sp.S.Zero, dtype=object)
                coefficient = sp.I * FV.CV.EPS_UP[dots[1], dots[2]] / 4
                if component is None:
                    expected[1, 2 + dots[0]] = coefficient
                else:
                    original_f = FV.f_part('A')[0].tensor.objects()
                    for vector_index in range(4):
                        expected[1, vector_index] = coefficient * sp.sympify(
                            str(original_f[vector_index, component]))
                for index in np.ndindex((4, 4)):
                    check(f'{kind}_{dots}_{component}_full_original_entry{index}',
                          sp.expand(values[index] - expected[index]) == 0)
                measured.append({
                    'all_source_dotted_indices': dots,
                    'linear_external_vector_momentum_component': component,
                    'complete_original_tensor': [[str(value) for value in row] for row in values],
                    'Wick_and_literal_colour_sign': numerator[0],
                    'literal_colour': numerator[1],
                    'open_hat_word_lengths': [len(word) for word in hat['words']],
                    'hat_word_orientation_sign': hat['sign']})
        witness[kind] = measured
    check('opposite_source_dots_have_nonzero_original_numerator',
          any(value != '0' for record in witness['fbarlambda2']
              for row in record['complete_original_tensor'] for value in row))
    check('cubic_barlambda_has_nonzero_original_mixed_chirality_numerator',
          any(value != '0' for record in witness['barlambda3']
              for row in record['complete_original_tensor'] for value in row))

    # With rank-one constant-state bilinears zero, each length-three
    # word equals its antisymmetric blade. Check their exterior products.
    first = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    second = sp.Matrix([[-1, 0, 0], [0, 0, 1], [1, -1, 0]])
    check('first_word_k_q_m_has_unit_three_blade', first.det() == 1)
    check('second_word_minus_k_m_k_minus_q_has_opposite_three_blade', second.det() == -1)
    alpha = sp.symbols('alpha0:5', positive=True)
    quadratic = sp.Matrix([[alpha[0] + alpha[1] + alpha[2], -alpha[2]],
                           [-alpha[2], alpha[2] + alpha[3] + alpha[4]]])
    covariance = quadratic.inv() / 2
    determinant = sp.expand(quadratic.det())
    check('full_hat_Gaussian_covariance_determinant',
          sp.factor(covariance.det() - 1 / (4 * determinant)) == 0)
    check('nonzero_positive_Schwinger_denominator', determinant != 0)
    check('one_loop_no_connection_hat_bound_less_than_six', 3 + 2 < 6)
    check('one_loop_one_connection_hat_bound_less_than_six', 2 + 2 < 6)
    return {
        'scope': 'original leading-g^3 two-loop source/Clifford census and one complete unintegrated numerator witness only',
        'conclusion': 'the scalar constant-pair argument does not prove the full fbarlambda2 or barlambda3 channel zero; a genuine rank-three cross-chain term survives the local identities',
        'not_claimed': ['a nonzero integrated complete sum', 'a nonzero restored s2 coefficient',
                        'a chosen analytic continuation of the rank-three constant-state invariant'],
        'no_loop_integrals_evaluated': True, 'cases': cases,
        'witness_key': KEY, 'witness_original_Wick_multiplicity': 8,
        'witness_action_vertices': ['Delta_bar', 'gg_hat', 'gg_hat'],
        'witness_hatted_fermion_lines': [0, 1, 2, 3],
        'witness_open_words': ['Gamma(k) Gamma(q) Gamma(m)',
                               'Gamma(-k) Gamma(m) Gamma(k-q)'],
        'full_original_witness_tensors': witness,
        'hat_Gaussian_factor': '-sum_(a,b,m) (s0^T C_hat Gamma_[a b m] s0)^2 / (4*(' + str(determinant) + '))',
        'hat_Gaussian_statement': 'normalized Gaussian expectation of this word product; overall Wick, graph weight and forest preparation remain separate',
        'complete_source_normalization_matching': 'still required, including open ordinary barlambda2 source poles and all source/partner continuations',
        'published_one_loop_boundary': 'at g^2, barlambda2 -> Lambda,V has at most five hat letters, or at most four with one covariant-derivative connection; arbitrary D_plus words add only barred momenta; no rank-three pair can occur',
        'source_hashes': {
            name: hashlib.sha256((HERE/name).read_bytes()).hexdigest()
            for name in ('two_loop_exact_engine.py', 'two_loop_mixed_run.py',
                         'two_loop_mixed_hat_certificate.py', 'two_loop_mixed_chirality.py',
                         'two_loop_mixed_contraction_order.py')},
        'all_checks_pass': True, 'check_count': len(checks),
        'complete_check_transcript_sha256': hashlib.sha256(
            json.dumps(checks, sort_keys=True).encode()).hexdigest(),
        'checks': {name: value for name, value in checks.items() if '_branch' not in name}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    text = json.dumps(result, indent=2, sort_keys=True) + '\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(json.dumps({'all_checks_pass': True, 'check_count': result['check_count'],
                      'no_loop_integrals_evaluated': True}, sort_keys=True))
