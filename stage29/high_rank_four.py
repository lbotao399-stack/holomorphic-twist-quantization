#!/usr/bin/env python3
"""Original rank-four numerator zeros and exhaustive terminal-rank census.

No hatted state invariant is set to zero by a dimensional continuation.
The eight rank-four-capable branches instead have a zero original barred
spinor tensor.  All eight independent barred momentum components and all
original output entries are retained in the separate numerator replay.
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

import high_rank_sum as SUM
from high_rank_forests_boundary import original_spinor_paths, vertex_metadata

HERE = Path(__file__).resolve().parent
ORIGINAL = SUM.ORIGINAL


def certificate():
    checks = {}
    transcript = []

    def check(name, condition):
        condition = bool(condition)
        assert condition, name
        transcript.append((name, condition))

    def grouped(name, condition):
        check(name, condition)
        checks[name] = True

    data = ORIGINAL.original_data('fbarlambda2', (0, 0, 1))
    external = [('L', 0, 'C'), ('V', 1, 'D')]
    tasks, contractions, jobs = ORIGINAL.RUN.canonical_graphs(data, externals=external)
    counts, skipped, patterns = Counter(), Counter(), Counter()
    rank_four = []
    for graph, (key, multiplicity) in enumerate(tasks):
        reason = ORIGINAL.RUN.zero_reason(data, key)
        if reason:
            skipped[reason] += 1
            continue
        terms = ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        momenta, loops = SUM.BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, topology = SUM.BASE.OLD.theta_basis(list(lines), momenta, 2, loops)
        possible = [line for line, (first, second) in enumerate(lines)
                    if terms[first[0]].slots[first[1]].f == 'L' and any(momenta[first][:2])]
        for bits in itertools.product((0, 1), repeat=len(possible)):
            hatted = {line for line, bit in zip(possible, bits) if bit}
            paths, nodes, constants, external_nodes = ORIGINAL.HAT.chains(
                terms, lines, assignment, hatted)
            original_paths = ORIGINAL.CHIRALITY.paths(terms, lines, assignment, hatted)
            opened = [path for path in paths if not path['closed']]
            pairs = [path for path in opened
                     if all(endpoint in constants for endpoint in path['endpoints'])]
            lengths = tuple(sorted(len(path['word']) for path in opened if path['word']))
            all_letters = sum(len(path['word']) for path in paths)
            label = f'graph_{graph}_branch_' + ''.join(map(str, bits))
            check(label + '_has_original_constant_pair', bool(pairs))
            check(label + '_has_two_open_paths', len(opened) == 2)
            check(label + '_maximum_total_hat_degree_eight', all_letters <= 8)
            patterns[key[0], lengths, all_letters] += 1

            # This is an original barred-matrix support identity.  It
            # does not require expansion, tracing, or evaluation of the
            # hatted words.  Even a rank-four blade on this path is zero
            # because its separate four-dimensional matrix coefficient
            # is zero.
            even_pair = False
            for number, path in enumerate(original_paths):
                if path['closed'] or path['endpoint_types'].count('constant') != 2:
                    continue
                propagators = path['counts'].get('propagator', 0)
                vertices = path['counts'].get('vertex', 0)
                check(label + f'_pair_{number}_alternates', propagators == vertices + 1)
                if path['word_length'] % 2:
                    continue
                first, second = path['constant_word_lengths']
                internal_letters = path['word_length'] - first - second
                endpoint_chirality = (-1) ** (first + second)
                internal_chirality = (-1) ** (propagators + vertices + internal_letters)
                check(label + f'_pair_{number}_forbidden_barred_chirality',
                      endpoint_chirality != internal_chirality)
                even_pair = True
            check(label + '_independent_path_agreement',
                  even_pair == any(len(path['word']) % 2 == 0 for path in pairs))

            if even_pair:
                category = 'zero_original_barred_tensor_even_constant_pair'
            elif any(len(path['word']) % 2 for path in paths if path['closed']):
                category = 'zero_odd_closed_hat_trace'
            elif all_letters % 2:
                category = 'zero_odd_total_hat_gaussian_degree'
            elif sum(length >= 3 and length % 2 for length in lengths) >= 2:
                category = 'rank_three_pair_calculated_separately'
                check(label + '_only_rank_three_capacity', lengths in ((3, 3), (3, 5)))
            else:
                category = 'zero_odd_rank_one_or_unmatched_capacity'
                check(label + '_has_rank_one_open_word', 1 in lengths)
            counts[category] += 1
            if lengths == (4, 4):
                check(label + '_rank_four_original_barred_zero', even_pair)
                original = original_spinor_paths(terms, lines, assignment, hatted)
                paired = [path for path in original
                          if not path['closed'] and all(endpoint[0] == 'c'
                                                       for endpoint in path['endpoints'])]
                check(label + '_rank_four_unique_constant_pair', len(paired) == 1)
                endpoints = paired[0]['endpoints']
                check(label + '_rank_four_barred_source_to_rigid_spinor',
                      endpoints[0][1] == 0 and endpoints[1] == ('c', 1, 1, 0))
                check(label + '_rank_four_all_internal_segments_hatted',
                      [edge['hat_word_length'] for edge in paired[0]['edges']] == [0, 1, 1, 1, 1])
                rank_four.append({'graph': graph, 'key': key, 'multiplicity': multiplicity,
                                  'hatted_lines': sorted(hatted), 'original_paths': original})

    grouped('canonical_graph_count', len(tasks) == 1008)
    grouped('complete_propagator_branch_count', sum(counts.values()) == 9340)
    grouped('eight_rank_four_capable_original_branches', len(rank_four) == 8)
    expected_counts = {
        'zero_original_barred_tensor_even_constant_pair': 4670,
        'zero_odd_closed_hat_trace': 152,
        'zero_odd_total_hat_gaussian_degree': 2654,
        'zero_odd_rank_one_or_unmatched_capacity': 1770,
        'rank_three_pair_calculated_separately': 94}
    grouped('disjoint_complete_terminal_rank_census', dict(counts) == expected_counts)

    # Verify the actual original matrices, independently of the path
    # counting formula.  A barred gamma flips chirality and a hatted
    # gamma's four-dimensional gamma5 factor preserves it.
    cv = ORIGINAL.FV.CV
    chirality = (1, 1, -1, -1)
    for hatted, matrices in ((0, cv.GAMMA), (1, (cv.G5,))):
        for number, matrix in enumerate(matrices):
            propagator = -sp.I * matrix * cv.C4.inv()
            for first, second in itertools.product(range(4), repeat=2):
                check(f'original_propagator_{hatted}_{number}_{first}_{second}',
                      propagator[first, second] == 0 or
                      chirality[first] * chirality[second] == -(-1) ** hatted)

    component_momenta = tuple(tuple(int(index == component) for index in range(4))
                              for component in range(4)) * 2
    replay = []
    for first_dot, second_dot in itertools.product((0, 1), repeat=2):
        dots = (0, first_dot, second_dot)
        changed = ORIGINAL.original_data('fbarlambda2', dots)
        for family in ('E', 'Delta0'):
            grouped(f'all_dotted_graph_metadata_{first_dot}{second_dot}_{family}',
                    vertex_metadata(data[family][0]) == vertex_metadata(changed[family][0]))
        local_terms = (list(changed['E'][0].terms) + list(changed['Delta0'][0].terms)
                       + list(changed['Delta0'][1][0].terms) + list(changed['pool'][0].terms))
        for term_number, term in enumerate(local_terms):
            axes = {slot: axis for axis, slot in enumerate(
                index for index, field in enumerate(term.slots) if field.axis())}
            values = term.tensor.objects()
            nonzero = [index for index in np.ndindex(values.shape) if values[index]]
            for number, (left, right, word) in enumerate(term.bilinears):
                expected = -(-1) ** len(word)
                if left == 'c' or right == 'c':
                    slot = right if left == 'c' else left
                    correct = all(chirality[index[axes[slot]]] == expected for index in nonzero)
                else:
                    correct = all(chirality[index[axes[left]]] * chirality[index[axes[right]]]
                                  == expected for index in nonzero)
                grouped(f'actual_vertex_support_{first_dot}{second_dot}_{term_number}_{number}', correct)

        engine = ORIGINAL.ORDER.OrderedExactTwoLoop(component_momenta, external_degree=3)
        for record in rank_four:
            key = record['key']
            terms = ORIGINAL.RUN.terms_for_key(changed, key)
            lines, assignment = key[-2:]
            momenta, loops = SUM.OriginalProxy(True).route(terms, list(lines), dict(assignment), 8)
            momenta, classes, topology = SUM.BASE.OLD.theta_basis(list(lines), momenta, 8, loops)
            engine.E.set_lines(len(lines))
            numerator = engine.numerator(terms, list(lines), dict(assignment), momenta, external)
            grouped(f'full_numerator_exists_{dots}_{record["graph"]}', numerator is not None)
            selected = [(polynomial, structure) for polynomial, structure in numerator[-1]
                        if tuple(sorted(len(word) for word in structure['words'] if word)) == (4, 4)]
            grouped(f'unique_rank_four_branch_{dots}_{record["graph"]}', len(selected) == 1)
            polynomial, structure = selected[0]
            grouped(f'complete_eight_variable_rank_four_tensor_zero_{dots}_{record["graph"]}',
                    not polynomial.t)
            replay.append({'source_dots': dots, 'graph': record['graph'],
                           'independent_external_momentum_components': 8,
                           'all_original_output_entries': [4, 4],
                           'nonzero_original_barred_numerator_monomials': len(polynomial.t),
                           'word_lengths': [len(word) for word in structure['words']]})

    # The zero is not a rule eliminating rank-four state data.  The full
    # terminal reducer leaves this independent negative control explicit.
    invariant = SUM.TWO.state_invariant(4)
    control = SUM.MANY.many_chains(((0, 1, 2, 3), (0, 1, 2, 3)))
    grouped('rank_four_state_invariant_itself_is_not_zero',
            sp.expand(control).coeff(invariant, 1) == 1 and invariant != 0)
    rigid = cv.XI4.T * cv.C4 * cv.G5
    grouped('original_rigid_hat_row_has_no_barred_entry', rigid[2] == rigid[3] == 0)
    grouped('hatted_original_propagator_and_vertex_preserve_chirality',
            all((cv.G5 * cv.C4.inv())[i, j] == (cv.C4 * cv.G5)[i, j] == 0
                for i in range(2) for j in range(2, 4)))
    return {
        'scope': 'Original leading-g^3 two-loop fbarlambda2 to Lambda,V rank-four branch zeros and exhaustive terminal-rank census; no finite-restoring source matching',
        'all_checks_pass': True, 'check_count': len(transcript), 'grouped_checks': checks,
        'complete_check_transcript_sha256': hashlib.sha256(
            json.dumps(transcript, separators=(',', ':')).encode()).hexdigest(),
        'canonical_graphs': len(tasks), 'original_contractions': contractions,
        'vertex_jobs': jobs, 'original_graph_zero_counts': dict(skipped),
        'disjoint_complete_propagator_branch_counts': dict(counts),
        'complete_open_word_census': [
            {'family': family, 'open_lengths': lengths, 'total_letters': total, 'count': count}
            for (family, lengths, total), count in sorted(patterns.items())],
        'eight_rank_four_original_branches': rank_four,
        'unrestricted_original_numerator_replay': replay,
        'rank_four_negative_control': str(control),
        'rank_four_result': 'Each original barred numerator is identically zero before every loop integral or hatted contraction.',
        'scalar_state_result': 'An even constant-pair word has a forbidden original barred chirality assignment, so no scalar-state coefficient remains.',
        'proper_pole_statement': 'The original local chirality support zero commutes with every linear open-tensor pole extraction; the eight rank-four branches are also zero in strict prepared graphs.',
        'remaining_original_tensor': 'Only the 94 odd rank-three-capable branches can survive these algebraic tests; their complete cubic raw and strict proper-forest coefficients are calculated separately.',
        'not_claimed': ['finite symmetry-restoring insertion cancellation',
                        'a complete source/partner matching', 'the physical Q2 or Q3']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    arguments = parser.parse_args()
    result = certificate()
    encoded = json.dumps(result, indent=2, sort_keys=True) + '\n'
    path = Path(__file__).with_suffix('.json')
    if arguments.check:
        assert path.read_text() == encoded
    else:
        path.write_text(encoded)
    print(json.dumps({'all_checks_pass': True, 'check_count': result['check_count'],
                      'rank_four_original_branches': len(result['eight_rank_four_original_branches']),
                      'unrestricted_numerator_replays': len(result['unrestricted_original_numerator_replay']),
                      'census': result['disjoint_complete_propagator_branch_counts']}, sort_keys=True))


if __name__ == '__main__':
    main()
