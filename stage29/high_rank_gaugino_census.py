#!/usr/bin/env python3
"""Three-gaugino source: original chirality zeros and full terminal-rank census.

No hatted state invariant is set to zero by a dimensional continuation.
The forty-eight rank-four-capable branches instead have a zero original barred
spinor tensor.  All eight independent barred momentum components and all
original output entries are retained in the separate numerator replay.
"""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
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

    data = ORIGINAL.original_data('barlambda3', (0, 0, 1))
    external = [('L', 0, 'C'), ('L', 1, 'D')]
    tasks, contractions, jobs = ORIGINAL.RUN.canonical_graphs(data, externals=external)
    counts, skipped, patterns = Counter(), Counter(), Counter()
    rank_four = []
    rank_three_capacity = []
    rank_three_surviving = []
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
            check(label + '_has_three_open_paths', len(opened) == 3)
            check(label + '_maximum_total_hat_degree_eight', all_letters <= 8)
            patterns[key[0], lengths, all_letters] += 1
            capacity = sum(lengths) % 2 == 0 and sum(length >= 3 and length % 2 for length in lengths) >= 2
            if capacity:
                rank_three_capacity.append((key, tuple(sorted(hatted))))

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
                rank_three_surviving.append((key, tuple(sorted(hatted))))
                check(label + '_only_rank_three_capacity', lengths in ((3, 3), (3, 5), (2, 3, 3)))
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
                check(label + '_rank_four_has_forbidden_constant_pair', bool(paired))
                rank_four.append({'graph': graph, 'key': key, 'multiplicity': multiplicity,
                                  'hatted_lines': sorted(hatted), 'original_paths': original})

    grouped('canonical_graph_count', len(tasks) == 1440)
    grouped('complete_propagator_branch_count', sum(counts.values()) == 23040)
    grouped('forty_eight_rank_four_capable_original_branches', len(rank_four) == 48)
    grouped('rank_three_capacity_includes_all_survivors', len(rank_three_capacity) == 432 and set(rank_three_surviving) <= set(rank_three_capacity))
    grouped('twelve_capacity_branches_have_original_chirality_zero', len(rank_three_surviving) == 420 and len(set(rank_three_capacity)-set(rank_three_surviving)) == 12)
    import high_rank_gaugino as CALCULATION
    selected = CALCULATION.screened_graphs()[2]
    selected_branches = {(key, tuple(candidate)) for key, multiplicity, candidates in selected for candidate in candidates}
    grouped('all_actual_summed_branches_match_independent_capacity', selected_branches == set(rank_three_capacity))
    grouped('disjoint_complete_terminal_rank_census', sum(counts.values()) == 23040 and len(counts) == 5)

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
    for dots in itertools.product((0, 1), repeat=3):
        changed = ORIGINAL.original_data('barlambda3', dots)
        for family in ('E', 'Delta0'):
            grouped(f'all_dotted_graph_metadata_{dots}_{family}',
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
                grouped(f'actual_vertex_support_{dots}_{term_number}_{number}', correct)

        engine = ORIGINAL.ORDER.OrderedExactTwoLoop(component_momenta, external_degree=2)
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
        'scope': 'Original leading-g^3 two-loop barlambda3 to Lambda,Lambda rank-four branch zeros and exhaustive terminal-rank census; no finite-restoring source matching',
        'all_checks_pass': True, 'check_count': len(transcript), 'grouped_checks': checks,
        'complete_check_transcript_sha256': hashlib.sha256(
            json.dumps(transcript, separators=(',', ':')).encode()).hexdigest(),
        'canonical_graphs': len(tasks), 'original_contractions': contractions,
        'vertex_jobs': jobs, 'original_graph_zero_counts': dict(skipped),
        'disjoint_complete_propagator_branch_counts': dict(counts),
        'rank_three_capacity_count': len(rank_three_capacity),
        'rank_three_surviving_count': len(rank_three_surviving),
        'rank_three_chirality_zero_count': len(set(rank_three_capacity)-set(rank_three_surviving)),
        'complete_open_word_census': [
            {'family': family, 'open_lengths': lengths, 'total_letters': total, 'count': count}
            for (family, lengths, total), count in sorted(patterns.items())],
        'rank_four_original_branches': rank_four,
        'unrestricted_original_numerator_replay': replay,
        'rank_four_negative_control': str(control),
        'rank_four_result': 'Each original barred numerator is identically zero before every loop integral or hatted contraction.',
        'scalar_state_result': 'An even constant-pair word has a forbidden original barred chirality assignment, so no scalar-state coefficient remains.',
        'proper_pole_statement': 'The original local chirality support zero commutes with every linear open-tensor pole extraction; the forty-eight rank-four branches are also zero in strict prepared graphs.',
        'remaining_original_tensor': 'Only 420 branches survive these algebraic tests. The independently calculated 432-branch rank-three packet includes every one of them and twelve further original chirality zeros; its complete quadratic raw and strict proper-forest coefficients are calculated separately.',
        'not_claimed': ['finite symmetry-restoring insertion cancellation',
                        'a complete source/partner matching', 'the physical Q2 or Q3']}


def package(result, check=False):
    encoded = (json.dumps(result, indent=2, sort_keys=True) + '\n').encode()
    compressed = gzip.compress(encoded, mtime=0)
    audit = Path(__file__).with_suffix('.json.gz')
    summary = {key:value for key,value in result.items()
               if key not in ('rank_four_original_branches', 'unrestricted_original_numerator_replay')}
    summary.update(complete_audit=audit.name,
                   rank_four_original_branch_count=len(result['rank_four_original_branches']),
                   unrestricted_original_numerator_replay_count=len(result['unrestricted_original_numerator_replay']),
                   uncompressed_bytes=len(encoded), compressed_bytes=len(compressed),
                   uncompressed_sha256=hashlib.sha256(encoded).hexdigest(),
                   compressed_sha256=hashlib.sha256(compressed).hexdigest())
    summary_path = Path(__file__).with_suffix('.json')
    serialized = json.dumps(summary, indent=2, sort_keys=True) + '\n'
    if check:
        assert audit.read_bytes() == compressed
        assert summary_path.read_text() == serialized
    else:
        audit.write_bytes(compressed)
        summary_path.write_text(serialized)
    assert gzip.decompress(compressed) == encoded
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    arguments = parser.parse_args()
    result = certificate()
    package(result, arguments.check)
    print(json.dumps({'all_checks_pass': True, 'check_count': result['check_count'],
                      'rank_four_original_branches': len(result['rank_four_original_branches']),
                      'unrestricted_numerator_replays': len(result['unrestricted_original_numerator_replay']),
                      'census': result['disjoint_complete_propagator_branch_counts']}, sort_keys=True))


if __name__ == '__main__':
    main()
