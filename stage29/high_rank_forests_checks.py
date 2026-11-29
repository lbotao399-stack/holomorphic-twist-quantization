#!/usr/bin/env python3
"""Replay the scoped open-pole and complete polynomial forest certificates."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path

import sympy as sp

import high_rank_forests as FORESTS
import high_rank_sum_review as RAW_REVIEW

HERE = Path(__file__).resolve().parent
SUM = FORESTS.SUM


def dimension_controls():
    cases = []
    def control(name, words, edges, pairs, inside, expected):
        value = dict(FORESTS.open_then_sewn_rank_three(words, edges, pairs, inside))
        assert value == expected, (name, value, expected)
        cases.append({'name': name, 'coefficient_by_inner_outer_dimension_powers':
                      [{'powers': key, 'coefficient': str(coefficient)}
                       for key, coefficient in sorted(value.items())]})

    words = ((0, 1, 2), (3, 4, 5, 6, 7))
    adjacent = ((0, 3), (1, 4), (2, 5), (6, 7))
    control('adjacent_inner_pair_is_internal', words, adjacent, (), (3, 4, 5, 6, 7), {(1, 0): Fraction(-1)})
    control('adjacent_outer_pair_is_external', words, adjacent, (), (), {(0, 1): Fraction(-1)})
    control('outer_gaussian_pair_on_inner_owned_nodes_remains_external', words,
            adjacent[:-1], ((6, 7, True),), (3, 4, 5, 6, 7), {(0, 1): Fraction(-1)})
    sandwiched = ((0, 4), (1, 5), (2, 6), (3, 7))
    control('contiguous_inner_rank_three_sewn_between_outer_gammas', words,
            sandwiched, (), (4, 5, 6), {(0, 0): Fraction(-6), (0, 1): Fraction(1)})
    control('open_source_rank_two_becomes_rank_three_after_sewing',
            ((0, 1, 2), (3, 4, 5)), ((0, 3), (1, 5), (2, 4)), (),
            (1, 2, 4, 5), {(0, 0): Fraction(-1)})
    rejected = False
    try:
        FORESTS.open_then_sewn_rank_three(words, sandwiched, (), (3, 7))
    except AssertionError as error:
        assert str(error) == 'interrupted inner word'
        rejected = True
    assert rejected
    cases.append({'name': 'interrupted_inner_gamma_segments_are_rejected', 'passed': True})
    return cases


def add_flat(destination, values, remove_part=False):
    for key, value in values.items():
        target = key[1:] if remove_part else key
        destination[target] += value


def clean(values):
    return {key: sp.expand(value) for key, value in values.items() if sp.expand(value) != 0}


def omitted_cycle_control():
    data, external, tasks, census = SUM.screened_graphs('fbarlambda2', (0, 0, 1), 'LV')
    records = []
    for key, multiplicity, candidates in tasks:
        terms = SUM.ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        raw, loops = SUM.BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, kind = SUM.BASE.OLD.theta_basis(list(lines), raw, 2, loops)
        assert kind == 'theta'
        omitted_inner = {line for line in range(len(lines)) if classes[line] in (0, 2)}
        inner_vertices = {vertex for line in omitted_inner for vertex, slot in lines[line]}
        remaining = [line for line in range(len(lines)) if classes[line] == 1]
        assert len(remaining) == 1
        line = remaining[0]
        assert all(vertex in inner_vertices for vertex, slot in lines[line])
        assert not any(momenta[lines[line][0]][2])
        records.append({'original_graph_key': key, 'inner_lines': sorted(omitted_inner),
                        'remaining_massless_self_edge': line})
    return {'checked_original_graphs': len(records),
            'reason': 'The remaining single massless bridge has both endpoints in the contracted inner cycle and zero external shift; sewing its local pole gives a scaleless polynomial tadpole.',
            'original_graph_records': records}


def raw_terminal_control():
    data, external, tasks, census = SUM.screened_graphs('fbarlambda2', (0, 0, 1), 'LV')
    engine = FORESTS.ForestEngine(SUM.ORIGINAL.POINT, external_degree=3)
    branches = 0
    for key, multiplicity, candidates in tasks:
        terms = SUM.ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        engine.E.set_lines(len(lines))
        raw, loops = SUM.BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, kind = SUM.BASE.OLD.theta_basis(list(lines), raw, 2, loops)
        numerator = engine.numerator(terms, list(lines), dict(assignment), momenta, external)
        for polynomial, structure in numerator[-1]:
            engine.hat_pairs(structure, 'G', lambda first, second: (first, second), None, None)
            branches += 1
    assert branches == 94 and engine.statistics['raw_terminal_crosschecks'] == 94
    return branches


def certificate():
    checks = {}
    def check(name, condition):
        assert condition, name
        checks[name] = True

    controls = dimension_controls()
    check('six_open_pole_dimension_controls', len(controls) == 6)
    omitted_cycle = omitted_cycle_control()
    check('all_omitted_ac_cycles_have_scaleless_cographs', omitted_cycle['checked_original_graphs'] == 51)
    check('all_94_raw_terminal_branches_match_frozen_engine', raw_terminal_control() == 94)
    summaries = {}
    full_packets = {}
    prepared_graph_pole_checks = 0
    for dots in ('000', '001', '010', '011'):
        path = HERE / ('high_rank_forests_' + dots + '_strict_ms_polynomial.json.gz')
        compressed = path.read_bytes()
        encoded = gzip.decompress(compressed)
        check(dots + '_deterministic_gzip', gzip.compress(encoded, mtime=0) == compressed)
        packet = json.loads(encoded)
        full_packets[dots] = packet
        raw = RAW_REVIEW.load_packet(dots)
        raw_graphs = {RAW_REVIEW.tuplify(graph['key']): graph for graph in raw['original_graph_records']}
        check(dots + '_complete_graph_set',
              set(raw_graphs) == {RAW_REVIEW.tuplify(graph['key']) for graph in packet['original_graph_records']})
        check(dots + '_strict_open_MS', packet['prescription'] == 'strict_ms')
        check(dots + '_all_eight_barred_components', packet['all_eight_barred_components_symbolic'])
        family_sums = defaultdict(lambda: defaultdict(lambda: sp.S.Zero))
        moments = defaultdict(lambda: sp.zeros(4, 4))
        moment_inputs = 0
        scalar_inputs = 0
        for graph_number, graph in enumerate(packet['original_graph_records']):
            key = RAW_REVIEW.tuplify(graph['key'])
            check(dots + f'_graph{graph_number}_original_multiplicity',
                  graph['multiplicity'] == raw_graphs[key]['multiplicity'])
            flattened = RAW_REVIEW.flatten(graph['result'])
            scalar_inputs += len(flattened)
            add_flat(family_sums[key[0]], flattened)
            prepared = defaultdict(lambda: sp.S.Zero)
            add_flat(prepared, RAW_REVIEW.flatten(raw_graphs[key]['result']), remove_part=True)
            add_flat(prepared, flattened, remove_part=True)
            surviving = clean(prepared)
            check(dots + f'_graph{graph_number}_prepared_pole_has_no_mass_logarithm',
                  not any(index[2] < 0 and index[3][1] for index in surviving))
            prepared_graph_pole_checks += 1
            for entry in graph['nonzero_forest_outer_moment_tensors']:
                identity = RAW_REVIEW.tuplify(entry['moment_key'])
                value = sp.Matrix([[sp.sympify(item) for item in row] for row in entry['complete_tensor']])
                assert value != sp.zeros(4, 4), (dots, graph_number, identity)
                moments[identity] += value
                moment_inputs += 1
        for family in ('Delta0', 'E'):
            regenerated = clean(family_sums[family])
            check(dots + '_' + family + '_strict_forests_zero_separately_by_placement', not regenerated)
            check(dots + '_' + family + '_reported_sum_matches',
                  regenerated == RAW_REVIEW.flatten(packet['family_totals'].get(family, [])))
        check(dots + '_nonzero_graph_forests', scalar_inputs > 0 and moment_inputs > 0)
        check(dots + '_moment_count', len(moments) == packet['forest_outer_moment_slots'])
        check(dots + '_moment_input_count', moment_inputs == packet['individually_nonzero_forest_outer_moment_tensors'])
        check(dots + '_all_outer_moment_coefficients_zero',
              all(matrix.applyfunc(sp.expand) == sp.zeros(4, 4) for matrix in moments.values()))
        check(dots + '_reported_outer_ledger_zero', packet['nonzero_summed_forest_outer_moments'] == [])
        summaries[dots] = {
            'compressed_audit': path.name, 'compressed_sha256': hashlib.sha256(compressed).hexdigest(),
            'uncompressed_sha256': hashlib.sha256(encoded).hexdigest(),
            'uncompressed_bytes': len(encoded), 'compressed_bytes': len(compressed),
            'nonzero_individual_scalar_entries': scalar_inputs,
            'nonzero_individual_outer_moment_tensors': moment_inputs,
            'outer_moment_slots': len(moments),
            'outer_moment_slots_by_family_and_subgraph': packet['forest_outer_moment_slots_by_family_and_subgraph'],
            'summed_outer_moment_tensors': '0',
            'strict_MS_forest_sums': {'Delta0': '0', 'E': '0'}}

    # Compare the new eight-component forest output with the ORIGINAL
    # two-vector routing, on nonzero graphs and unrelated rational points.
    packet = full_packets['001']
    witness = next(graph for graph in packet['original_graph_records']
                   if RAW_REVIEW.tuplify(graph['key']) == SUM.ORIGINAL.KEY)
    nonzero = [graph for graph in packet['original_graph_records']
               if graph is not witness and RAW_REVIEW.flatten(graph['result'])]
    selected_graphs = [witness, nonzero[0], nonzero[-1]]
    points = [((1, 2, -1, 3), (2, -1, 3, 2)),
              ((Fraction(1, 2), Fraction(-2, 3), 2, -1),
               (Fraction(3, 2), 0, Fraction(1, 3), 2))]
    data = SUM.ORIGINAL.original_data('fbarlambda2', (0, 0, 1))
    external = [('L', 0, 'C'), ('V', 1, 'D')]
    comparisons = []
    for graph_number, graph in enumerate(selected_graphs):
        key = RAW_REVIEW.tuplify(graph['key'])
        family, multiset, source_index, indices, lines, assignment = key
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data['family_signs'][family] * graph['multiplicity'], denominator)
        for point_number, point in enumerate(points):
            engine = FORESTS.ForestEngine(point, external_degree=3)
            evaluate, captured = FORESTS.forest_evaluator(False)
            direct = {}
            evaluate(engine, SUM.ORIGINAL.RUN.terms_for_key(data, key), list(lines), dict(assignment),
                     external, weight, direct)
            numerical = RAW_REVIEW.flatten(SUM.BASE.encode(direct))
            polynomial = RAW_REVIEW.flatten(graph['result'], point)
            check(f'original_two_vector_forest_graph{graph_number}_point{point_number}',
                  numerical == polynomial and bool(numerical))
            comparisons.append({'original_graph_key': key,
                'momenta': [[str(value) for value in vector] for vector in point],
                'nonzero_compared_entries': len(numerical)})

    return {'scope': 'strict open-MS proper forests of the complete mass-independent cubic barred-momentum rank-three coefficient; finite source restoration is not inferred',
            'all_checks_pass': True, 'check_count': len(checks), 'checks': checks,
            'dimension_controls': controls, 'complete_polynomial_sums': summaries,
            'omitted_ac_cycle_control': omitted_cycle,
            'prepared_graph_pole_locality_checks': prepared_graph_pole_checks,
            'independent_two_vector_forest_comparisons': comparisons,
            'raw_and_each_strict_forest_placement_cancel_before_remaining_scalar_integrations': True}


if __name__ == '__main__':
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
                      'prepared_graph_pole_locality_checks': result['prepared_graph_pole_locality_checks']}, sort_keys=True))
