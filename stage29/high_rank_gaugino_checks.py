#!/usr/bin/env python3
"""Exact full-polynomial and open-forest audit of the three-gaugino source."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

import sympy as sp

import high_rank_gaugino as CALC
import high_rank_sum_review as RAW_REVIEW

HERE = Path(__file__).resolve().parent
SUM = CALC.SUM


@lru_cache(None)
def exact(value):
    return sp.sympify(value)


def immutable(value):
    return tuple(map(immutable, value)) if isinstance(value, list) else value


def flatten(rows):
    result = defaultdict(lambda: sp.S.Zero)
    for row in rows:
        degrees = tuple(row['external_degrees'])
        assert len(degrees) == 8 and sum(degrees) == 2
        colour = immutable(row['colour'])
        for entry in row['coefficients']:
            for first, values in enumerate(entry['tensor']):
                assert len(values) == 4
                for second, value in enumerate(values):
                    if value == '0':
                        continue
                    key = (row['part'], colour, degrees, entry['epsilon_order'],
                           tuple(entry['scalar_monomial']), first, second)
                    result[key] += exact(value)
    return result


def clean(values):
    return {key: sp.expand(value) for key, value in values.items() if sp.expand(value) != 0}


def certificate():
    checks = {}
    def check(name, condition):
        assert condition, name
        checks[name] = True

    boundary_path = HERE / 'high_rank_gaugino_boundary.json.gz'
    boundary_bytes = gzip.decompress(boundary_path.read_bytes())
    boundary = json.loads(boundary_bytes)
    check('deterministic_boundary_gzip', gzip.compress(boundary_bytes, mtime=0) == boundary_path.read_bytes())
    check('all_full_path_boundaries_safe', not boundary['boundary_issues'] and boundary['full_open_paths'] == 2592)
    check('all_hatted_vector_ownership_cases', boundary['hatted_vector_cases'] == 336)
    check('all_omitted_cycle_cographs_scaleless', boundary['omitted_ac_scaleless_cographs'] == 216)
    check('all_source_metadata_assignments', boundary['source_metadata_checks'] == 16)
    reference = {immutable(graph['original_graph_key']): graph['multiplicity']
                 for graph in boundary['original_graph_boundary_records']}
    check('complete_selected_graph_set', len(reference) == 216)

    momentum = sp.symbols('p0:8')
    epsilon = SUM.ORIGINAL.FV.CV.EPS_UP
    summaries = {}
    packets = {}
    pole_checks = 0
    massless_witness_checks = 0
    for digits in itertools.product((0, 1), repeat=3):
        dots = ''.join(map(str, digits))
        path = HERE / ('high_rank_gaugino_' + dots + '_polynomial.json.gz')
        compressed = path.read_bytes()
        encoded = gzip.decompress(compressed)
        packet = json.loads(encoded)
        packets[dots] = packet
        check(dots + '_deterministic_gzip', gzip.compress(encoded, mtime=0) == compressed)
        check(dots + '_degree_two_and_all_barred_components',
              packet['external_momentum_degree'] == 2 and packet['all_eight_barred_components_symbolic'])
        check(dots + '_strict_open_MS', packet['prescription'] == 'strict_open_MS'
              and not packet['finite_restoration_included'])
        graph_map = {immutable(graph['original_graph_key']): graph['original_multiplicity']
                     for graph in packet['original_graph_records']}
        check(dots + '_complete_canonical_graphs_and_multiplicities', graph_map == reference)
        scalar = defaultdict(lambda: sp.S.Zero)
        moment_values = {'raw': defaultdict(lambda: sp.S.Zero),
                         'strict_forests': defaultdict(lambda: sp.S.Zero)}
        moment_keys = {'raw': set(), 'strict_forests': set()}
        moment_inputs = Counter()
        scalar_inputs = 0
        witness = None
        for number, graph in enumerate(packet['original_graph_records']):
            key = immutable(graph['original_graph_key'])
            values = flatten(graph['result'])
            prepared_poles = defaultdict(lambda: sp.S.Zero)
            prepared_witness = defaultdict(lambda: sp.S.Zero)
            for tensor_key, value in values.items():
                scalar[key[0], tensor_key] += value
                scalar_inputs += int(value != 0)
                if tensor_key[3] < 0:
                    prepared_poles[tensor_key[1:]] += value
                    if key == SUM.ORIGINAL.KEY:
                        prepared_witness[tensor_key[1:]] += value
            check(dots + f'_graph{number}_prepared_pole_locality',
                  all(sp.expand(value) == 0 for tensor_key, value in prepared_poles.items()
                      if tensor_key[3][1]))
            pole_checks += 1
            if key == SUM.ORIGINAL.KEY:
                witness = prepared_witness
            for name, field in (('raw', 'nonzero_raw_moment_tensors'),
                                ('strict_forests', 'nonzero_strict_forest_moment_tensors')):
                for entry in graph[field]:
                    identity = immutable(entry['moment_key'])
                    assert identity[0] == key[0]
                    assert identity[1] == 'G' if name == 'raw' else identity[1] in ('ct_ab', 'ct_bc')
                    if name == 'strict_forests':
                        assert identity[-1][2] == -1 and sum(identity[-1][-2:]) == 0
                    moment_keys[name].add(identity)
                    moment_inputs[name] += 1
                    nonzero = False
                    for first, values in enumerate(entry['complete_tensor']):
                        for second, value in enumerate(values):
                            if value != '0':
                                nonzero = True
                                moment_values[name][identity, first, second] += exact(value)
                    assert nonzero
        check(dots + '_all_Laurent_sums_zero_separately_by_part', not clean(scalar))
        check(dots + '_reported_Laurent_sum_zero',
              all(not clean(flatten(rows)) for rows in packet['family_totals'].values()))
        check(dots + '_nonzero_individual_graphs', scalar_inputs > 0)
        moment_summary = {}
        for name in ('raw', 'strict_forests'):
            reported = packet['moment_summaries'][name]
            check(dots + '_' + name + '_exact_moment_sum_zero', not clean(moment_values[name]))
            check(dots + '_' + name + '_counts_and_nonzero_inputs',
                  len(moment_keys[name]) == reported['summed_moment_slots']
                  and moment_inputs[name] == reported['individually_nonzero_graph_moment_tensors']
                  and moment_inputs[name] > 0)
            check(dots + '_' + name + '_reported_zero', reported['nonzero_sum'] == [])
            moment_summary[name] = {'summed_moment_slots': len(moment_keys[name]),
                'nonzero_original_graph_moment_tensors': moment_inputs[name], 'nonzero_sums': 0,
                'slots_by_family_and_part': reported['slots_by_family_and_part']}

        # Independent massless original kite poles. The complete literal
        # output spinor tensor replaces f_lin by the third barred gaugino;
        # both original charge-conjugation/Wick signs were audited in
        # high_rank_kite.py before the scalar integral was evaluated.
        assert witness is not None
        witness_polynomial = defaultdict(lambda: sp.S.Zero)
        for (colour, degree, order, scalar_monomial, first, second), value in witness.items():
            if scalar_monomial != (0, 0):
                continue
            assert colour == ((('B', 'x0', 'x1'), ('C', 'x0', 'x2'), ('E', 'x1', 'x2')), (('A', 'D'),))
            witness_polynomial[order, first, second] += value * sp.prod(
                component**power for component, power in zip(momentum, degree))
        for order, factor in ((-2, sp.Rational(1, 48)), (-1, -sp.Rational(1, 72))):
            for first, second in itertools.product(range(4), repeat=2):
                expected = (sp.I * epsilon[digits[1], digits[2]] * factor
                            * sum(component**2 for component in momentum[:4])
                            if first == 1 and second == 2 + digits[0] else 0)
                check(dots + f'_massless_witness_{order}_{first}_{second}',
                      sp.expand(witness_polynomial[order, first, second] - expected) == 0)
                massless_witness_checks += 1
        summaries[dots] = {'audit': path.name, 'compressed_bytes': len(compressed),
            'uncompressed_bytes': len(encoded), 'compressed_sha256': hashlib.sha256(compressed).hexdigest(),
            'uncompressed_sha256': hashlib.sha256(encoded).hexdigest(),
            'nonzero_individual_graph_scalar_entries': scalar_inputs, 'moments': moment_summary}

    packet = packets['001']
    witness = next(graph for graph in packet['original_graph_records']
                   if immutable(graph['original_graph_key']) == SUM.ORIGINAL.KEY)
    nonzero = [graph for graph in packet['original_graph_records']
               if graph is not witness and clean(flatten(graph['result']))]
    selected = [witness, nonzero[0], nonzero[-1]]
    points = [((1, 2, -1, 3), (2, -1, 3, 2)),
              ((Fraction(1, 2), Fraction(-2, 3), 2, -1),
               (Fraction(3, 2), 0, Fraction(1, 3), 2))]
    data = SUM.ORIGINAL.original_data('barlambda3', (0, 0, 1))
    external = [('L', 0, 'C'), ('L', 1, 'D')]
    comparisons = []
    for graph_number, graph in enumerate(selected):
        key = immutable(graph['original_graph_key'])
        family, multiset, source_index, indices, lines, assignment = key
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data['family_signs'][family] * graph['original_multiplicity'], denominator)
        for point_number, point in enumerate(points):
            engine = CALC.GauginoEngine(point, external_degree=2)
            evaluate, raw_captures, forest_captures = CALC.evaluator(engine, False)
            direct = {}
            evaluate(engine, SUM.ORIGINAL.RUN.terms_for_key(data, key), list(lines), dict(assignment),
                     external, weight, direct)
            numerical = RAW_REVIEW.flatten(SUM.BASE.encode(direct))
            polynomial = RAW_REVIEW.flatten(graph['result'], point)
            check(f'original_two_vector_graph{graph_number}_point{point_number}', numerical == polynomial and bool(numerical))
            comparisons.append({'original_graph_key': key,
                'momenta': [[str(value) for value in vector] for vector in point],
                'compared_nonzero_entries': len(numerical)})

    return {'scope': 'complete selected three-gaugino source rank-three raw and strict-open-MS local quadratic coefficient; no finite source restoration inferred',
        'all_checks_pass': True, 'check_count': len(checks), 'checks': checks,
        'full_dotted_assignments': 8, 'prepared_graph_pole_locality_checks': pole_checks,
        'independent_massless_witness_polynomial_pole_checks': massless_witness_checks,
        'complete_reaggregations': summaries, 'original_two_vector_comparisons': comparisons,
        'boundary_audit': {'file': boundary_path.name,
                           'uncompressed_sha256': hashlib.sha256(boundary_bytes).hexdigest()}}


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
    print(json.dumps({key: result[key] for key in ('all_checks_pass', 'check_count',
          'prepared_graph_pole_locality_checks', 'independent_massless_witness_polynomial_pole_checks')}, sort_keys=True))
