#!/usr/bin/env python3
"""Independent reaggregation and massless-witness test of the forest packets.

The accumulator does not import the forest checker or call the graph
engine's merge function. The witness poles come from the separate exact
off-shell massless calculation in high_rank_kite.md.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path

import sympy as sp

import high_rank_sum as ORIGINAL

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def exact_value(text):
    return sp.sympify(text)


def immutable(value):
    return tuple(map(immutable, value)) if isinstance(value, list) else value


def flatten(rows):
    output = defaultdict(lambda: sp.S.Zero)
    for row in rows:
        degree = tuple(row['external_degrees'])
        assert len(degree) == 8 and sum(degree) == 3
        for coefficient in row['coefficients']:
            assert len(coefficient['tensor']) == 4
            for first, line in enumerate(coefficient['tensor']):
                assert len(line) == 4
                for second, value in enumerate(line):
                    if value == '0':
                        continue
                    key = (row['part'], immutable(row['colour']), degree,
                           coefficient['epsilon_order'], tuple(coefficient['scalar_monomial']),
                           first, second)
                    output[key] += exact_value(value)
    return output


def packet(name):
    compressed = (HERE / name).read_bytes()
    encoded = gzip.decompress(compressed)
    assert gzip.compress(encoded, mtime=0) == compressed
    return json.loads(encoded), {'file': name,
                                'compressed_sha256': hashlib.sha256(compressed).hexdigest(),
                                'uncompressed_sha256': hashlib.sha256(encoded).hexdigest()}


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    momentum = sp.symbols('p0:8')
    sigma = ORIGINAL.ORIGINAL.FV.CV.SIG
    epsilon = ORIGINAL.ORIGINAL.FV.CV.EPS_UP
    field_strength = [-sp.Rational(1, 2) * sum(
        (sigma[nu][0, 0] * sigma[mu][0, 1] - sigma[nu][0, 1] * sigma[mu][0, 0])
        * momentum[4 + nu] for nu in range(4)) for mu in range(4)]
    summaries = {}
    prepared_pole_checks = 0
    witness_checks = 0

    for dots in ('000', '001', '010', '011'):
        forest, provenance = packet('high_rank_forests_' + dots + '_strict_ms_polynomial.json.gz')
        raw, raw_provenance = packet('high_rank_sum_fbarlambda2_' + dots + '_polynomial.json.gz')
        raw_graphs = {immutable(graph['key']): graph for graph in raw['original_graph_records']}
        check(dots + '_complete_graph_set',
              len(raw_graphs) == len(forest['original_graph_records']) == 51
              and set(raw_graphs) == {immutable(graph['key']) for graph in forest['original_graph_records']})
        check(dots + '_strict_prescription_and_polynomial',
              forest['prescription'] == 'strict_ms' and forest['all_eight_barred_components_symbolic'])

        scalar = defaultdict(lambda: sp.S.Zero)
        moments = defaultdict(lambda: sp.S.Zero)
        moment_keys = set()
        mass_pairs = Counter()
        scalar_inputs = 0
        moment_inputs = 0
        witness = None
        for number, graph in enumerate(forest['original_graph_records']):
            key = immutable(graph['key'])
            family = key[0]
            check(dots + f'_graph{number}_multiplicity',
                  graph['multiplicity'] == raw_graphs[key]['multiplicity'])
            values = flatten(graph['result'])
            prepared = defaultdict(lambda: sp.S.Zero)
            for tensor_key, value in values.items():
                scalar[family, tensor_key] += value
                prepared[tensor_key[1:]] += value
                scalar_inputs += int(value != 0)
            for tensor_key, value in flatten(raw_graphs[key]['result']).items():
                prepared[tensor_key[1:]] += value
            check(dots + f'_graph{number}_prepared_pole_locality',
                  all(sp.expand(value) == 0 for tensor_key, value in prepared.items()
                      if tensor_key[2] < 0 and tensor_key[3][1]))
            prepared_pole_checks += 1
            for entry in graph['nonzero_forest_outer_moment_tensors']:
                identity = immutable(entry['moment_key'])
                assert identity[0] == family and identity[1] in ('ct_ab', 'ct_bc')
                assert identity[-1][2] == -1 and sum(identity[-1][-2:]) == 0
                moment_keys.add(identity)
                mass_pairs[identity[-1][-2:]] += 1
                moment_inputs += 1
                for first, line in enumerate(entry['complete_tensor']):
                    for second, value in enumerate(line):
                        if value != '0':
                            moments[identity, first, second] += exact_value(value)
            if key == ORIGINAL.ORIGINAL.KEY:
                witness = prepared

        check(dots + '_all_separate_family_and_placement_Laurent_sums',
              all(sp.expand(value) == 0 for value in scalar.values()))
        check(dots + '_all_separate_family_and_placement_outer_moments',
              all(sp.expand(value) == 0 for value in moments.values()))
        check(dots + '_nonzero_input_control', scalar_inputs > 0 and moment_inputs > 0)
        check(dots + '_reported_moment_counts',
              len(moment_keys) == forest['forest_outer_moment_slots']
              and moment_inputs == forest['individually_nonzero_forest_outer_moment_tensors'])
        assert witness is not None

        # Independent massless-kite result: after its two explicitly
        # derived open triangle subtractions, the scalar poles are
        # 1/(12*epsilon**2)-1/(18*epsilon). The original word/orbit
        # multiplies this by I*EPS_UP/4 and the full f_lin tensor.
        witness_polynomial = defaultdict(lambda: sp.S.Zero)
        for (colour, degree, order, scalar_monomial, first, second), value in witness.items():
            if order >= 0 or scalar_monomial != (0, 0):
                continue
            assert colour == ((('B', 'x0', 'x1'), ('C', 'x0', 'x2'), ('E', 'x1', 'x2')), (('A', 'D'),))
            witness_polynomial[order, first, second] += value * sp.prod(
                component**power for component, power in zip(momentum, degree))
        for order, factor in ((-2, sp.Rational(1, 48)), (-1, -sp.Rational(1, 72))):
            for first in range(4):
                for second in range(4):
                    expected = (sp.I * epsilon[int(dots[1]), int(dots[2])] * factor
                                * sum(component**2 for component in momentum[:4])
                                * field_strength[second] if first == 1 else 0)
                    check(dots + f'_massless_witness_{order}_{first}_{second}',
                          sp.expand(witness_polynomial[order, first, second] - expected) == 0)
                    witness_checks += 1

        summaries[dots] = {
            'forest_packet': provenance, 'raw_packet': raw_provenance,
            'nonzero_graph_Laurent_entries': scalar_inputs,
            'independently_summed_scalar_slots': len(scalar),
            'nonzero_graph_outer_moment_tensors': moment_inputs,
            'independently_summed_outer_moment_slots': len(moment_keys),
            'nonzero_sums': 0,
            'observed_mass_power_pairs_in_nonzero_graph_moments': [
                {'powers': key, 'count': value} for key, value in sorted(mass_pairs.items())]}

    return {
        'scope': 'Independent complete strict-open-MS rank-three forest reaggregation and comparison to the separate massless original-witness poles; no finite source restoration inferred',
        'all_checks_pass': all(checks.values()), 'check_count': len(checks), 'checks': checks,
        'prepared_graph_pole_locality_checks': prepared_pole_checks,
        'independent_massless_witness_polynomial_checks': witness_checks,
        'massless_witness_double_pole': 'I*EPS_UP[source dots]*p^2*f_lin(v)/48',
        'massless_witness_simple_pole': '-I*EPS_UP[source dots]*p^2*f_lin(v)/72',
        'massless_witness_colour': 'delta_AD sum_(x,y,z) F_Bxy F_Cxz F_Eyz',
        'complete_reaggregations': summaries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    arguments = parser.parse_args()
    result = certificate()
    content = json.dumps(result, indent=2, sort_keys=True) + '\n'
    path = Path(__file__).with_suffix('.json')
    if arguments.check:
        assert path.read_text() == content
    else:
        path.write_text(content)
    print(json.dumps({key: result[key] for key in (
        'all_checks_pass', 'check_count', 'prepared_graph_pole_locality_checks',
        'independent_massless_witness_polynomial_checks')}, sort_keys=True))


if __name__ == '__main__':
    main()
