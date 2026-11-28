#!/usr/bin/env python3
"""Original three-gaugino source census and selected rank-three calculation.

The target is total barred momentum degree TWO.  The extra (2,3,3)
ordered-word pattern is retained with its complete even-chain expansion.
No statement about the rank-four sector or finite source restoration is
made by selecting this coefficient.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

import high_rank_sum as SUM
import high_rank_forests_boundary as BOUNDARY
import high_rank_forests as FORESTS

HERE = Path(__file__).resolve().parent


def screened_graphs(dots=(0, 0, 1)):
    data = SUM.ORIGINAL.original_data('barlambda3', dots)
    external = [('L', 0, 'C'), ('L', 1, 'D')]
    tasks, original, jobs = SUM.ORIGINAL.RUN.canonical_graphs(data, externals=external)
    kept = []
    counts = Counter()
    patterns = Counter()
    for key, multiplicity in tasks:
        reason = SUM.ORIGINAL.RUN.zero_reason(data, key)
        if reason:
            counts[reason] += 1
            continue
        terms = SUM.ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        momenta, loops = SUM.BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, mode = SUM.BASE.OLD.theta_basis(list(lines), momenta, 2, loops)
        possible = [line for line, (first, second) in enumerate(lines)
                    if terms[first[0]].slots[first[1]].f == 'L' and any(momenta[first][:2])]
        candidates = []
        for bits in itertools.product((0, 1), repeat=len(possible)):
            hatted = {line for line, bit in zip(possible, bits) if bit}
            paths, nodes, constants, external_nodes = SUM.ORIGINAL.HAT.chains(terms, lines, assignment, hatted)
            opened = [path for path in paths if not path['closed']]
            lengths = tuple(sorted(len(path['word']) for path in opened if path['word']))
            counts['all_original_propagator_branches'] += 1
            patterns[key[0], lengths] += 1
            if sum(lengths) % 2 == 0 and sum(length >= 3 and length % 2 == 1 for length in lengths) >= 2:
                assert lengths in ((3, 3), (3, 5), (2, 3, 3)), (key, lengths)
                assert all(not path['word'] for path in paths if path['closed'])
                candidates.append(tuple(sorted(hatted)))
                counts['rank_three_capable_branches'] += 1
                counts['rank_three_capable_' + key[0]] += 1
            else:
                counts['no_rank_three_pair_by_exact_word_capacity'] += 1
        if candidates:
            kept.append((key, multiplicity, candidates))
    return data, external, kept, {'original_contractions': original,
        'original_vertex_jobs': jobs, 'canonical_graphs': len(tasks),
        'capable_canonical_graphs': len(kept), 'counts': dict(counts),
        'all_open_word_length_patterns': [{'family': family, 'lengths': lengths, 'count': count}
            for (family, lengths), count in sorted(patterns.items())]}


def boundary_audit():
    data, external, tasks, census = screened_graphs()
    issues = []
    masks = Counter()
    topology_counts = Counter()
    path_count = 0
    vector_count = 0
    cases = 0
    records = []
    source_metadata_checks = 0
    for dots in itertools.product((0, 1), repeat=3):
        changed = SUM.ORIGINAL.original_data('barlambda3', dots)
        for family in ('E', 'Delta0'):
            assert BOUNDARY.vertex_metadata(data[family][0]) == BOUNDARY.vertex_metadata(changed[family][0])
            source_metadata_checks += 1
    for number, (key, multiplicity, candidates) in enumerate(tasks):
        terms = SUM.ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        raw, loops = SUM.BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, topology = SUM.BASE.OLD.theta_basis(list(lines), raw, 2, loops)
        topology_counts[topology] += 1
        assert topology == 'theta'
        omitted_inner = {line for line in range(len(lines)) if classes[line] in (0, 2)}
        omitted_vertices = {vertex for line in omitted_inner for vertex, slot in lines[line]}
        bridge = [line for line in range(len(lines)) if classes[line] == 1]
        assert len(bridge) == 1
        assert all(vertex in omitted_vertices for vertex, slot in lines[bridge[0]])
        assert not any(momenta[lines[bridge[0]][0]][2])
        graph_records = []
        for scheme, substitution, inner in SUM.BASE.OLD.scheme_maps(topology):
            if inner is None:
                continue
            cases += 1
            inner_lines = {line for line in range(len(lines)) if classes[line] in inner}
            inner_vertices = {vertex for line in inner_lines for vertex, slot in lines[line]}
            vectors = []
            for line, (first, second) in enumerate(lines):
                slot = terms[first[0]].slots[first[1]]
                if slot.f != 'V' or not slot.hat:
                    continue
                vector_count += 1
                bad = line not in inner_lines and first[0] in inner_vertices and second[0] in inner_vertices
                if bad:
                    issues.append({'graph': number, 'scheme': scheme, 'outer_vector_false_inner': line})
                vectors.append({'line': line, 'inner': line in inner_lines, 'false_inner': bad})
            branches = []
            for candidate in candidates:
                paths = BOUNDARY.original_spinor_paths(terms, lines, assignment, set(candidate))
                path_records = []
                for path in paths:
                    if path['closed']:
                        assert not any(edge['hat_word_length'] for edge in path['edges'])
                        continue
                    path_count += 1
                    owners = ['I' if BOUNDARY.is_inner(edge['owner'], inner_lines, inner_vertices) else 'O'
                              for edge in path['edges']]
                    lengths = [edge['hat_word_length'] for edge in path['edges']]
                    bad = BOUNDARY.path_boundary_issue(path, inner_lines, inner_vertices)
                    if bad:
                        issues.append({'graph': number, 'scheme': scheme,
                            'candidate': candidate, 'owners': owners, 'hat_lengths': lengths})
                    mask = ''.join(owner * length for owner, length in zip(owners, lengths))
                    masks[mask] += 1
                    path_records.append({'original_edges': path['edges'], 'edge_owners': owners,
                                         'hat_word_lengths': lengths, 'boundary_issue': bad})
                branches.append({'hatted_lines': candidate, 'paths': path_records})
            graph_records.append({'scheme': scheme, 'inner_lines': sorted(inner_lines),
                'inner_vertices': sorted(inner_vertices), 'hatted_vectors': vectors, 'branches': branches})
        records.append({'original_graph_key': key, 'multiplicity': multiplicity, 'proper_subgraphs': graph_records})
    return {'scope': 'Complete original three-gaugino to two-gaugino rank-three capacity and original path boundary audit',
            'external_momentum_degree': 2, 'census': census, 'topologies': dict(topology_counts),
            'graph_proper_cases': cases, 'full_open_paths': path_count,
            'hatted_vector_cases': vector_count, 'hat_letter_masks': dict(sorted(masks.items())),
            'boundary_issues': issues, 'source_metadata_checks': source_metadata_checks,
            'omitted_ac_scaleless_cographs': len(tasks),
            'original_graph_boundary_records': records}


class GauginoEngine(FORESTS.ForestEngine):
    def int2(self, degree, powers, first, cross, second):
        self.last_raw_integral = ('two', degree, tuple(powers), first, cross, second)
        return super().int2(degree, powers, first, cross, second)


def evaluator(engine, component_momenta):
    evaluate, forest_captures = FORESTS.forest_evaluator(component_momenta, include_raw=True)
    raw_captures = {}

    class Proxy(FORESTS.ForestProxy):
        def scheme_maps(self, kind):
            for entry in super().scheme_maps(kind):
                engine.current_scheme = entry[0]
                yield entry

        def eps_pow(self, power, series):
            engine.last_raw_dimension_power = power
            return SUM.BASE.OLD.eps_pow(power, series)

    def capture_raw(slot, tensor, series, factor):
        if engine.current_scheme == 'G' and factor and not tensor.is_zero:
            held, ledger = raw_captures.setdefault(id(slot), (slot, {}))
            identity = (engine.last_raw_integral, engine.last_raw_dimension_power)
            value = tensor * factor
            ledger[identity] = ledger[identity] + value if identity in ledger else value
        SUM.BASE.add_series(slot, tensor, series, factor)

    evaluate.__globals__['OLD'] = Proxy(component_momenta, True)
    evaluate.__globals__['add_series'] = capture_raw
    return evaluate, raw_captures, forest_captures


def run(dots=(0, 0, 1), component_momenta=True, limit=None, check=False):
    started = time.monotonic()
    boundary = boundary_audit()
    assert not boundary['boundary_issues']
    data, external, tasks, census = screened_graphs(dots)
    momenta = (tuple(tuple(int(index == component) for index in range(4))
                     for component in range(4)) * 2 if component_momenta else SUM.ORIGINAL.POINT)
    engine = GauginoEngine(momenta, external_degree=2)
    evaluate, raw_captures, forest_captures = evaluator(engine, component_momenta)
    total = {}
    moment_totals = {'raw': {}, 'strict_forests': {}}
    records = []
    for number, (key, multiplicity, candidates) in enumerate(tasks[:limit]):
        family, multiset, source_index, indices, lines, assignment = key
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data['family_signs'][family] * multiplicity, denominator)
        raw_captures.clear()
        forest_captures.clear()
        result = {}
        evaluate(engine, SUM.ORIGINAL.RUN.terms_for_key(data, key), list(lines), dict(assignment),
                 external, weight, result)
        SUM.BASE.merge(total.setdefault(family, {}), result)
        graph_moments = {}
        for name, captures in (('raw', raw_captures), ('strict_forests', forest_captures)):
            entries = []
            for group, colours in result.items():
                for colour, degrees in colours.items():
                    for degree, slot in degrees.items():
                        if id(slot) not in captures:
                            continue
                        for identity, tensor in captures[id(slot)][1].items():
                            if tensor.is_zero:
                                continue
                            target = (family, group, colour, degree, identity)
                            values = moment_totals[name]
                            values[target] = values[target] + tensor if target in values else tensor
                            entries.append({'moment_key': target,
                                'complete_tensor': [[str(SUM.BASE.QQ_I.to_sympy(value)) for value in row]
                                                    for row in tensor.objects()]})
            graph_moments[name] = entries
        encoded = SUM.BASE.encode(result)
        records.append({'original_graph_key': key, 'original_multiplicity': multiplicity,
            'hatted_branch_capacity': candidates, 'result': encoded,
            'nonzero_raw_moment_tensors': graph_moments['raw'],
            'nonzero_strict_forest_moment_tensors': graph_moments['strict_forests']})
        print(json.dumps({'graph': number + 1, 'of': len(tasks),
                          'nonzero_scalar_rows': FORESTS.nonzero_rows(encoded),
                          'nonzero_raw_moments': len(graph_moments['raw']),
                          'nonzero_forest_moments': len(graph_moments['strict_forests']),
                          'seconds': round(time.monotonic() - started, 3),
                          'statistics': dict(engine.statistics)}, sort_keys=True), flush=True)
    summaries = {}
    for name, values in moment_totals.items():
        nonzero = []
        parts = Counter()
        for key, tensor in sorted(values.items(), key=lambda item: str(item[0])):
            parts[key[0] + ':' + key[1]] += 1
            if tensor.is_zero:
                continue
            nonzero.append({'moment_key': key,
                'complete_tensor': [[str(SUM.BASE.QQ_I.to_sympy(value)) for value in row]
                                    for row in tensor.objects()]})
        field = 'nonzero_raw_moment_tensors' if name == 'raw' else 'nonzero_strict_forest_moment_tensors'
        summaries[name] = {'summed_moment_slots': len(values), 'slots_by_family_and_part': dict(parts),
            'individually_nonzero_graph_moment_tensors': sum(len(graph[field]) for graph in records),
            'nonzero_sum': nonzero, 'cancellation_before_remaining_scalar_integration': not nonzero}
    family_totals = {family: SUM.BASE.encode(value) for family, value in total.items()}
    result = {'scope': 'complete original pure-gauge-multiplet three-gaugino source to two-gaugino rank-three coefficient, mass-independent total barred momentum degree two',
        'source_dots': dots, 'external_momentum_degree': 2,
        'complete_graph_set': limit is None, 'all_eight_barred_components_symbolic': component_momenta,
        'state_invariant_retained': str(SUM.STATE), 'finite_restoration_included': False,
        'prescription': 'strict_open_MS', 'census': census,
        'boundary_summary': {key: value for key, value in boundary.items()
                             if key not in ('original_graph_boundary_records', 'census')},
        'original_graph_records': records, 'family_totals': family_totals,
        'nonzero_family_rows': {family: FORESTS.nonzero_rows(value) for family, value in family_totals.items()},
        'moment_summaries': summaries, 'statistics': dict(engine.statistics)}
    name = 'high_rank_gaugino_' + ''.join(map(str, dots)) + ('_polynomial' if component_momenta else '_fixture')
    name += '_limited' if limit is not None else ''
    path = HERE / (name + '.json.gz')
    encoded = (json.dumps(result, indent=2, sort_keys=True) + '\n').encode()
    compressed = gzip.compress(encoded, mtime=0)
    if check:
        assert path.read_bytes() == compressed
    else:
        path.write_bytes(compressed)
    assert gzip.decompress(compressed) == encoded
    print(json.dumps({'output': str(path), 'nonzero_family_rows': result['nonzero_family_rows'],
        'moment_counts': {name: [row['summed_moment_slots'], row['individually_nonzero_graph_moment_tensors'], len(row['nonzero_sum'])]
                          for name, row in summaries.items()},
        'uncompressed_sha256': hashlib.sha256(encoded).hexdigest(),
        'seconds': round(time.monotonic() - started, 3)}, sort_keys=True), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--boundary', action='store_true')
    parser.add_argument('--dots', default='001')
    parser.add_argument('--fixture', action='store_true')
    parser.add_argument('--limit', type=int)
    parser.add_argument('--check', action='store_true')
    arguments = parser.parse_args()
    if arguments.boundary:
        result = boundary_audit()
        encoded = (json.dumps(result, indent=2, sort_keys=True) + '\n').encode()
        path = HERE / 'high_rank_gaugino_boundary.json.gz'
        compressed = gzip.compress(encoded, mtime=0)
        if arguments.check:
            assert path.read_bytes() == compressed
        else:
            path.write_bytes(compressed)
        print(json.dumps({key: value for key, value in result.items() if key != 'original_graph_boundary_records'}, sort_keys=True))
    else:
        run(tuple(map(int, arguments.dots)), not arguments.fixture, arguments.limit, arguments.check)
