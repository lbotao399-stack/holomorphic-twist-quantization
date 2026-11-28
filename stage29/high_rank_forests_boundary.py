#!/usr/bin/env python3
"""Original-path prerequisites for the selected rank-three forest calculation.

The audit includes spinor-path edges carrying the identity in the hatted
Clifford algebra.  It does not calculate a proper pole or certify a
general-purpose forest contraction algorithm.  Two exact negative
controls show why ownership of gamma nodes alone is insufficient.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import itertools
import json
from pathlib import Path

import sympy as sp

import high_rank_sum as SUM

HERE = Path(__file__).resolve().parent


def original_spinor_paths(terms, lines, assignment, hatted_lines):
    """Trace every original bilinear and fermion propagator, including identities."""
    edges = []
    adjacency = defaultdict(list)
    endpoints = set()

    def add(first, second, owner, word_length):
        number = len(edges)
        edges.append((first, second, owner, word_length))
        adjacency[first].append(number)
        adjacency[second].append(number)

    for vertex, term in enumerate(terms):
        for number, (first, second, word) in enumerate(term.bilinears):
            first_node = (('c', vertex, number, 0) if first == 'c'
                          else ('s', vertex, first))
            second_node = (('c', vertex, number, 1) if second == 'c'
                           else ('s', vertex, second))
            if first == 'c':
                endpoints.add(first_node)
            if second == 'c':
                endpoints.add(second_node)
            add(first_node, second_node, ('v', vertex), len(word))

    for line, (first, second) in enumerate(lines):
        if terms[first[0]].slots[first[1]].f == 'L':
            add(('s', *first), ('s', *second), ('l', line), int(line in hatted_lines))

    for (vertex, slot), external in assignment:
        if terms[vertex].slots[slot].f == 'L':
            endpoints.add(('s', vertex, slot))

    used = set()
    paths = []

    def walk(start, closed):
        current = start
        sequence = []
        while True:
            available = [edge for edge in adjacency[current] if edge not in used]
            if not available:
                break
            assert len(available) == 1 or (closed and current == start)
            edge = available[0]
            used.add(edge)
            first, second, owner, length = edges[edge]
            following = second if current == first else first
            sequence.append({'owner': owner, 'hat_word_length': length,
                             'from': current, 'to': following})
            current = following
            if (closed and current == start) or (not closed and current in endpoints):
                break
        return {'closed': closed, 'endpoints': (start, current), 'edges': sequence}

    for endpoint in sorted(endpoints, key=str):
        if any(edge not in used for edge in adjacency[endpoint]):
            paths.append(walk(endpoint, False))
    for node in sorted(adjacency, key=str):
        if any(edge not in used for edge in adjacency[node]):
            paths.append(walk(node, True))
    assert len(used) == len(edges)
    return paths


def is_inner(owner, inner_lines, inner_vertices):
    return owner[1] in (inner_vertices if owner[0] == 'v' else inner_lines)


def path_boundary_issue(path, inner_lines, inner_vertices):
    """Report an outer edge between two inner gamma-bearing edges.

    The outer edge can carry zero hatted letters.  Its absence from an
    already assembled Clifford word does not remove the forest boundary.
    """
    owned = [is_inner(edge['owner'], inner_lines, inner_vertices)
             for edge in path['edges']]
    gamma_positions = [number for number, edge in enumerate(path['edges'])
                       if owned[number] and edge['hat_word_length']]
    if not gamma_positions:
        return False
    return any(not owned[number]
               for number in range(min(gamma_positions), max(gamma_positions) + 1))


def vertex_metadata(vertex):
    return [(tuple((slot.f, slot.col, slot.hat, slot.label) for slot in term.slots),
             term.order, term.mom_slots, term.hat_mom, term.bilinears, term.colour)
            for term in vertex.terms]


def negative_controls():
    dimension = SUM.MANY.OPEN.HAT_DIM
    epsilon = SUM.MANY.OPEN.EPSILON
    state = SUM.STATE

    identity = SUM.MANY.many_chains(((0, 0),))
    rank_three = SUM.MANY.many_chains(((0, 1, 2), (3, 0, 1, 2, 3)))
    assert identity == -dimension
    assert sp.expand(rank_three - (dimension - 6) * state) == 0

    records = []
    for outer_length, sewn, finite in ((0, identity, sp.Integer(2)),
                                      (3, sp.expand(rank_three).coeff(state, 1), sp.Integer(-2))):
        path = {'edges': [
            {'owner': ('v', 0), 'hat_word_length': 1},
            {'owner': ('l', 0), 'hat_word_length': outer_length},
            {'owner': ('v', 1), 'hat_word_length': 1}]}
        assert path_boundary_issue(path, set(), {0, 1})
        terminal_laurent = sp.expand((sewn / epsilon).subs(dimension, -2 * epsilon))
        assert terminal_laurent.coeff(epsilon, 0) == finite
        # Taking the pole AFTER terminal sewing would delete this finite
        # difference.  The correct inner open tensor has coefficient
        # 1/epsilon before either cograph is attached.
        records.append({
            'outer_hat_word_length': outer_length,
            'all_contracted_gamma_a_nodes_are_inner': True,
            'original_path_boundary_rejects_node_only_classification': True,
            'sewn_coefficient': str(sewn),
            'sewn_open_pole_after_dimension_substitution': str(terminal_laurent),
            'finite_difference_lost_by_terminal_pole_selection': str(finite)})
    return records


def certificate():
    data, externals, tasks, census = SUM.screened_graphs('fbarlambda2', (0, 0, 1), 'LV')
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    # Geometry and all forest-boundary data are independent of the two
    # literal dotted components.  Verify this on the original vertices.
    for first, second in itertools.product((0, 1), repeat=2):
        changed = SUM.ORIGINAL.original_data('fbarlambda2', (0, first, second))
        for family in ('E', 'Delta0'):
            check(f'dotted_metadata_{first}{second}_{family}',
                  vertex_metadata(data[family][0]) == vertex_metadata(changed[family][0]))

    records = []
    topology_counts = Counter()
    word_masks = Counter()
    hat_vector_counts = Counter()
    path_count = 0
    proper_graph_cases = 0
    length_five_paths = []

    for graph_number, (key, multiplicity, candidates) in enumerate(tasks):
        terms = SUM.ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        raw, loops = SUM.BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, topology = SUM.BASE.OLD.theta_basis(list(lines), raw, 2, loops)
        topology_counts[topology] += 1
        check(f'graph_{graph_number}_theta', topology == 'theta')
        local = []

        for scheme, substitution, inner in SUM.BASE.OLD.scheme_maps(topology):
            if inner is None:
                continue
            proper_graph_cases += 1
            inner_lines = {line for line in range(len(lines)) if classes[line] in inner}
            inner_vertices = {vertex for line in inner_lines for vertex, slot in lines[line]}
            hatted_vectors = []
            for line, (first, second) in enumerate(lines):
                slot = terms[first[0]].slots[first[1]]
                if slot.f != 'V' or not slot.hat:
                    continue
                inside = line in inner_lines
                hat_vector_counts['inner' if inside else 'outer'] += 1
                false_internal = (not inside and first[0] in inner_vertices
                                  and second[0] in inner_vertices)
                check(f'graph_{graph_number}_{scheme}_hat_vector_{line}', not false_internal)
                hatted_vectors.append({'line': line, 'inside': inside,
                                       'both_endpoint_vertices_inside':
                                       first[0] in inner_vertices and second[0] in inner_vertices})

            branch_records = []
            for branch_number, candidate in enumerate(candidates):
                paths = original_spinor_paths(terms, lines, assignment, set(candidate))
                path_records = []
                for number, path in enumerate(paths):
                    if path['closed']:
                        check(f'graph_{graph_number}_{scheme}_{branch_number}_closed_{number}',
                              not any(edge['hat_word_length'] for edge in path['edges']))
                        continue
                    path_count += 1
                    issue = path_boundary_issue(path, inner_lines, inner_vertices)
                    check(f'graph_{graph_number}_{scheme}_{branch_number}_path_{number}', not issue)
                    owners = ['I' if is_inner(edge['owner'], inner_lines, inner_vertices) else 'O'
                              for edge in path['edges']]
                    lengths = [edge['hat_word_length'] for edge in path['edges']]
                    mask = ''.join(owner * length for owner, length in zip(owners, lengths))
                    word_masks[mask] += 1
                    path_records.append({'original_edges': path['edges'],
                                         'edge_owners': owners, 'hat_word_lengths': lengths,
                                         'hat_letter_mask': mask,
                                         'outer_edge_between_inner_gamma_segments': issue})
                    if sum(lengths) == 5:
                        length_five_paths.append({'graph': graph_number, 'scheme': scheme,
                                                  'edge_owners': owners, 'hat_word_lengths': lengths})
                branch_records.append({'hatted_propagator_lines': candidate, 'paths': path_records})
            local.append({'scheme': scheme, 'inner_lines': sorted(inner_lines),
                          'inner_vertices': sorted(inner_vertices),
                          'hatted_vector_ownership': hatted_vectors, 'branches': branch_records})
        records.append({'graph': graph_number, 'original_key': key,
                        'original_multiplicity': multiplicity, 'proper_subgraphs': local})

    check('all_51_selected_graphs', len(tasks) == 51)
    check('all_102_graph_proper_subgraph_combinations', proper_graph_cases == 102)
    check('all_376_complete_open_paths', path_count == 376)
    check('inner_hatted_vector_count', hat_vector_counts['inner'] == 39)
    check('outer_hatted_vector_count', hat_vector_counts['outer'] == 23)
    check('all_eight_length_five_forest_paths', len(length_five_paths) == 8)

    controls = negative_controls()
    check('two_forbidden_sewing_controls_detected', len(controls) == 2)
    return {
        'scope': 'Original-path boundary prerequisites for the selected fbarlambda2 rank-three proper forests; no pole or prepared amplitude calculated',
        'all_checks_pass': all(checks.values()), 'check_count': len(checks), 'checks': checks,
        'complete_graph_census': census, 'selected_graph_topologies': dict(topology_counts),
        'proper_graph_cases': proper_graph_cases, 'complete_open_paths_checked': path_count,
        'hatted_letter_owner_masks': dict(sorted(word_masks.items())),
        'hatted_vector_ownership_counts': dict(hat_vector_counts),
        'length_five_original_paths': length_five_paths,
        'negative_controls': controls, 'original_graph_boundary_records': records,
        'limitation': 'This gate does not by itself implement open-tensor pole extraction, source/partner matching, auxiliary-mass subtraction, or finite restoration. It is not a general theorem for other graphs.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    arguments = parser.parse_args()
    result = certificate()
    encoded = (json.dumps(result, indent=2, sort_keys=True) + '\n').encode()
    path = Path(__file__).with_suffix('.json')
    audit_path = Path(__file__).with_suffix('.json.gz')
    compressed = gzip.compress(encoded, mtime=0)
    summary = {key: value for key, value in result.items()
               if key not in ('original_graph_boundary_records', 'checks')}
    summary.update(full_boundary_audit=audit_path.name,
                   uncompressed_sha256=hashlib.sha256(encoded).hexdigest(),
                   compressed_sha256=hashlib.sha256(compressed).hexdigest(),
                   uncompressed_bytes=len(encoded), compressed_bytes=len(compressed))
    summary_text = json.dumps(summary, indent=2, sort_keys=True) + '\n'
    if arguments.check:
        assert audit_path.read_bytes() == compressed
        assert gzip.decompress(audit_path.read_bytes()) == encoded
        assert path.read_text() == summary_text
    else:
        audit_path.write_bytes(compressed)
        path.write_text(summary_text)
    print(json.dumps({'all_checks_pass': result['all_checks_pass'],
                      'check_count': result['check_count'],
                      'proper_graph_cases': result['proper_graph_cases'],
                      'complete_open_paths_checked': result['complete_open_paths_checked']}, sort_keys=True))


if __name__ == '__main__':
    main()
