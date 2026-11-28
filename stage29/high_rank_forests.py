#!/usr/bin/env python3
"""Strict open-tensor proper forests for the selected cubic rank-three term.

Each contiguous inner Clifford segment is expanded while its spinor ends
remain open.  Only metric components already closed at that stage can
enter the internal dimension power of the pole selector.  The outer word
is sewn afterwards.  The original-path boundary certificate is a required
scope gate; this is not a forest algorithm for arbitrary interrupted paths.

The original graph generator, Majorana ordering, complete barred spinor
tensors, denominator Taylor terms and mass-power bookkeeping are reused
without modifying the frozen engine.  No constant-spinor continuation is
chosen, and finite source restoration is not included in strict MS.
"""
from __future__ import annotations

import argparse
import ast
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import inspect
import itertools
import json
import math
from pathlib import Path
import time
from types import FunctionType

import sympy as sp

import high_rank_sum as SUM
import high_rank_forests_boundary as BOUNDARY

HERE = Path(__file__).resolve().parent
BASE = SUM.BASE
OPEN = SUM.MANY.OPEN


@lru_cache(None)
def sew_inner_blade(left, blade, right):
    """Sew the displayed open inner antisymmetric matrix between outer words."""
    if not left:
        current = {((), blade): Fraction(1)}
    else:
        current = defaultdict(Fraction)
        for (metrics, outside), coefficient in OPEN.expand_word(left).items():
            for (extra, result), factor in OPEN.multiply_blades(outside, blade).items():
                current[(OPEN._metrics(metrics + extra), result)] += coefficient * factor
        current = {key: value for key, value in current.items() if value}
    for index in right:
        current = OPEN.gamma_right(current, index)
    return tuple((key, value) for key, value in current.items()
                 if SUM.MANY._state_rank_allowed(len(key[1])))


def inner_segment(word, inside):
    positions = [position for position, node in enumerate(word) if node in inside]
    if not positions:
        return word, (), ()
    first, last = min(positions), max(positions)
    assert all(node in inside for node in word[first:last + 1]), "interrupted inner word"
    return word[:first], word[first:last + 1], word[last + 1:]


def internal_metric_cycles(words, edges, inside):
    """Count loops closed in the original OPEN inner tensor, before sewing.

    `words` still contain uncontracted outer gamma letters and the open
    inner antisymmetric blades.  Consequently their labels are endpoints
    and cannot be counted as dimension factors.  Gaussian outer pairings
    remain explicitly tagged even on an inner denominator line.
    """
    endpoints = set(node for word in words for node in word)
    adjacency = defaultdict(list)
    for first, second, outer in edges:
        adjacency[first].append((second, outer))
        adjacency[second].append((first, outer))
    components = BASE.OLD._cycles(adjacency)
    return sum(not (set(nodes) & endpoints) and not outer and set(nodes) <= inside
               for nodes, outer in components)


@lru_cache(None)
def open_then_sewn_rank_three(words, label_edges, gaussian_pairs, inside):
    """Exact coefficient as (internal dimension power, outer power) pairs.

    The inner expansion retains ALL antisymmetric ranks.  In particular,
    a rank-two source tensor may become a rank-three terminal tensor.  Its
    open pole is never replaced by a scalar physical contraction.
    """
    inside = frozenset(inside)
    segments = [inner_segment(word, inside) for word in words]
    expansions = [tuple(OPEN.expand_word(segment).items())
                  for left, segment, right in segments]
    base_edges = tuple((first, second, False) for first, second in label_edges) + gaussian_pairs
    answer = defaultdict(Fraction)
    for inner_terms in itertools.product(*expansions):
        coefficient = math.prod(value for key, value in inner_terms)
        inner_edges = tuple(edge for (edges, blade), value in inner_terms for edge in edges)
        still_open = tuple(left + blade + right
                           for (left, segment, right), ((edges, blade), value)
                           in zip(segments, inner_terms))
        internal = internal_metric_cycles(still_open,
                    base_edges + tuple((first, second, False) for first, second in inner_edges), inside)
        sewn_expansions = [sew_inner_blade(left, blade, right)
                           for (left, segment, right), ((edges, blade), value)
                           in zip(segments, inner_terms)]
        for sewn_terms in itertools.product(*sewn_expansions):
            edges = tuple((first, second) for first, second, outer in base_edges) + inner_edges + tuple(
                edge for (extra, blade), value in sewn_terms for edge in extra)
            blades = tuple(blade for (extra, blade), value in sewn_terms)
            terminal = SUM.MANY.contract_blades(blades, edges)
            selected = sp.expand(terminal).coeff(SUM.STATE, 1)
            assert sp.expand(terminal - selected * SUM.STATE) == 0, terminal
            if not selected:
                continue
            factor = coefficient * math.prod(value for key, value in sewn_terms)
            for (power,), value in sp.Poly(selected, OPEN.HAT_DIM).terms():
                assert power >= internal, (words, inner_terms, sewn_terms, internal, terminal)
                answer[internal, power - internal] += factor * Fraction(value)
    return tuple((key, value) for key, value in sorted(answer.items()) if value)


def scoped_hat_value(words, label_edges, gaussian_pairs, node_in):
    labels = set(node for word in words for node in word)
    labels.update(node for edge in label_edges for node in edge)
    labels.update(node for first, second, outer in gaussian_pairs for node in (first, second))
    # Pure relabelling makes the memoization independent of original
    # tuple spellings, while preserving each ordered Clifford word.
    names = {node: index for index, node in enumerate(sorted(labels, key=str))}
    normalized_words = tuple(tuple(names[node] for node in word) for word in words)
    normalized_labels = tuple(sorted(tuple(sorted((names[first], names[second])))
                                     for first, second in label_edges))
    normalized_gaussian = tuple(sorted((min(names[first], names[second]),
                                       max(names[first], names[second]), outer)
                                      for first, second, outer in gaussian_pairs))
    inside = tuple(names[node] for node in sorted(labels, key=str) if node_in(node))
    return dict(open_then_sewn_rank_three(normalized_words, normalized_labels,
                                         normalized_gaussian, inside))


_hat_namespace = dict(BASE.OLD.TwoLoop.hat_pairs.__globals__)
_hat_namespace['hat_value2'] = scoped_hat_value
_original_pairings_with_open_tensor = FunctionType(BASE.OLD.TwoLoop.hat_pairs.__code__,
                                                 _hat_namespace, 'scoped_open_hat_pairs')


class ForestEngine(SUM.RankThreeEngine):
    def hat_pairs(self, structure, scheme, substitution, inner_lines, inner_vertices):
        result = _original_pairings_with_open_tensor(self, structure, scheme, substitution,
                                                     inner_lines, inner_vertices)
        result = {key: {power: value for power, value in row.items() if value}
                  for key, row in result.items() if any(row.values())}
        if scheme in ('G', 'L1'):
            control = super().hat_pairs(structure, scheme, substitution, inner_lines, inner_vertices)
            assert result == control, (structure, result, control)
            self.statistics['raw_terminal_crosschecks'] += 1
        return result


class ForestProxy(SUM.OriginalProxy):
    def __init__(self, component_momenta, include_raw):
        super().__init__(component_momenta)
        self.include_raw = include_raw

    def scheme_maps(self, kind):
        return [row for row in BASE.OLD.scheme_maps(kind)
                if self.include_raw or row[2] is not None]


def forest_evaluator(component_momenta, include_raw=False, prescription='strict_ms'):
    syntax = ast.parse(inspect.getsource(BASE.evaluate))
    changed = 0
    for node in ast.walk(syntax):
        if isinstance(node, ast.DictComp) and isinstance(node.key, ast.Name) and node.key.id == 'degree':
            assert len(node.generators) == 1 and len(node.generators[0].ifs) == 1
            if prescription == 'strict_ms':
                node.generators[0].ifs = [ast.parse('degree < 0', mode='eval').body]
            elif prescription == 'finite_internal_only':
                node.generators[0].ifs = [ast.parse('degree == 0 and internal >= 1 and special', mode='eval').body]
            else:
                raise ValueError(prescription)
            changed += 1
    assert changed == 1
    # Keep the two original overlapping proper subgraphs distinguishable.
    for node in ast.walk(syntax):
        if isinstance(node, ast.Constant) and node.value == 'CT':
            node.value = '__replace_forest_name__'
    class DistinguishForests(ast.NodeTransformer):
        def visit_Constant(self, node):
            return ast.copy_location(ast.Name(id='name', ctx=ast.Load()), node) if node.value == '__replace_forest_name__' else node
    syntax = DistinguishForests().visit(syntax)
    captures = {}

    def record_forest_moment(slot, tensor, integral, outer, selected, factor, inner_mass, outer_mass):
        if not factor or tensor.is_zero:
            return
        assert inner_mass + outer_mass == 0
        held_slot, ledger = captures.setdefault(id(slot), (slot, {}))
        for order, polynomial in selected.items():
            assert order == (-1 if prescription == 'strict_ms' else 0)
            for monomial, coefficient in polynomial.items():
                # A one-loop ultraviolet residue is local and contains
                # neither a mass logarithm nor a zeta constant.
                assert monomial == (0, 0)
                identity = (integral, outer, order, inner_mass, outer_mass)
                value = tensor * (factor * coefficient)
                ledger[identity] = ledger[identity] + value if identity in ledger else value

    class CaptureForestMoments(ast.NodeTransformer):
        def visit_Assign(self, node):
            if len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) and node.targets[0].id == 'product':
                capture = ast.parse('record_forest_moment(slot, tensor, (rank_outer, densities[2], 0), outer, selected, -count*coefficient, first[0], second[0])').body[0]
                return [node, ast.copy_location(capture, node)]
            return node
    syntax = CaptureForestMoments().visit(syntax)
    ast.fix_missing_locations(syntax)
    namespace = dict(BASE.evaluate.__globals__)
    namespace['OLD'] = ForestProxy(component_momenta, include_raw)
    namespace['record_forest_moment'] = record_forest_moment
    exec(compile(syntax, str(Path(BASE.__file__)), 'exec'), namespace)
    return namespace['evaluate'], captures


def nonzero_rows(rows):
    return sum(any(value != '0' for coefficient in row['coefficients']
                   for vector in coefficient['tensor'] for value in vector) for row in rows)


def run(dots=(0, 0, 1), component_momenta=False, limit=None, include_raw=False,
        prescription='strict_ms', check=False):
    started = time.monotonic()
    boundary = BOUNDARY.certificate()
    assert boundary['all_checks_pass']
    data, external, tasks, census = SUM.screened_graphs('fbarlambda2', dots, 'LV')
    momenta = (tuple(tuple(int(index == component) for index in range(4))
                     for component in range(4)) * 2 if component_momenta else SUM.ORIGINAL.POINT)
    engine = ForestEngine(momenta, external_degree=3)
    evaluate, captures = forest_evaluator(component_momenta, include_raw, prescription)
    totals = {}
    moment_totals = {}
    records = []
    for number, (key, multiplicity, candidates) in enumerate(tasks[:limit]):
        family, multiset, source_index, indices, lines, assignment = key
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data['family_signs'][family] * multiplicity, denominator)
        result = {}
        captures.clear()
        evaluate(engine, SUM.ORIGINAL.RUN.terms_for_key(data, key), list(lines), dict(assignment),
                 external, weight, result)
        BASE.merge(totals.setdefault(family, {}), result)
        rows = BASE.encode(result)
        moment_rows = []
        for group, colours in result.items():
            for colour, degrees in colours.items():
                for degree, slot in degrees.items():
                    if id(slot) not in captures:
                        continue
                    for identity, tensor in captures[id(slot)][1].items():
                        if tensor.is_zero:
                            continue
                        target = (family, group, colour, degree, identity)
                        moment_totals[target] = moment_totals[target] + tensor if target in moment_totals else tensor
                        moment_rows.append({'moment_key': target,
                            'complete_tensor': [[str(BASE.QQ_I.to_sympy(value)) for value in row]
                                                for row in tensor.objects()]})
        records.append({'key': key, 'multiplicity': multiplicity,
                        'hatted_branch_capacity': candidates, 'result': rows,
                        'nonzero_forest_outer_moment_tensors': moment_rows})
        print(json.dumps({'graph': number + 1, 'of': len(tasks), 'nonzero_rows': nonzero_rows(rows),
                          'seconds': round(time.monotonic() - started, 3),
                          'statistics': dict(engine.statistics)}, sort_keys=True), flush=True)
    family_totals = {family: BASE.encode(value) for family, value in totals.items()}
    nonzero_moments = []
    moment_counts = defaultdict(int)
    for key, tensor in sorted(moment_totals.items(), key=lambda item: str(item[0])):
        moment_counts[key[0] + ':' + key[1]] += 1
        if tensor.is_zero:
            continue
        nonzero_moments.append({'moment_key': key,
            'complete_tensor': [[str(BASE.QQ_I.to_sympy(value)) for value in row]
                                for row in tensor.objects()]})
    result = {'scope': 'mass-independent total barred external degree three local Taylor coefficient of the original fbarlambda2 rank-three state invariant',
              'complete_51_graph_set': limit is None, 'source_dots': dots,
              'all_eight_barred_components_symbolic': component_momenta,
              'prescription': prescription, 'raw_graphs_included': include_raw,
              'finite_source_restoration_matched': False,
              'state_invariant_retained': str(SUM.STATE),
              'boundary_gate_check_count': boundary['check_count'], 'census': census,
              'original_graph_records': records, 'family_totals': family_totals,
              'nonzero_family_rows': {family: nonzero_rows(rows) for family, rows in family_totals.items()},
              'forest_outer_moment_slots': len(moment_totals),
              'forest_outer_moment_slots_by_family_and_subgraph': dict(moment_counts),
              'individually_nonzero_forest_outer_moment_tensors': sum(len(record['nonzero_forest_outer_moment_tensors']) for record in records),
              'nonzero_summed_forest_outer_moments': nonzero_moments,
              'cancellation_before_outer_scalar_integration': not nonzero_moments,
              'statistics': dict(engine.statistics)}
    name = 'high_rank_forests_' + ''.join(map(str, dots)) + '_' + prescription
    name += '_polynomial' if component_momenta else '_fixture'
    name += '_raw' if include_raw else ''
    name += '_limited' if limit is not None else ''
    destination = HERE / (name + '.json.gz')
    encoded = (json.dumps(result, indent=2, sort_keys=True) + '\n').encode()
    compressed = gzip.compress(encoded, mtime=0)
    if check:
        assert destination.read_bytes() == compressed
    else:
        destination.write_bytes(compressed)
    assert gzip.decompress(compressed) == encoded
    print(json.dumps({'destination': str(destination), 'seconds': round(time.monotonic() - started, 3),
                      'nonzero_family_rows': result['nonzero_family_rows'],
                      'uncompressed_sha256': hashlib.sha256(encoded).hexdigest()}, sort_keys=True), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dots', default='001')
    parser.add_argument('--polynomial', action='store_true')
    parser.add_argument('--limit', type=int)
    parser.add_argument('--include-raw', action='store_true')
    parser.add_argument('--prescription', choices=('strict_ms', 'finite_internal_only'), default='strict_ms')
    parser.add_argument('--check', action='store_true')
    arguments = parser.parse_args()
    run(tuple(map(int, arguments.dots)), arguments.polynomial, arguments.limit,
        arguments.include_raw, arguments.prescription, arguments.check)
