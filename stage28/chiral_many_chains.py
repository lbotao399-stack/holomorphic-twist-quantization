#!/usr/bin/env python3
"""Exact terminal contraction of any finite number of original hat chains.

The common commuting constant spinor has symmetric charge conjugation and
unit scalar pairing.  Connected antisymmetric-state contraction graphs are
retained as independent symbols.  No matrix trace, extra Fierz quotient,
integer-dimension continuation, or physical graph coefficient is selected.
Open subgraphs must still be sewn before this terminal operation is used.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

import recovery_clifford as OPEN
import recovery_two_chains as TWO

GRAPH_PREFIX = 'constant_spinor_graph_ranks_'


def _normalise_network(words, metric_edges=()):
    """Require a complete Einstein pairing, including explicit metric legs."""
    words = tuple(tuple(word) for word in words)
    metric_edges = tuple(tuple(edge) for edge in metric_edges)
    if any(len(edge) != 2 for edge in metric_edges):
        raise ValueError('Each metric edge must have two endpoints')
    labels = tuple(x for word in words for x in word) + tuple(
        x for edge in metric_edges for x in edge)
    counts = Counter(labels)
    if any(count != 2 for count in counts.values()):
        raise ValueError('Every terminal dummy must occur exactly twice')
    names = {label: i for i, label in enumerate(dict.fromkeys(labels))}
    return (tuple(tuple(names[x] for x in word) for word in words),
            tuple(tuple(names[x] for x in edge) for edge in metric_edges),
            len(names))


def _state_rank_allowed(rank):
    return (-1)**(rank*(rank+1)//2) == 1


def _graph_symbol(ranks, edge_counts):
    if len(ranks) == 2:
        assert ranks[0] == ranks[1] == edge_counts[0]
        return TWO.state_invariant(ranks[0])
    return sp.Symbol(GRAPH_PREFIX + '_'.join(map(str, ranks))
                     + '__edges__' + '_'.join(map(str, edge_counts)))


def invariant_graph(symbol):
    """Return the exact canonical antisymmetric blades defining a symbol."""
    name = str(symbol)
    if name.startswith('constant_spinor_rank_') and name.endswith('_ordered_contraction'):
        rank = int(name[len('constant_spinor_rank_'):-len('_ordered_contraction')])
        return (tuple(range(rank)), tuple(range(rank)))
    if not name.startswith(GRAPH_PREFIX):
        raise ValueError('Not a recorded constant-spinor graph invariant')
    rank_text, edge_text = name[len(GRAPH_PREFIX):].split('__edges__')
    ranks = tuple(map(int, rank_text.split('_')))
    edge_counts = tuple(map(int, edge_text.split('_')))
    if len(edge_counts) != len(ranks)*(len(ranks)-1)//2:
        raise ValueError('Malformed graph edge list')
    blades = [[] for _ in ranks]
    edge = 0
    position = 0
    for first in range(len(ranks)):
        for second in range(first+1, len(ranks)):
            count = edge_counts[position]
            position += 1
            if count < 0:
                raise ValueError('Negative edge multiplicity')
            for _ in range(count):
                blades[first].append(edge)
                blades[second].append(edge)
                edge += 1
    if tuple(map(len, blades)) != ranks:
        raise ValueError('Graph ranks do not match its edge multiplicities')
    return tuple(map(tuple, blades))


@lru_cache(None)
def _canonical_connected(blades):
    """Canonical connected multigraph and its full antisymmetric sign.

    Vertices are commuting copies of the same state bilinear.  Their
    valences first determine ordered rank classes.  Every permutation
    within those classes is tried.  Parallel-edge permutations flip two
    blades and therefore have product sign +1.  An automorphism with
    negative total slot sign makes this invariant identically zero.
    """
    ranks = tuple(map(len, blades))
    ends = defaultdict(list)
    for vertex, blade in enumerate(blades):
        for label in blade:
            ends[label].append(vertex)
    assert all(len(vertices) == 2 and vertices[0] != vertices[1]
               for vertices in ends.values())
    classes = [tuple(i for i, rank in enumerate(ranks) if rank == value)
               for value in sorted(set(ranks))]
    smallest = None
    signs = set()
    for blocks in product(*(permutations(group) for group in classes)):
        order = tuple(vertex for block in blocks for vertex in block)
        positions = {old: new for new, old in enumerate(order)}
        between = defaultdict(list)
        for label, (first, second) in ends.items():
            pair = tuple(sorted((positions[first], positions[second])))
            between[pair].append(label)
        edge_counts = tuple(len(between[first, second])
                            for first in range(len(blades))
                            for second in range(first+1, len(blades)))
        key = (tuple(ranks[vertex] for vertex in order), edge_counts)
        if smallest is not None and key > smallest:
            continue
        edge_labels = {}
        for first in range(len(blades)):
            for second in range(first+1, len(blades)):
                for label in sorted(between[first, second]):
                    edge_labels[label] = len(edge_labels)
        sign = 1
        for vertex in order:
            _, parity = OPEN._blade(tuple(edge_labels[label] for label in blades[vertex]))
            sign *= parity
        if smallest is None or key < smallest:
            smallest, signs = key, {sign}
        else:
            signs.add(sign)
    if len(signs) == 2:
        return sp.S.Zero
    return next(iter(signs))*_graph_symbol(*smallest)


def _contract_term(blades, metric_edges, number_of_labels):
    parent = list(range(number_of_labels))

    def find(label):
        while parent[label] != label:
            parent[label] = parent[parent[label]]
            label = parent[label]
        return label

    for first, second in metric_edges:
        first, second = find(first), find(second)
        if first != second:
            parent[max(first, second)] = min(first, second)
    remaining = []
    for blade in blades:
        roots = tuple(find(label) for label in blade)
        if len(set(roots)) != len(roots) or not _state_rank_allowed(len(roots)):
            return sp.S.Zero
        if roots:
            remaining.append(roots)
    endpoints = defaultdict(list)
    for vertex, blade in enumerate(remaining):
        for label in blade:
            endpoints[label].append(vertex)
    if any(len(vertices) != 2 for vertices in endpoints.values()):
        raise AssertionError('A metric component has unpaired blade endpoints')
    roots = {find(label) for label in range(number_of_labels)}
    result = OPEN.HAT_DIM**len(roots-set(endpoints))
    neighbours = [set() for _ in remaining]
    for first, second in endpoints.values():
        neighbours[first].add(second)
        neighbours[second].add(first)
    unseen = set(range(len(remaining)))
    while unseen:
        component = {min(unseen)}
        stack = list(component)
        while stack:
            vertex = stack.pop()
            for adjacent in neighbours[vertex]-component:
                component.add(adjacent)
                stack.append(adjacent)
        unseen -= component
        component_blades = tuple(remaining[vertex] for vertex in sorted(component))
        # Pure dummy relabelling preserves each blade's displayed order.
        names = {label: i for i, label in enumerate(dict.fromkeys(
            label for blade in component_blades for label in blade))}
        component_blades = tuple(tuple(names[label] for label in blade)
                                 for blade in component_blades)
        result *= _canonical_connected(component_blades)
        if result == 0:
            return sp.S.Zero
    return result


@lru_cache(None)
def _many_chains(words, metric_edges, number_of_labels):
    expansions = [tuple((key, value) for key, value in OPEN.expand_word(word).items()
                        if _state_rank_allowed(len(key[1]))) for word in words]
    answer = sp.S.Zero
    for terms in product(*expansions):
        edges = metric_edges + tuple(edge for (extra_edges, _), _ in terms
                                     for edge in extra_edges)
        blades = tuple(blade for (_, blade), _ in terms)
        coefficient = sp.prod(sp.Rational(value.numerator, value.denominator)
                              for _, value in terms)
        answer += coefficient*_contract_term(blades, edges, number_of_labels)
    return sp.expand(answer)


def many_chains(words, metric_edges=()):
    """Full terminal product of arbitrarily many ordered gamma-word bilinears.

    All labels must have exactly two occurrences across words and optional
    explicit metrics.  A label occurring twice in one word is permitted.
    The number of chains is unrestricted; empty chains have scalar value1.
    """
    return _many_chains(*_normalise_network(words, metric_edges))


def contract_blades(blades, metric_edges=()):
    """Terminal contraction when each supplied word is already antisymmetric."""
    blades, edges, count = _normalise_network(blades, metric_edges)
    return sp.expand(_contract_term(blades, edges, count))


def laurent_with_state_data(expression, pole_order, state_series=None):
    """Use explicitly supplied Laurent polynomials; invent no state data.

    Substitution is simultaneous.  A residual state symbol, a new unknown
    coefficient, an unspecified-order remainder, or a non-polynomial
    continuation is rejected.  A supplied polynomial is the explicitly
    chosen data, not an inferred fit to integer-dimensional matrix values.
    """
    if not isinstance(pole_order, int) or pole_order < 0:
        raise ValueError('Pole order must be a nonnegative integer')
    expression = sp.sympify(expression)
    supplied = {} if state_series is None else dict(state_series)
    states = {symbol for symbol in expression.free_symbols
              if symbol.name.startswith('constant_spinor_')}
    missing = states-set(supplied)
    if missing:
        raise ValueError('Unspecified state continuations: '+', '.join(sorted(map(str, missing))))
    continued = expression.subs(supplied, simultaneous=True).subs(
        OPEN.HAT_DIM, -2*OPEN.EPSILON)
    unknown = continued.free_symbols-{OPEN.EPSILON}
    if unknown:
        raise ValueError('Unresolved state tensors or continuation coefficients: '
                         + ', '.join(sorted(map(str, unknown))))
    if continued.has(sp.Order):
        raise ValueError('An unspecified series remainder is not explicit continuation data')
    if continued.has(sp.Float):
        raise ValueError('State continuation coefficients must be exact numbers')
    continued = sp.expand(continued)
    for term in sp.Add.make_args(continued):
        power = term.as_powers_dict().get(OPEN.EPSILON, sp.S.Zero)
        coefficient = term/OPEN.EPSILON**power
        if (power.is_Integer is not True or coefficient.is_number is not True
                or coefficient.is_finite is not True):
            raise ValueError('Continuation must have explicit exact finite Laurent coefficients')
    return sp.expand(continued/OPEN.EPSILON**pole_order)


@lru_cache(None)
def _matrix_permutations():
    return TWO.signed_permutations(TWO.original_real_eight_gammas())


@lru_cache(None)
def _matrix_tensor(pattern, state_tuple, antisymmetric):
    """Full matrix bilinear, independently evaluated at every index tuple."""
    state = dict(state_tuple)
    count = len(set(pattern))
    answer = np.zeros((8,)*count, dtype=np.int64)
    for assignment in product(range(8), repeat=count):
        word = tuple(assignment[label] for label in pattern)
        if antisymmetric and len(set(word)) != len(word):
            continue
        answer[assignment] = TWO.bilinear(word, _matrix_permutations(), state)
    answer.setflags(write=False)
    return answer


def direct_matrix_contraction(words, state, metric_edges=(), antisymmetric=False):
    """Independent complete Cl(0,8) matrix sum with checked integer bounds."""
    words, edges, count = _normalise_network(words, metric_edges)
    norm = sum(value*value for value in state.values())
    if norm == 0:
        raise ValueError('Zero state')
    # Each real gamma word is orthogonal, so every bilinear has magnitude
    # at most norm.  This also bounds every integer einsum intermediate.
    if 8**count*norm**len(words) > np.iinfo(np.int64).max:
        raise OverflowError('Direct matrix fixture exceeds the exact int64 bound')
    if not words and not edges:
        return sp.S.One
    args = []
    for word in words:
        labels = tuple(dict.fromkeys(word))
        names = {label: i for i, label in enumerate(labels)}
        pattern = tuple(names[label] for label in word)
        args.extend((_matrix_tensor(pattern, tuple(sorted(state.items())), antisymmetric), list(labels)))
    for first, second in edges:
        args.extend((np.eye(8, dtype=np.int64), [first, second]))
    value = int(np.einsum(*args, [], optimize=True))
    return sp.Rational(value, norm**len(words))


@lru_cache(None)
def _matrix_invariant(symbol, state_tuple):
    return direct_matrix_contraction(invariant_graph(symbol), dict(state_tuple), antisymmetric=True)


def _evaluate_at_matrices(expression, state):
    substitution = {symbol: _matrix_invariant(symbol, tuple(sorted(state.items())))
                    for symbol in expression.free_symbols if symbol != OPEN.HAT_DIM}
    return sp.expand(expression.subs(substitution).subs(OPEN.HAT_DIM, 8))


def _pairing_patterns(pair_count):
    def match(remaining, pairs):
        if not remaining:
            labels = [None]*(2*pair_count)
            for label, (first, second) in enumerate(pairs):
                labels[first] = labels[second] = label
            yield tuple(labels)
            return
        first = remaining[0]
        for index in range(1, len(remaining)):
            second = remaining[index]
            yield from match(remaining[1:index]+remaining[index+1:], pairs+((first, second),))
    yield from match(tuple(range(2*pair_count)), ())


def _cuts(sequence, chain_count):
    for cuts in combinations_with_replacement(range(len(sequence)+1), chain_count-1):
        ends = (0,)+cuts+(len(sequence),)
        yield tuple(sequence[ends[i]:ends[i+1]] for i in range(chain_count))


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    def rejects(name, operation):
        try:
            operation()
        except ValueError:
            check(name, True)
        else:
            check(name, False)

    n = OPEN.HAT_DIM
    rank_three = TWO.state_invariant(3)
    rank_four = TWO.state_invariant(4)
    three = (('a', 'b', 'c'), ('a', 'd', 'e'), ('b', 'c', 'd', 'e'))
    tetrahedron = (('a', 'b', 'c'), ('a', 'd', 'e'), ('b', 'd', 'f'), ('c', 'e', 'f'))
    double_cycle = (('a', 'b', 'c'), ('a', 'b', 'd'), ('c', 'e', 'f'), ('d', 'e', 'f'))
    three_four = (('a', 'b', 'c', 'd'), ('a', 'b', 'e', 'f'), ('c', 'd', 'e', 'f'))
    bipartite = (('a', 'b', 'c'), ('d', 'e', 'f'), ('g', 'h', 'i'),
                 ('a', 'd', 'g'), ('b', 'e', 'h'), ('c', 'f', 'i'))
    connected_three = contract_blades(three)
    connected_four = contract_blades(tetrahedron)
    connected_cycle = contract_blades(double_cycle)
    check('zero_chains_scalar_one', many_chains(()) == 1)
    check('arbitrary_empty_chains_scalar_one', many_chains(((),)*17) == 1)
    check('explicit_closed_metric_cycle_dimension', many_chains((), (('a', 'b'), ('b', 'a'))) == n)
    check('two_explicit_closed_metric_cycles', many_chains((), (('a', 'a'), ('b', 'c'), ('c', 'b'))) == n**2)
    check('raw_two_chain_rank_four_matches_existing', many_chains((('a', 'b', 'c', 'd'),)*2) == rank_four+3*n*n-2*n)
    check('connected_three_chain_state_symbol_retained', len(connected_three.free_symbols) == 1 and str(next(iter(connected_three.free_symbols))).startswith(GRAPH_PREFIX))
    check('raw_three_chain_metric_part_not_lost', sp.expand(many_chains(three)-connected_three+2*rank_three) == 0)
    check('connected_four_chain_state_symbol_retained', len(connected_four.free_symbols) == 1 and str(next(iter(connected_four.free_symbols))).startswith(GRAPH_PREFIX))
    check('tetrahedron_not_replaced_by_pairwise_square', connected_four != rank_three**2)
    check('two_distinct_connected_four_chain_graphs_retained', connected_four != connected_cycle and connected_cycle != rank_three**2)
    check('disconnected_two_rank_three_graphs_factor_exactly', many_chains((('a', 'b', 'c'),)*2+(('d', 'e', 'f'),)*2) == rank_three**2)
    check('closed_metric_loop_times_three_chain_graph', contract_blades(three, (('z', 'z'),)) == n*connected_three)
    for rank in range(17):
        blade = tuple(range(rank))
        check(f'all_rank_two_vertex_normalization_{rank}',
              contract_blades((blade, blade)) == TWO.state_invariant(rank))
    check('sign_reversing_six_chain_bipartite_graph_zero', contract_blades(bipartite) == 0)
    check('same_zero_from_full_six_original_words', many_chains(bipartite) == 0)
    rejects('free_terminal_index_rejected', lambda: many_chains((('a',),)))
    rejects('four_occurrences_not_an_Einstein_pairing', lambda: many_chains((('a', 'a'), ('a', 'a'))))
    rejects('incomplete_explicit_metric_pairing_rejected', lambda: many_chains((('a',),), (('a', 'b'),)))
    rejects('malformed_metric_edge_rejected', lambda: many_chains((), (('a', 'b', 'c'),)))
    rejects('missing_three_chain_continuation_rejected', lambda: laurent_with_state_data(connected_three, 2))
    rejects('missing_four_chain_continuation_rejected', lambda: laurent_with_state_data(connected_four, 2))
    third_symbol = next(iter(connected_three.free_symbols))
    fourth_symbol = next(iter(connected_four.free_symbols))
    rejects('new_graph_symbol_introduced_by_data_rejected', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: fourth_symbol}))
    rejects('simultaneous_graph_placeholder_dependency_rejected', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: fourth_symbol, fourth_symbol: OPEN.EPSILON}))
    rejects('old_rank_symbol_introduced_by_new_data_rejected', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: rank_three}))
    rejects('new_graph_symbol_introduced_by_old_data_rejected', lambda: laurent_with_state_data(rank_three, 2, {rank_three: fourth_symbol}))
    rejects('unspecified_continuation_coefficient_rejected', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: sp.Symbol('unfixed_coefficient')*OPEN.EPSILON}))
    rejects('unexpanded_continuation_function_rejected', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: sp.sin(OPEN.EPSILON)}))
    rejects('unspecified_series_remainder_rejected', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: OPEN.EPSILON+sp.Order(OPEN.EPSILON**2)}))
    rejects('undefined_function_at_zero_is_not_numerical_data', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: sp.Function('unspecified_state_value')(0)}))
    rejects('floating_point_state_data_rejected', lambda: laurent_with_state_data(connected_three, 2, {third_symbol: sp.Float('0.125')*OPEN.EPSILON}))
    for label, invalid in (('nan', sp.nan), ('positive_infinity', sp.oo),
                           ('negative_infinity', -sp.oo), ('complex_infinity', sp.zoo)):
        rejects(f'nonfinite_state_data_{label}_rejected',
                lambda invalid=invalid: laurent_with_state_data(connected_three, 2, {third_symbol: invalid}))
    check('explicit_graph_continuation_used_without_default', laurent_with_state_data(third_symbol, 2, {third_symbol: OPEN.EPSILON-2*OPEN.EPSILON**2}) == 1/OPEN.EPSILON-2)
    check('closed_dimension_Laurent_is_exact', laurent_with_state_data(n*n-2*n, 2) == 4+4/OPEN.EPSILON)

    # All vertex permutations and all local slot orientations of the two
    # genuinely connected new graphs; no finite-dimensional identity used.
    for graph_name, blades, invariant in (('three', three, connected_three), ('four', tetrahedron, connected_four)):
        for case, order in enumerate(permutations(range(len(blades)))):
            check(f'{graph_name}_commuting_vertex_permutation_{case}', contract_blades(tuple(blades[i] for i in order)) == invariant)
        for case, ordered in enumerate(product(*(permutations(blade) for blade in blades))):
            parity = 1
            for original, changed in zip(blades, ordered):
                positions = {label: i for i, label in enumerate(original)}
                parity *= OPEN._blade(tuple(positions[label] for label in changed))[1]
            check(f'{graph_name}_all_local_blade_orientations_{case}', contract_blades(ordered) == parity*invariant)

    states = ({0: 1}, {0: 1, 1: 1}, {0: 1, 1: -1}, {0: 1, 1: 2, 5: -1, 9: 1})
    small_count = 0
    old_count = 0
    for pair_count in range(4):
        for pattern in _pairing_patterns(pair_count):
            for chain_count in range(1, 5):
                for words in _cuts(pattern, chain_count):
                    formal = many_chains(words)
                    for index, state in enumerate(states[:3]):
                        check(f'complete_small_original_matrix_case_{small_count}_state_{index}',
                              _evaluate_at_matrices(formal, state) == direct_matrix_contraction(words, state))
                    if chain_count == 2:
                        check(f'compatibility_with_frozen_two_chain_algorithm_{old_count}', formal == TWO.two_chains(*words))
                        old_count += 1
                    small_count += 1

    connected_examples = {}
    for name, words in (('three_ranks_3_3_4', three), ('four_rank_three_tetrahedron', tetrahedron),
                        ('four_rank_three_double_cycle', double_cycle), ('three_rank_four_triangle', three_four),
                        ('six_rank_three_bipartite', bipartite)):
        raw = many_chains(words)
        blades = contract_blades(words)
        values = []
        for index, state in enumerate(states):
            raw_value = direct_matrix_contraction(words, state)
            blade_value = direct_matrix_contraction(words, state, antisymmetric=True)
            check(f'{name}_full_unexpanded_matrix_state_{index}', _evaluate_at_matrices(raw, state) == raw_value)
            check(f'{name}_full_antisymmetric_matrix_state_{index}', _evaluate_at_matrices(blades, state) == blade_value)
            values.append({'state_numerator': state, 'squared_norm': sum(value*value for value in state.values()),
                           'raw_word_value': str(raw_value), 'antisymmetric_graph_value': str(blade_value)})
        connected_examples[name] = {'original_words': words, 'full_formal_value': str(raw),
                                   'antisymmetric_graph_value': str(blades), 'matrix_values': values}

    metric_fixtures = (((), (('a', 'b'), ('b', 'a'))),
                       ((('a', 'b'), ('c', 'd')), (('a', 'c'), ('b', 'd'))),
                       (three, (('z', 'z'),)))
    for case, (words, metrics) in enumerate(metric_fixtures):
        formal = many_chains(words, metrics)
        for index, state in enumerate(states):
            check(f'explicit_metric_network_full_matrix_{case}_state_{index}',
                  _evaluate_at_matrices(formal, state) == direct_matrix_contraction(words, state, metrics))

    symbols = sorted(set().union(*(many_chains(words).free_symbols for words in
                                  (three, tetrahedron, double_cycle, three_four)))-{n}, key=str)
    return {
        'scope': 'Terminal contraction of any finite number of original constant-spinor chains, preserving connected antisymmetric-state contraction graphs. No physical amplitude, extra Fierz quotient, or dimensional continuation is selected.',
        'original_conventions': 'Clifford sign -1; symmetric hatted charge matrix; one common commuting constant spinor; scalar pairing1.',
        'algorithm': 'Expand every complete word into all antisymmetric ranks. Join all metric edges. Zero-endpoint metric components give d_minus_four; two-endpoint components connect blade vertices. Preserve local antisymmetric signs, canonically relabel commuting vertices, factor disconnected components, and retain each connected state graph. A sign-reversing graph automorphism is an exact zero.',
        'two_chain_compatibility': 'Every two-vertex rank-r graph is exactly the existing ordered rank-r contraction, including its full ordered-index normalization.',
        'state_graph_definitions': {str(symbol): {'canonical_antisymmetric_blades': invariant_graph(symbol),
                                                  'definition': 'Sum every graph edge index in the product of the displayed distinct constant-spinor bilinears, each antisymmetrized with weight1/r!.'}
                                    for symbol in symbols},
        'connected_examples': connected_examples,
        'independent_matrix_checks': {'hatted_dimension': 8, 'spinor_dimension': 16,
                                      'all_pairings_through_six_letters_and_all_weak_cuts_into_one_to_four_chains': small_count,
                                      'states_for_complete_small_census': 3,
                                      'compatibility_cases_with_frozen_two_chain_routine': old_count,
                                      'additional_connected_examples': len(connected_examples),
                                      'states_for_connected_examples': len(states),
                                      'matrix_arithmetic': 'Full signed-permutation matrix bilinears and integer tensor contractions with a checked int64 bound; no formal graph reduction is used in this comparator.'},
        'continuation_guard': 'Simultaneous substitution must leave only an explicit Laurent polynomial in epsilon with exact finite numerical coefficients. Missing state symbols, new graph/rank symbols introduced by another series, undefined functions even at zero, unknown coefficients, Float, nan, infinities and unspecified-order remainders are rejected.',
        'forest_boundary': 'Terminal only. Open Clifford words and hatted momentum tensors must survive proper-subgraph Taylor expansion and counterterm sewing. This module changes no frozen graph engine or source prescription.',
        'remaining_physical_input': 'A surviving connected state graph still needs independently specified continuation and compatible source/contact normalization, or a proof that its coefficient cancels in the complete physical graph sum.',
        'check_count': len(checks), 'all_pass': all(checks.values()), 'checks': checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    content = json.dumps(result, indent=2)+'\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == content, 'chiral_many_chains.json differs'
    else:
        path.write_text(content)
    print(json.dumps({'check_count': result['check_count'], 'all_pass': result['all_pass']}))


if __name__ == '__main__':
    main()
