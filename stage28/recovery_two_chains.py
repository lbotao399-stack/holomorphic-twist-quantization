#!/usr/bin/env python3
"""Exact terminal contraction of two constant-state hatted Clifford chains.

All antisymmetric Clifford ranks are retained. The sole imposed state
condition is the original common commuting spinor with symmetric charge
conjugation and unit scalar pairing. Higher contracted state invariants
remain explicit, and a Laurent operation refuses to invent their
dimensional continuation. This is not a diagram or source-counterterm
calculator, and it does not replace open-word sewing inside a forest.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import itertools
import json
from math import factorial
from pathlib import Path

import sympy as sp

import recovery_clifford as OPEN

HERE = Path(__file__).resolve().parent


def state_invariant(rank):
    """The fully contracted ordered rank-r bilinear squared, not a trace."""
    if rank == 0:
        return sp.S.One
    if (-1)**(rank*(rank+1)//2) == -1:
        return sp.S.Zero
    return sp.Symbol(f'constant_spinor_rank_{rank}_ordered_contraction')


def two_chains(first, second):
    """Contract two words after all remaining indices are paired dummies.

    Each label must occur exactly twice in the two displayed words. Labels
    may occur twice in one chain or once in each. In particular this is
    not an algorithm for discarding a free index inside a subgraph.
    """
    first, second = tuple(first), tuple(second)
    counts = Counter(first + second)
    if any(count != 2 for count in counts.values()):
        raise ValueError('Terminal words must have every dummy index exactly twice')
    summed = tuple(sorted(counts))
    answer = 0
    for (edges_a, blade_a), coefficient_a in OPEN.expand_word(first).items():
        for (edges_b, blade_b), coefficient_b in OPEN.expand_word(second).items():
            parent = {label: label for label in summed}
            def find(label):
                while parent[label] != label:
                    parent[label] = parent[parent[label]]
                    label = parent[label]
                return label
            for a, b in edges_a + edges_b:
                a, b = find(a), find(b)
                if a != b:
                    parent[max(a, b)] = min(a, b)
            left, left_sign = OPEN._blade(tuple(find(label) for label in blade_a))
            right, right_sign = OPEN._blade(tuple(find(label) for label in blade_b))
            if not left_sign or not right_sign:
                continue
            if left != right:
                raise AssertionError('Uncontracted antisymmetric indices remain')
            invariant = state_invariant(len(left))
            if invariant == 0:
                continue
            all_roots = {find(label) for label in summed}
            closed_cycles = len(all_roots - set(left))
            coefficient = coefficient_a * coefficient_b * left_sign * right_sign
            answer += (sp.Rational(coefficient.numerator, coefficient.denominator)
                       * OPEN.HAT_DIM**closed_cycles * invariant)
    return sp.expand(answer)


def laurent_with_state_data(expression, pole_order, state_series=None):
    """Require explicit continuation data for each surviving state tensor.

    This function operates only after full spinor sewing and all relevant
    local counterterms. It makes no claim that a generic constant-state
    tensor admits a particular analytic continuation.
    """
    if pole_order < 0:
        raise ValueError('Negative pole order')
    supplied = {} if state_series is None else dict(state_series)
    unresolved = expression.free_symbols - {OPEN.HAT_DIM}
    if unresolved - set(supplied):
        raise ValueError('Unspecified evanescent state tensors: '
                         + ', '.join(sorted(map(str, unresolved-set(supplied)))))
    continued = expression.subs(supplied, simultaneous=True).subs(OPEN.HAT_DIM, -2*OPEN.EPSILON)
    remaining = {symbol for symbol in continued.free_symbols
                 if symbol.name.startswith('constant_spinor_rank_')}
    if remaining:
        raise ValueError('State data still contain unresolved state tensors: '
                         + ', '.join(sorted(map(str, remaining))))
    return sp.expand(continued/OPEN.EPSILON**pole_order)


def original_real_eight_gammas():
    """Independent exact real Cl(0,8) matrices with the original C_hat=1."""
    identity = sp.eye(2)
    exchange = sp.Matrix([[0, 1], [1, 0]])
    diagonal = sp.diag(1, -1)
    antisymmetric = sp.Matrix([[0, 1], [-1, 0]])
    triples = ((antisymmetric, antisymmetric, antisymmetric),
               (identity, diagonal, antisymmetric),
               (identity, exchange, antisymmetric),
               (diagonal, antisymmetric, identity),
               (exchange, antisymmetric, identity),
               (antisymmetric, identity, diagonal),
               (antisymmetric, identity, exchange))
    return [sp.kronecker_product(*triple, diagonal) for triple in triples] + [
        sp.kronecker_product(sp.eye(8), antisymmetric)]


def signed_permutations(gammas):
    matrices = []
    for gamma in gammas:
        columns = []
        for column in range(gamma.cols):
            nonzero = [(row, int(gamma[row, column])) for row in range(gamma.rows)
                       if gamma[row, column] != 0]
            assert len(nonzero) == 1 and abs(nonzero[0][1]) == 1
            columns.append(nonzero[0])
        matrices.append(columns)
    return matrices


def bilinear(word, matrices, state):
    """Integer numerator with explicitly supplied squared state norm."""
    value = 0
    for column, amplitude in state.items():
        row = column
        coefficient = amplitude
        for index in reversed(word):
            row, sign = matrices[index][row]
            coefficient *= sign
        value += coefficient * state.get(row, 0)
    return value


def direct_sum(first, second, matrices, state):
    labels = tuple(sorted(set(first+second)))
    norm = sum(value*value for value in state.values())
    total = 0
    for assignment in itertools.product(range(len(matrices)), repeat=len(labels)):
        values = dict(zip(labels, assignment))
        total += bilinear(tuple(values[label] for label in first), matrices, state) * bilinear(
            tuple(values[label] for label in second), matrices, state)
    return sp.Rational(total, norm**2)


def direct_state_rank(rank, matrices, state):
    norm = sum(value*value for value in state.values())
    value = sum(bilinear(indices, matrices, state)**2
                for indices in itertools.combinations(range(len(matrices)), rank))
    return sp.Rational(factorial(rank)*value, norm**2)


def certificate():
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    n = OPEN.HAT_DIM
    check('two_scalar_chains_unit_normalization', two_chains((), ()) == 1)
    check('rank_one_pair_zero_by_transpose', two_chains(('m',), ('m',)) == 0)
    check('two_two_words_include_all_metric_contractions',
          two_chains(('m', 'n'), ('m', 'n')) == n)
    rank_three = two_chains(('m', 'n', 'r'), ('m', 'n', 'r'))
    check('rank_three_cross_chain_invariant_retained', rank_three == state_invariant(3))
    check('rank_three_orientation_sign_retained',
          two_chains(('m', 'n', 'r'), ('r', 'n', 'm')) == -state_invariant(3))
    rank_four = two_chains(('m', 'n', 'r', 's'), ('m', 'n', 'r', 's'))
    check('rank_four_cross_chain_and_scalar_parts_retained',
          rank_four == state_invariant(4) + 3*n*n - 2*n)
    check('same_momentum_three_word_rank_three_zero',
          two_chains(('m', 'm', 'r'), ('n', 'n', 'r')) == 0)

    rejected_free = rejected_state = False
    try:
        two_chains(('m', 'n'), ())
    except ValueError:
        rejected_free = True
    try:
        laurent_with_state_data(rank_three, 2)
    except ValueError:
        rejected_state = True
    check('unsewn_free_hat_indices_rejected', rejected_free)
    check('missing_state_continuation_not_silently_zeroed', rejected_state)
    rejected_dependent_state = False
    try:
        laurent_with_state_data(rank_three, 2, {state_invariant(3): state_invariant(4)})
    except ValueError:
        rejected_dependent_state = True
    check('state_substitution_cannot_hide_an_unresolved_rank', rejected_dependent_state)
    rejected_simultaneous_dependency = False
    try:
        laurent_with_state_data(rank_three, 2,
                               {state_invariant(3): state_invariant(4),
                                state_invariant(4): OPEN.EPSILON})
    except ValueError:
        rejected_simultaneous_dependency = True
    check('dependent_state_placeholders_are_not_implicit_series', rejected_simultaneous_dependency)
    check('explicit_supplied_series_is_used_exactly_without_a_default',
          laurent_with_state_data(rank_three, 2,
                                 {state_invariant(3): OPEN.EPSILON-2*OPEN.EPSILON**2})
          == 1/OPEN.EPSILON-2)
    check('fully_determined_scalar_Laurent_exact',
          laurent_with_state_data(two_chains(('m', 'n', 'm', 'n'), ()), 2)
          == -4 - 4/OPEN.EPSILON)

    gammas = original_real_eight_gammas()
    matrices = signed_permutations(gammas)
    states = ({0: 1}, {0: 1, 1: 1}, {0: 1, 1: -1})
    rank_data = []
    for state in states:
        measured = {state_invariant(rank): direct_state_rank(rank, matrices, state)
                    for rank in (3, 4)}
        rank_data.append(measured)
    check('same_unit_scalar_pairing_different_rank_three',
          [data[state_invariant(3)] for data in rank_data] == [42, 0, 0])

    # Every pairing pattern with at most six Clifford letters, and every
    # place to divide it into the two original fermion chains. The direct
    # comparator sums full signed-permutation matrices, not Clifford rules.
    complete_cases = []
    for pairs in range(4):
        for sequence in sorted(set(itertools.permutations(tuple(range(pairs))*2))):
            labels = tuple(f'm{value}' for value in sequence)
            for cut in range(len(labels)+1):
                complete_cases.append((labels[:cut], labels[cut:]))
    rank_four_cases = [
        (('a', 'b', 'c', 'd'), permutation)
        for permutation in itertools.permutations(('a', 'b', 'c', 'd'))]
    for case, (first, second) in enumerate(complete_cases+rank_four_cases):
        formal = two_chains(first, second)
        for index, state in enumerate(states):
            predicted = sp.expand(formal.subs(rank_data[index]).subs(n, 8))
            actual = direct_sum(first, second, matrices, state)
            check(f'full_two_chain_matrix_contraction_{case}_state_{index}', predicted == actual)

    return {'scope': 'Exact terminal two-chain Clifford contraction retaining all independent constant-state ranks. No physical loop coefficient or dimensional state continuation is selected.',
            'original_conventions': 'Clifford sign -1; symmetric C_hat; one common commuting constant spinor; scalar pairing1.',
            'general_algorithm': 'Expand each complete word into every antisymmetric Clifford rank; join all metric edges; retain the ordered contraction of equal-rank blades across the two chains. Internal repeated blade indices vanish exactly. Ranks with antisymmetric charge word vanish by the original commuting-state transpose identity.',
            'examples': {'two_rank_two_words': str(two_chains(('m', 'n'), ('m', 'n'))),
                         'two_rank_three_words': str(rank_three),
                         'reversed_rank_three_word': str(-rank_three),
                         'two_rank_four_words': str(rank_four),
                         'two_rank_four_words_fully_sewn_scalar_control': str(two_chains(('m', 'n', 'm', 'n'), ())),
                         'same_momentum_adjacent_pair': '0'},
            'state_invariant_definition': 'constant_spinor_rank_r_ordered_contraction = sum_(m1,...,mr) (s0^T C_hat Gamma^[m1...mr] s0)^2, antisymmetrization with weight1/r!. It is not the scalar of the matrix product Gamma^[...]Gamma_[...].',
            'formal_allowed_ranks': [rank for rank in range(17) if state_invariant(rank) != 0],
            'independent_matrix_checks': {'hatted_dimension': 8, 'spinor_dimension': 16,
                                          'all_pairing_patterns_through_six_letters_and_all_cuts': len(complete_cases),
                                          'all_rank_four_relative_permutations': len(rank_four_cases),
                                          'states': [{'integer_state_numerator': state,
                                                      'squared_norm': sum(value*value for value in state.values()),
                                                      'ordered_rank_three': str(data[state_invariant(3)]),
                                                      'ordered_rank_four': str(data[state_invariant(4)])}
                                                     for state, data in zip(states, rank_data)]},
            'forest_boundary': 'Use recovery_clifford.expand_word and multiply_blades on open counterterm spinor lines. Apply this terminal routine only after the remaining graphs and local source/partner terms have been sewn. Do not apply it to an inner subgraph with an open hat index.',
            'continuation_boundary': 'A surviving independent state tensor requires specified evanescent normalization and source mixing. The Laurent helper rejects missing data rather than choosing zero or extrapolating an integer-dimensional example.',
            'check_count': len(checks), 'all_pass': all(checks.values()), 'checks': checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    output = json.dumps(result, indent=2)+'\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == output, 'recovery_two_chains.json differs'
    else:
        path.write_text(output)
    print(json.dumps({'check_count': result['check_count'], 'all_pass': result['all_pass']}), flush=True)


if __name__ == '__main__':
    main()
