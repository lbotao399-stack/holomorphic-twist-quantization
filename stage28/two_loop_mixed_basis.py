#!/usr/bin/env python3
"""Exact full Lorentz basis for ff barlambda -> Lambda Lambda at order g^3.

The eight barred-barred and twelve undotted-undotted covariants retain all
original spinor entries, all physical momenta, and equations-of-motion
terms. No graph coefficient or quantum R symmetry is assumed.
"""
from __future__ import annotations

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'stage25'))
import conventions as CV

POINT = ((1, 0, 0, 0), (1, 0, 2, 0))
SECOND_POINT = ((1, 2, -1, 3), (2, -1, 3, 2))
BARRED_CHOICES = tuple(itertools.product(('p', 'v'), repeat=3))
ENTRIES = tuple(itertools.product(range(2), range(4), range(4)))


def bispinor(momentum):
    return sum((CV.SIG[mu] * momentum[mu] for mu in range(4)), sp.zeros(2))


def wedge(first, second):
    return sp.expand(sum(CV.EPS_UP[a, b] * first[a] * second[b]
                         for a, b in itertools.product(range(2), repeat=2)))


def barred_tensor(p, v, choices):
    momenta = {'p': bispinor(p), 'v': bispinor(v)}
    free, first, second = (momenta[label] for label in choices)
    out = {}
    for dotted, a, b in ENTRIES:
        out[dotted, a, b] = (sp.expand(free[0, dotted]
            * sum(CV.EPS_UP[c, a - 2] * first[0, c] for c in range(2))
            * sum(CV.EPS_UP[c, b - 2] * second[0, c] for c in range(2)))
            if a >= 2 and b >= 2 else sp.S.Zero)
    return out


def undotted_tensor(p, v, p_degree, left_pair, right_pair):
    """Contract one of five left-index pairs and one of three right pairs.

    Momentum slots are 0,1,2; the original two undotted field indices are
    slots3,4. The three uncontracted left indices are the original +.
    The remaining momentum right index is the original input dotted index.
    """
    momenta = [bispinor(p)] * p_degree + [bispinor(v)] * (3 - p_degree)
    free_right = next(a for a in range(3) if a not in right_pair)
    out = {entry: sp.S.Zero for entry in ENTRIES}
    for dotted, a, b in itertools.product(range(2), repeat=3):
        value = 0
        for left_first, left_second in ((0, 1), (1, 0)):
            left = [0] * 5
            left[left_pair[0]], left[left_pair[1]] = left_first, left_second
            if (left[3], left[4]) != (a, b):
                continue
            for right_first, right_second in ((0, 1), (1, 0)):
                right = [0] * 3
                right[free_right] = dotted
                right[right_pair[0]], right[right_pair[1]] = right_first, right_second
                value += (CV.EPS_UP[left_first, left_second]
                    * CV.EPS_UP[right_first, right_second]
                    * sp.prod(momenta[j][left[j], right[j]] for j in range(3)))
        out[dotted, a, b] = sp.expand(value)
    return out


def higher_undotted_tensor(p, v, p_degree, right_pair):
    """Weight3/2 in left spin5/2, obtained by one exact lowering operation.

    Start with all five undotted indices symmetric and equal to +; lower
    each of the three momentum and two original field indices in turn.
    No assumption about the other component of the supercharge is made.
    """
    momenta = [bispinor(p)] * p_degree + [bispinor(v)] * (3 - p_degree)
    free_right = next(a for a in range(3) if a not in right_pair)
    out = {entry: sp.S.Zero for entry in ENTRIES}
    for dotted, a, b in itertools.product(range(2), repeat=3):
        value = 0
        for lowered in range(5):
            left = [int(slot == lowered) for slot in range(5)]
            if (left[3], left[4]) != (a, b):
                continue
            for right_first, right_second in ((0, 1), (1, 0)):
                right = [0] * 3
                right[free_right] = dotted
                right[right_pair[0]], right[right_pair[1]] = right_first, right_second
                value += (CV.EPS_UP[right_first, right_second]
                          * sp.prod(momenta[j][left[j], right[j]] for j in range(3)))
        out[dotted, a, b] = sp.expand(value)
    return out


def characters(degree):
    return Counter({degree - 2 * j: 1 for j in range(degree + 1)})


def product(first, second):
    out = Counter()
    for (a, b), value in first.items():
        for (c, d), other in second.items():
            out[a + c, b + d] += value * other
    return out


def symmetric_vectors(degree):
    out = Counter()
    for j in range(degree // 2 + 1):
        for a, ca in characters(degree - 2 * j).items():
            for b, cb in characters(degree - 2 * j).items():
                out[a, b] += ca * cb
    return out


def multiplicities(chiralities, left_twice_spin=3):
    result = []
    for degree in range(4):
        full = product(symmetric_vectors(degree), symmetric_vectors(3 - degree))
        for chirality in chiralities:
            spinor = Counter({(a, 0) if chirality == 'undotted' else (0, a): c
                              for a, c in characters(1).items()})
            full = product(full, spinor)
        result.append(full[left_twice_spin, 1] - full[left_twice_spin+2, 1]
                      - full[left_twice_spin, 3] + full[left_twice_spin+2, 3])
    return result


def encoded(tensor):
    return {'shape': [2, 4, 4], 'unlisted_entries': '0',
            'entries': [list(entry) + [str(value)] for entry, value in tensor.items()
                        if value != 0]}


def column(tensor, entries=ENTRIES):
    return sp.Matrix([tensor[entry] for entry in entries])


def selected_undotted_basis(point=POINT):
    choices = tuple(itertools.product(itertools.combinations(range(5), 2),
                                      itertools.combinations(range(3), 2)))
    result = []
    for degree in range(4):
        tensors = [undotted_tensor(*point, degree, *choice) for choice in choices]
        matrix = sp.Matrix.hstack(*(column(tensor) for tensor in tensors))
        pivots = matrix.rref()[1]
        result.extend((degree, *choices[j]) for j in pivots)
    return tuple(result)


def selected_higher_undotted_basis(point=POINT):
    choices = tuple(itertools.combinations(range(3), 2))
    result = []
    for degree in range(4):
        tensors = [higher_undotted_tensor(*point, degree, choice) for choice in choices]
        matrix = sp.Matrix.hstack(*(column(tensor) for tensor in tensors))
        pivots = matrix.rref()[1]
        result.extend((degree, choices[j]) for j in pivots)
    return tuple(result)


def full_basis(p, v):
    result = []
    for choices in BARRED_CHOICES:
        result.append({'chirality': 'barred_barred', 'left_spin': '3/2',
                       'p_degree': choices.count('p'),
                       'choices': choices, 'tensor': barred_tensor(p, v, choices)})
    for degree, left_pair, right_pair in selected_undotted_basis():
        result.append({'chirality': 'undotted_undotted', 'left_spin': '3/2', 'p_degree': degree,
                       'left_pair': left_pair, 'right_pair': right_pair,
                       'tensor': undotted_tensor(p, v, degree, left_pair, right_pair)})
    for degree, right_pair in selected_higher_undotted_basis():
        result.append({'chirality': 'undotted_undotted', 'left_spin': '5/2', 'p_degree': degree,
                       'right_pair': right_pair,
                       'tensor': higher_undotted_tensor(p, v, degree, right_pair)})
    return result


def recover(tensors_by_degree, point=POINT, extra_samples=()):
    """Recover all20 coefficients and check every original entry, degree by degree.

    Input maps p degree0..3 to complete tensors indexed by
    (source dotted index, original first spinor row, original second row).
    All32 entries at every supplied point are compared, including both
    mixed-chirality blocks. Two generic points are required for the full
    basis; one point alone leaves an undotted ambiguity at degrees1,2.
    """
    samples = ((point, tensors_by_degree),) + tuple(extra_samples)
    bases = [full_basis(*momenta) for momenta, _ in samples]
    basis = bases[0]
    answer = [sp.S.Zero] * len(basis)
    for degree in range(4):
        indices = [j for j, item in enumerate(basis) if item['p_degree'] == degree]
        matrix = sp.Matrix.vstack(*(sp.Matrix.hstack(*(column(other[j]['tensor']) for j in indices))
                                   for other in bases))
        target = sp.Matrix.vstack(*(column(tensors[degree]) for _, tensors in samples))
        solved = matrix.gauss_jordan_solve(target)
        assert solved[1].rows == 0, ('underdetermined', degree)
        assert (matrix * solved[0] - target).applyfunc(sp.expand) == sp.zeros(32*len(samples), 1)
        for j, value in zip(indices, solved[0]):
            answer[j] = sp.factor(value)
    return answer


def recover_with_barred_output_theorem(tensors_by_degree, point=POINT):
    """Conditional one-point recovery after a separate global chirality proof.

    The caller must prove that all undotted coefficients vanish for all
    momenta from the original graph and counterterm tensors. Vanishing
    of their entries at a single momentum fixture is insufficient.
    """
    basis = full_basis(*point)
    answer = [sp.S.Zero] * len(basis)
    for degree in range(4):
        indices = [j for j, item in enumerate(basis)
                   if item['p_degree'] == degree and item['chirality'] == 'barred_barred']
        matrix = sp.Matrix.hstack(*(column(basis[j]['tensor']) for j in indices))
        target = column(tensors_by_degree[degree])
        solved = matrix.gauss_jordan_solve(target)
        assert solved[1].rows == 0, ('underdetermined barred block', degree)
        assert (matrix*solved[0]-target).applyfunc(sp.expand) == sp.zeros(32, 1)
        for j, value in zip(indices, solved[0]):
            answer[j] = sp.factor(value)
    return answer


def certificate():
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    barred = multiplicities(('barred', 'barred'))
    undotted = multiplicities(('undotted', 'undotted'))
    mixed = multiplicities(('barred', 'undotted'))
    higher = multiplicities(('undotted', 'undotted'), 5)
    check('barred_barred_character_multiplicities', barred == [1, 3, 3, 1])
    check('undotted_undotted_character_multiplicities', undotted == [1, 4, 4, 1])
    check('mixed_chirality_character_multiplicities', mixed == [0, 0, 0, 0])
    check('higher_undotted_character_multiplicities', higher == [0, 1, 1, 0])
    check('higher_barred_character_multiplicities',
          multiplicities(('barred', 'barred'), 5) == [0, 0, 0, 0])
    check('higher_mixed_character_multiplicities',
          multiplicities(('barred', 'undotted'), 5) == [0, 0, 0, 0])
    check('full_character_dimension_twenty', sum(barred) + sum(undotted) + sum(higher) == 20)
    check('original_source_variation_dimension_six',
          2 + 2 + sp.Rational(3, 2) + sp.Rational(1, 2) == 6)
    check('two_original_fermions_leave_cubic_momentum_degree',
          6 - 2 * sp.Rational(3, 2) == 3)

    p = sp.symbols('p0:4'); v = sp.symbols('v0:4')
    basis = full_basis(p, v)
    fixture = full_basis(*POINT)
    second_fixture = full_basis(*SECOND_POINT)
    chosen = selected_undotted_basis()
    check('explicit_undotted_basis_counts',
          [sum(item[0] == degree for item in chosen) for degree in range(4)] == undotted)
    chosen_higher = selected_higher_undotted_basis()
    check('explicit_higher_undotted_basis_counts',
          [sum(item[0] == degree for item in chosen_higher) for degree in range(4)] == higher)
    check('fixture_nonnull_unequal_norms_nonorthogonal',
          sum(x*x for x in POINT[0]) == 1 and sum(x*x for x in POINT[1]) == 5
          and sum(x*y for x, y in zip(*POINT)) == 1)
    check('fixture_Gram_determinant_four',
          sum(x*x for x in POINT[0])*sum(x*x for x in POINT[1])
          - sum(x*y for x, y in zip(*POINT))**2 == 4)
    check('fixture_plus_wedge_nonzero',
          wedge(list(bispinor(POINT[0])[0, :]), list(bispinor(POINT[1])[0, :])) != 0)

    # This determinant uses all eight original barred entries, not a
    # restricted external wavefunction or a null momentum assignment.
    first = sp.symbols('p_plus0:2'); second = sp.symbols('v_plus0:2')
    columns = []
    for choices in BARRED_CHOICES:
        momenta = {'p': first, 'v': second}
        free, a, b = (momenta[label] for label in choices)
        columns.append(sp.Matrix([free[dotted]
            * sum(CV.EPS_UP[c, left]*a[c] for c in range(2))
            * sum(CV.EPS_UP[c, right]*b[c] for c in range(2))
            for dotted, left, right in itertools.product(range(2), repeat=3)]))
    determinant = sp.factor(sp.Matrix.hstack(*columns).det())
    check('barred_eight_entry_determinant',
          sp.expand(determinant - wedge(first, second)**12) == 0)

    for j, item in enumerate(basis):
        check(f'tensor_{j}_nonzero', any(item['tensor'].values()))
        for entry, value in item['tensor'].items():
            if value == 0:
                continue
            poly = sp.Poly(value, *p, *v)
            check(f'tensor_{j}_entry_{entry}_degree_three',
                  all(sum(powers) == 3 for powers, _ in poly.terms()))
            check(f'tensor_{j}_entry_{entry}_p_degree',
                  all(sum(powers[:4]) == item['p_degree'] for powers, _ in poly.terms()))

    # Verify the complete left/right representation directly on the
    # original full momentum polynomials and all original spinor entries.
    sigma_change = sp.Matrix.hstack(*(sp.Matrix(list(matrix)) for matrix in CV.SIG))
    sigma_inverse = sigma_change.inv()
    left_raising = sp.Matrix([[0, 0], [1, 0]])
    right_raising = sp.Matrix([[0, 1], [0, 0]])
    diagonal = sp.diag(1, -1)
    first_field = sp.symbols('first_spinor0:2')
    second_field = sp.symbols('second_spinor0:2')
    def act(poly, side, weight=False, fields_transform=False):
        result = 0
        for momentum in (p, v):
            matrix = bispinor(momentum)
            if side == 'left':
                variation = (diagonal if weight else left_raising)*matrix
            else:
                variation = matrix*(diagonal if weight else right_raising)
            coefficients = sigma_inverse*sp.Matrix(list(variation))
            result += sum(coefficients[mu]*sp.diff(poly, momentum[mu]) for mu in range(4))
        if fields_transform:
            for field in (first_field, second_field):
                result += (field[0]*sp.diff(poly, field[0])-field[1]*sp.diff(poly, field[1])
                           if weight else field[0]*sp.diff(poly, field[1]))
        return sp.expand(result)
    for j, item in enumerate(basis):
        is_undotted = item['chirality'] == 'undotted_undotted'
        offset = 0 if is_undotted else 2
        polynomials = [sp.expand(sum(item['tensor'][dotted, offset+a, offset+b]
                             * first_field[a]*second_field[b]
                             for a, b in itertools.product(range(2), repeat=2)))
                       for dotted in range(2)]
        for dotted, poly in enumerate(polynomials):
            check(f'tensor_{j}_dot_{dotted}_selected_left_weight_three',
                  act(poly, 'left', weight=True, fields_transform=is_undotted) == 3*poly)
            raised = act(poly, 'left', fields_transform=is_undotted)
            if item['left_spin'] == '3/2':
                check(f'tensor_{j}_dot_{dotted}_left_highest_weight', raised == 0)
            else:
                check(f'tensor_{j}_dot_{dotted}_higher_irrep_not_discarded', raised != 0)
                check(f'tensor_{j}_dot_{dotted}_second_left_raising_zero',
                      act(raised, 'left', fields_transform=True) == 0)
                check(f'tensor_{j}_dot_{dotted}_raised_left_weight_five',
                      act(raised, 'left', weight=True, fields_transform=True) == 5*raised)
        check(f'tensor_{j}_right_highest_weight',
              act(polynomials[0], 'right', fields_transform=not is_undotted) == 0)
        check(f'tensor_{j}_right_fundamental_second_component',
              act(polynomials[1], 'right', fields_transform=not is_undotted) == polynomials[0])
    recovery = []
    for degree in range(4):
        indices = [j for j, item in enumerate(fixture) if item['p_degree'] == degree]
        first_matrix = sp.Matrix.hstack(*(column(fixture[j]['tensor']) for j in indices))
        second_matrix = sp.Matrix.hstack(*(column(second_fixture[j]['tensor']) for j in indices))
        matrix = sp.Matrix.vstack(first_matrix, second_matrix)
        check(f'single_fixture_rank_degree_{degree}',
              first_matrix.rank() == [2, 7, 7, 2][degree])
        check(f'all_original_entries_rank_degree_{degree}',
              matrix.rank() == barred[degree] + undotted[degree] + higher[degree])
        rows = matrix.T.rref()[1]
        minor = matrix[list(rows), :]
        inverse = minor.inv().applyfunc(sp.factor)
        check(f'exact_inverse_degree_{degree}',
              (inverse*minor-sp.eye(len(indices))).applyfunc(sp.simplify) == sp.zeros(len(indices)))
        recovery.append({'p_degree': degree, 'basis_indices': indices,
                         'original_entries': [(row//32, *ENTRIES[row%32]) for row in rows],
                         'inverse': [[str(x) for x in inverse.row(row)]
                                     for row in range(inverse.rows)]})
    coefficients = sp.symbols('coefficient0:20')
    tensors_by_degree = {degree: {entry: sum(coefficients[j]*item['tensor'][entry]
                            for j, item in enumerate(fixture) if item['p_degree'] == degree)
                            for entry in ENTRIES} for degree in range(4)}
    second_tensors = {degree: {entry: sum(coefficients[j]*item['tensor'][entry]
                            for j, item in enumerate(second_fixture) if item['p_degree'] == degree)
                            for entry in ENTRIES} for degree in range(4)}
    rejected_single_fixture = False
    try:
        recover(tensors_by_degree)
    except AssertionError as error:
        assert error.args[0][0] == 'underdetermined'
        rejected_single_fixture = True
    check('single_fixture_cannot_determine_full_basis', rejected_single_fixture)
    recovered = recover(tensors_by_degree, extra_samples=((SECOND_POINT, second_tensors),))
    check('all_twenty_independent_coefficients_recovered', recovered == list(coefficients))
    for degree in range(4):
        for entry in ENTRIES:
            value = sum(recovered[j]*item['tensor'][entry]
                        for j, item in enumerate(fixture) if item['p_degree'] == degree)
            check(f'full_tensor_reconstruction_{degree}_{entry}',
                  sp.expand(value-tensors_by_degree[degree][entry]) == 0)
    barred_tensors = {degree: {entry: sum(coefficients[j]*item['tensor'][entry]
                               for j, item in enumerate(fixture[:8]) if item['p_degree'] == degree)
                               for entry in ENTRIES} for degree in range(4)}
    check('conditional_barred_recovery_keeps_all_thirty_two_entries',
          recover_with_barred_output_theorem(barred_tensors) == list(coefficients[:8])+[0]*12)

    return {'scope': 'Complete original-field local Lorentz basis for the leading order-g^3 two-loop ff barlambda to Lambda Lambda coefficient. No amplitude coefficient is asserted.',
            'source': 'f^A f^B barlambda^E_{dot a}',
            'original_spinor_order': ['lambda_+', 'lambda_-', 'barlambda_dot+', 'barlambda_dot-'],
            'original_tensor_shape': [2, 4, 4],
            'momentum_degree': 3, 'left_spins': ['3/2', '5/2'], 'selected_left_weight': '3/2',
            'right_spin': '1/2',
            'multiplicities_by_p_degree': {'barred_barred': barred, 'undotted_undotted': undotted,
                                          'higher_undotted_undotted': higher,
                                          'barred_undotted': mixed, 'undotted_barred': mixed},
            'basis_dimension': 20,
            'barred_basis_formula': 'first_{+ dot a} (epsilon^{dot b dot c} second_{+ dot b} barlambda^C_{dot c}(p)) (epsilon^{dot d dot e} third_{+ dot d} barlambda^D_{dot e}(v)), each of first,second,third independently p or v.',
            'undotted_basis_rule': 'Momentum slots0..2 are p repeated p_degree times followed by v; slots3,4 are the two original undotted gauginos. Contract left_pair with the original epsilon; all other left indices are +. Contract right_pair of momentum slots with the original epsilon; the remaining right index is the source dot a.',
            'higher_undotted_basis_rule': 'Symmetrize all five undotted indices at highest weight, then lower each index once and sum. The two right-epsilon contractions selected at p degrees1 and2 give the weight3/2 components of the possible left spin5/2 representation. They are retained without assuming Q_+ annihilates the source.',
            'basis': [{**{key: value for key, value in item.items() if key != 'tensor'},
                       'tensor': encoded(item['tensor'])} for item in basis],
            'barred_recovery_determinant': str(determinant),
            'recovery': {'full_momenta': [POINT, SECOND_POINT], 'first_p_squared': 1, 'first_v_squared': 5,
                         'p_dot_v': 1, 'Gram_determinant': 4, 'by_p_degree': recovery,
                         'entries_checked_at_each_degree': 64,
                         'single_fixture_ranks': [2, 7, 7, 2], 'two_fixture_ranks': [2, 8, 8, 2],
                         'conditional_one_fixture_rule': 'A separate global original-graph and counterterm proof that every undotted coefficient vanishes permits one-fixture recovery of the eight barred coefficients; all32 entries are still checked.'},
            'scope_conditions': ['Locality follows only after the full source Ward identity and forests are matched.',
                                 'No quantum R-current Ward identity or undotted-output vanishing is assumed.',
                                 'No equation of motion, colour identity, transversality, or restricted external wavefunction is imposed.',
                                 'The four separate momentum bidegrees are retained. Their sum at one fixture alone would not determine all20 coefficients.',
                                 'Hatted multi-chain contractions and their evanescent mixing must be resolved before using this basis for an amplitude.'],
            'check_count': len(checks), 'all_pass': all(checks.values()), 'checks': checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    encoded_result = json.dumps(result, indent=2) + '\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == encoded_result, 'two_loop_mixed_basis.json differs'
    else:
        path.write_text(encoded_result)
    print(json.dumps({'check_count': result['check_count'], 'all_pass': result['all_pass'],
                      'basis_dimension': result['basis_dimension']}), flush=True)


if __name__ == '__main__':
    main()
