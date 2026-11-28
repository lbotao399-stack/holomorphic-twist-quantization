#!/usr/bin/env python3
"""Exact ordinary Ward densities for arbitrary independent derivative words.

Only the original ordinary matter triangles are used. The complete source
connections and their partners are the separately checked beta moments.
The ordinary two-gaugino variation cancels pointwise on the two Feynman
triangles. No integration by parts or division by a momentum determinant
enters the proof, including at exceptional barred momenta.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import itertools
import json
import math
from pathlib import Path

import sympy as sp

import chiral_derivative_higher as H

F, D = H.F, H.D


def original_densities(raw):
    momentum = sp.symbols('p0:8')
    theta_left = sp.symbols('theta_left0:2')
    theta_right = sp.symbols('theta_right0:2')
    x_corner, x_total = sp.symbols('x_corner x_total')
    coordinates = {'zero': 1-x_corner-x_total, 'corner': x_corner, 'total': x_total}
    p = [sum(F.CV.SIG[mu][0, dot]*momentum[mu] for mu in range(4)) for dot in range(2)]
    q = [sum(F.CV.SIG[mu][0, dot]*momentum[4+mu] for mu in range(4)) for dot in range(2)]
    total = [p[dot]+q[dot] for dot in range(2)]
    exchange = {momentum[j]: momentum[(j+4)%8] for j in range(8)}
    vector_Q = [F.CV.XIV.T*F.CV.C4*gamma for gamma in F.CV.GAMMA]
    output = defaultdict(lambda: sp.S.Zero)
    separate = {family: defaultdict(lambda: sp.S.Zero) for family in ('fermion', 'scalar')}
    metadata = []
    generator_degrees = set()
    for family in ('fermion', 'scalar'):
        data = raw[family]
        for (colour, signature), polynomial in data['results']['ordinary'].items():
            _, parameters, shifted = D.shifted_slot_momenta(signature)
            assert signature[0] == 3 and len(signature[2]) == 2
            assert [slot[0] for slot in signature[2]] == ['X', 'Y']
            assert all(slot[1] == '1' for slot in signature[2])
            assert all(sp.expand((shifted[0][dot]+shifted[1][dot]-total[dot]).subs(
                parameters[2], 1-parameters[0]-parameters[1])) == 0 for dot in range(2))
            for reverse in (False, True):
                source_left = [value.subs(exchange, simultaneous=True) if reverse else value
                               for value in shifted[0]]
                labels = []
                special = None
                for vertex in range(3):
                    point = {parameter: int(index == vertex) for index, parameter in enumerate(parameters)}
                    evaluated = [sp.expand(value.subs(point)) for value in source_left]
                    matches = []
                    for label, expected in (('zero', (0, 0)), ('p', p), ('q', q), ('total', total)):
                        if all(sp.expand(evaluated[dot]-expected[dot]) == 0 for dot in range(2)):
                            matches.append(label)
                    assert len(matches) == 1, (signature, reverse, evaluated, matches)
                    labels.append(matches[0])
                    if matches[0] in ('p', 'q'):
                        assert special is None
                        special = matches[0]
                assert set(labels) == {'zero', special, 'total'} and special in ('p', 'q')
                relabel = {parameter: coordinates['corner' if label == special else label]
                           for parameter, label in zip(parameters, labels)}
                metadata.append({'family': family, 'colour': colour, 'reversed_outputs': reverse,
                                 'original_signature': signature, 'corner_labels': labels})
                for powers, dimensions in polynomial.items():
                    tensor = dimensions.get(0)
                    if tensor is None or tensor.is_zero:
                        continue
                    multiplier = sp.prod(value**degree for value, degree in zip(momentum, powers[:8]))
                    if reverse:
                        multiplier = multiplier.subs(exchange, simultaneous=True)
                    multiplier *= sp.prod(relabel[parameter]**degree
                                          for parameter, degree in zip(parameters, powers[8:]))
                    for mu, fermion in itertools.product(range(4), repeat=2):
                        for genE in range(tensor.shape[-2]):
                            for generator, monomial in enumerate(data['mons']):
                                coefficient = tensor[mu, fermion, genE, generator]
                                if not coefficient:
                                    continue
                                assert genE == 0
                                generator_degrees.add(len(monomial))
                                theta = sp.prod((theta_left if var//2 == 0 else theta_right)[var % 2]
                                                for var in monomial)
                                assert all(var//2 in (0, 1) for var in monomial)
                                for generated in range(4):
                                    value = vector_Q[mu][generated]*F.expression(coefficient)
                                    if not value:
                                        continue
                                    first, second = (fermion, generated) if reverse else (generated, fermion)
                                    contribution = (-1 if reverse else 1)*value*multiplier*theta
                                    output[colour, first, second, special] += contribution
                                    separate[family][colour, first, second, special] += contribution
    return ({key: sp.expand(value) for key, value in output.items()},
            {family: {key: sp.expand(value) for key, value in rows.items()}
             for family, rows in separate.items()}, metadata, sorted(generator_degrees))


def finite_hatted_source_density(raw):
    """Original V-Lambda density before supersymmetry variation."""
    momentum = sp.symbols('p0:8')
    x_corner, x_total = sp.symbols('x_corner x_total')
    p = [sum(F.CV.SIG[mu][0, dot]*momentum[mu] for mu in range(4)) for dot in range(2)]
    q = [sum(F.CV.SIG[mu][0, dot]*momentum[4+mu] for mu in range(4)) for dot in range(2)]
    total = [p[dot]+q[dot] for dot in range(2)]
    output = {family: defaultdict(lambda: sp.S.Zero) for family in ('fermion', 'scalar')}
    for family in output:
        data = raw[family]
        for (colour, signature), polynomial in data['results']['ordinary'].items():
            _, parameters, shifted = D.shifted_slot_momenta(signature)
            labels = []
            for vertex in range(3):
                point = {parameter: int(index == vertex) for index, parameter in enumerate(parameters)}
                evaluated = [sp.expand(value.subs(point)) for value in shifted[0]]
                matches = [label for label, expected in (('zero', (0, 0)), ('p', p), ('q', q), ('total', total))
                           if all(sp.expand(evaluated[dot]-expected[dot]) == 0 for dot in range(2))]
                assert len(matches) == 1
                labels.append(matches[0])
            cell = next(label for label in labels if label in ('p', 'q'))
            coordinates = {'zero': 1-x_corner-x_total, cell: x_corner, 'total': x_total}
            for powers, dimensions in polynomial.items():
                tensor = dimensions.get(1)
                if tensor is None or tensor.is_zero:
                    continue
                multiplier = sp.prod(value**degree for value, degree in zip(momentum, powers[:8]))
                multiplier *= sp.prod(coordinates[label]**degree for label, degree in zip(labels, powers[8:]))
                for mu, fermion in itertools.product(range(4), repeat=2):
                    for genE in range(tensor.shape[-2]):
                        for generator, monomial in enumerate(data['mons']):
                            value = tensor[mu, fermion, genE, generator]
                            if not value:
                                continue
                            assert genE == 0 and not monomial
                            output[family][colour, mu, fermion, cell] += -2*F.expression(value)*multiplier
    return {family: {key: sp.expand(value) for key, value in rows.items()}
            for family, rows in output.items()}


def density_moment(density, cell, left, right):
    """Independent Leibniz derivative and exact two-parameter integration."""
    momentum = sp.symbols('p0:8')
    theta = (*sp.symbols('theta_left0:2'), *sp.symbols('theta_right0:2'))
    x_corner, x_total = sp.symbols('x_corner x_total')
    p = [sum(F.CV.SIG[mu][0, dot]*momentum[mu] for mu in range(4)) for dot in range(2)]
    q = [sum(F.CV.SIG[mu][0, dot]*momentum[4+mu] for mu in range(4)) for dot in range(2)]
    source_left = [x_corner*(p if cell == 'p' else q)[dot]+x_total*(p[dot]+q[dot]) for dot in range(2)]
    source_right = [p[dot]+q[dot]-source_left[dot] for dot in range(2)]
    shifts = (*source_left, *source_right)
    counts = (left.count(0), left.count(1), right.count(0), right.count(1))
    evaluated = 0
    for powers, coefficient in sp.Poly(density, *theta).terms():
        if any(power > count for power, count in zip(powers, counts)):
            continue
        evaluated += coefficient*sp.prod(
            sp.Rational(math.factorial(count), math.factorial(count-power))
            *(sp.I*shift)**(count-power)
            for power, count, shift in zip(powers, counts, shifts))
    return sp.expand(sum(coefficient*sp.Rational(math.factorial(powers[0])*math.factorial(powers[1]),
                                                 math.factorial(sum(powers)+2))
                         for powers, coefficient in sp.Poly(sp.expand(evaluated), x_corner, x_total).terms()))


def certificate(raw=None):
    if raw is None:
        raw = H.calculate()
    densities, separate, routings, degrees = original_densities(raw)
    hatted = finite_hatted_source_density(raw)
    checks, records, finite_records = {}, [], []
    momentum = sp.symbols('p0:8')
    theta_left, theta_right = sp.symbols('theta_left0:2'), sp.symbols('theta_right0:2')
    x_corner, x_total = sp.symbols('x_corner x_total')
    p = [sum(F.CV.SIG[mu][0, dot]*momentum[mu] for mu in range(4)) for dot in range(2)]
    q = [sum(F.CV.SIG[mu][0, dot]*momentum[4+mu] for mu in range(4)) for dot in range(2)]
    for colour in ('trace', 'transpose_trace'):
        for first, second in itertools.product(range(4), repeat=2):
            for cell in ('p', 'q'):
                key = (colour, first, second, cell)
                fermion = separate['fermion'].get(key, sp.S.Zero)
                scalar = separate['scalar'].get(key, sp.S.Zero)
                actual = densities.get(key, sp.S.Zero)
                check_name = 'complete_pointwise_ordinary_Ward_'+str(key)
                checks[check_name] = (actual == 0 and sp.expand(fermion+scalar) == 0)
                assert checks[check_name], key
                expected_fermion = sp.S.Zero
                if colour == 'trace' and min(first, second) >= 2:
                    c, d = first-2, second-2
                    source_right = [((1-x_corner-x_total)*p[dot]+(1-x_total)*q[dot]
                                     if cell == 'p' else (1-x_total)*p[dot]+(1-x_corner-x_total)*q[dot])
                                    for dot in range(2)]
                    expected_fermion = 2*sp.I*F.CV.EPS_UP[c, d]
                    if cell == 'p':
                        expected_fermion -= 2*(theta_left[c]-theta_right[c])*sum(
                            F.CV.EPS_UP[d, dot]*source_right[dot] for dot in range(2))
                    else:
                        expected_fermion += 2*(theta_left[d]-theta_right[d])*sum(
                            F.CV.EPS_UP[c, dot]*source_right[dot] for dot in range(2))
                checks['explicit_uncontracted_spinor_Ward_density_'+str(key)] = (
                    sp.expand(fermion-expected_fermion) == 0 and sp.expand(scalar+expected_fermion) == 0)
                assert checks['explicit_uncontracted_spinor_Ward_density_'+str(key)]
                records.append({'colour': colour, 'external_spinor_indices': [first, second],
                                'cell_corner': cell, 'fermion_triangle_density': str(fermion),
                                'scalar_triangle_density': str(scalar),
                                'complete_ordinary_ward_density': str(actual)})
                expected = sp.S.Zero
                if colour == 'transpose_trace' and cell == 'q' and second >= 2:
                    expected = -sp.I*sum(F.CV.SIG[first][0, dot]*F.CV.EPS_UP[dot, second-2]
                                          for dot in range(2))
                actual_finite = hatted['fermion'].get(key, sp.S.Zero)
                scalar_finite = hatted['scalar'].get(key, sp.S.Zero)
                checks['complete_hatted_source_density_'+str(key)] = (
                    sp.expand(actual_finite-expected) == 0 and scalar_finite == 0)
                assert checks['complete_hatted_source_density_'+str(key)], (key, actual_finite, expected)
                finite_records.append({'colour': colour, 'vector_spinor_indices': [first, second],
                                       'cell_corner': cell, 'fermion_finite_hatted_density': str(actual_finite),
                                       'scalar_finite_hatted_density': str(scalar_finite),
                                       'negative_transpose_restoring_density': str(expected)})
    for family in ('fermion', 'scalar'):
        checks['individual_'+family+'_Ward_density_nonzero'] = any(value != 0 for value in separate[family].values())
        assert checks['individual_'+family+'_Ward_density_nonzero']
    checks['complete_loop_generator_basis_includes_degree_two'] = all(
        {len(monomial) for monomial in raw[family]['mons']} == {0, 1, 2}
        for family in ('fermion', 'scalar', 'connection', 'partner'))
    checks['no_second_order_generator_survives_the_complete_sum'] = (degrees == [0, 1])
    for family in ('fermion', 'scalar', 'connection', 'partner'):
        checks['no_unchecked_hatted_dimension_power_'+family] = all(
            degree in (0, 1) or tensor.is_zero
            for polynomial in raw[family]['results']['ordinary'].values()
            for dimensions in polynomial.values() for degree, tensor in dimensions.items())
    # Check the degree-two angular numerator itself, before it can be
    # multiplied by either the barred or hatted part of Delta(x).
    slash = [sum((F.CV.SIG[mu][0, dot]*F.CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
             for dot in range(2)]
    for a, b, mu in itertools.product(range(2), range(2), range(4)):
        inner = sum(F.CV.SIG[rho][0, a]*F.CV.SIG[rho][0, b] for rho in range(4))
        scalar_numerator = (inner*F.CV.GAMMA[mu]+F.CV.SIG[mu][0, a]*slash[b]
                            +F.CV.SIG[mu][0, b]*slash[a])
        checks['scalar_degree_two_angular_numerator_before_Delta_'+str((a, b, mu))] = (
            scalar_numerator[0, :] == sp.zeros(1, 4))
        for axial in (False, True):
            middle = F.CV.GAMMA[mu]*(F.CV.G5 if axial else sp.eye(4))
            fermion_numerator = (slash[a]*middle*slash[b]+slash[b]*middle*slash[a]
                                 +inner*sum((gamma*middle*gamma for gamma in F.CV.GAMMA), sp.zeros(4)))
            checks['fermion_degree_two_angular_numerator_before_Delta_'+str((a, b, mu, axial))] = (
                fermion_numerator[0, :] == sp.zeros(1, 4))
    for dot, alpha in itertools.product(range(2), range(4)):
        value = sum(F.CV.SIG[mu][0, dot]*(F.CV.XIV.T*F.CV.C4*F.CV.GAMMA[mu])[alpha]
                    for mu in range(4))
        checks['original_connection_partner_tensor_'+str((dot, alpha))] = (
            sp.expand(value+2*int(alpha == 2+dot)) == 0)
    moment_checks = []
    for left, right in (((0, 1), (1,)), ((1,), (0, 1, 0))):
        for family in ('fermion', 'scalar'):
            ordinary = D.evaluate_words(raw[family], left, right, dimensional_power=0)
            direct = H.ONE.vector_variation(ordinary)
            reconstructed = defaultdict(lambda: sp.S.Zero)
            for (colour, first, second, cell), density in separate[family].items():
                reconstructed[colour, (first, second)] += density_moment(density, cell, left, right)
            reconstructed = {key: sp.expand(value) for key, value in reconstructed.items() if sp.expand(value) != 0}
            check_name = 'nonzero_individual_family_moment_replay_'+str((family, left, right))
            checks[check_name] = (bool(direct) and not H.ONE.add(
                direct, {key: -value for key, value in reconstructed.items()}))
            assert checks[check_name]
            moment_checks.append({'family': family, 'left_word': left, 'right_word': right,
                                  'complete_original_moment_variation': H.ONE.serial(direct),
                                  'nonzero_output_entries': len(direct)})
    assert all(checks.values())
    return {'scope': 'Exact ordinary source-triangle two-gaugino Ward density for arbitrary independent holomorphic derivative words',
            'units': 'sqrt(2)*g^2/(16*pi^2*epsilon)',
            'external_momenta': 'all eight original barred components independent',
            'retained_loop_generator_degrees': degrees,
            'cell_coordinates': 'source antiscalar momentum = x_corner*cell_corner + x_total*(p+q); source matter momentum = p+q minus source antiscalar momentum',
            'proof': 'The complete fermion and scalar triangle Ward densities cancel pointwise as polynomials; no integration by parts or momentum determinant is used.',
            'routings': routings, 'complete_ordinary_Ward_densities': records,
            'complete_finite_hatted_source_densities': finite_records,
            'independent_nonzero_family_moment_replays': moment_checks,
            'all_checks_pass': all(checks.values()), 'check_count': len(checks), 'checks': checks}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    arguments = parser.parse_args()
    result = certificate()
    encoded = json.dumps(result, indent=2)+'\n'
    target = Path(__file__).with_suffix('.json')
    if arguments.check:
        assert target.read_text() == encoded
    else:
        target.write_text(encoded)
    print(json.dumps({'all_checks_pass': result['all_checks_pass'], 'check_count': result['check_count']}))
    assert result['all_checks_pass']
