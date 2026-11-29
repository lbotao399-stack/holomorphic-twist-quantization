#!/usr/bin/env python3
"""Independent checks of the arbitrary-word ordinary matter Ward density.

The shifted denominator is an independent formal variable in the replay.
Its coefficient is checked before any external-momentum substitution.
The original parameter corners and complete Ward-density accumulator are
rebuilt without using the author's density or shifted-slot helpers.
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

HERE = Path(__file__).resolve().parent
F = H.F


class FormalDenominator(F.ExactFPEngine):
    def delta_power(self, degree):
        if degree == 0:
            return {self.zero_e: 1}
        # Three parameters are the original simplex coordinates.  The
        # fourth, otherwise unused, slot represents an independent
        # shifted-denominator variable.  No barred or hatted momentum
        # polynomial is substituted for it.
        powers = list(self.zero_e)
        powers[-1] = degree
        return {tuple(powers): 1}


def original_triangle_replay():
    output = {}
    for family, vertex in (('fermion', H.ONE.fermion_gauge()),
                           ('scalar', H.ONE.scalar_gauge())):
        total = {}
        for colour in ('trace', 'transpose_trace'):
            ring = H.HigherClosedRing(colour)
            ring.E = FormalDenominator(2, nx=4)
            for sequence in ([vertex, H.C.yukawa_bar()], [H.C.yukawa_bar(), vertex]):
                result = ring.run(H.ONE.plain_source(), sequence,
                                  [('V', 0, 'A'), ('L', 1, 'B')], order=2)
                for key, polynomial in result.items():
                    for powers, dimensions in polynomial.items():
                        for degree, tensor in dimensions.items():
                            old = total.setdefault(key, {}).setdefault(powers, {})
                            old[degree] = old[degree] + tensor if degree in old else tensor
        output[family] = {'results': total, 'monomials': ring.mons}
        print(json.dumps({'independent_formal_denominator_replay': family, 'finished': True}), flush=True)
    return output


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    cv = F.CV
    null = [sum((cv.SIG[mu][0, dot]*cv.GAMMA[mu] for mu in range(4)), sp.zeros(4))
            for dot in range(2)]
    for a, b in itertools.product(range(2), repeat=2):
        inner = sum(cv.SIG[mu][0, a]*cv.SIG[mu][0, b] for mu in range(4))
        check(f'null_direction_pair_{a}_{b}', sp.expand(inner) == 0)
        for mu in range(4):
            scalar = inner*cv.GAMMA[mu] + cv.SIG[mu][0, a]*null[b] + cv.SIG[mu][0, b]*null[a]
            check(f'pre_denominator_scalar_angular_row_{a}_{b}_{mu}', scalar[0, :] == sp.zeros(1, 4))
            for axial in (False, True):
                gauge = cv.GAMMA[mu]*cv.G5 if axial else cv.GAMMA[mu]
                fermion = null[a]*gauge*null[b] + null[b]*gauge*null[a]
                fermion += inner*sum((gamma*gauge*gamma for gamma in cv.GAMMA), sp.zeros(4))
                check(f'pre_denominator_fermion_angular_row_{a}_{b}_{mu}_{axial}',
                      fermion[0, :] == sp.zeros(1, 4))
    check('null_slash_is_not_the_zero_matrix', any(matrix != sp.zeros(4) for matrix in null))
    for dot, spinor in itertools.product(range(2), range(4)):
        check(f'connection_partner_original_sign_{dot}_{spinor}',
              sp.expand(sum(cv.SIG[mu][0, dot]*(cv.XIV.T*cv.C4*cv.GAMMA[mu])[spinor]
                            for mu in range(4))) == -2*int(spinor == 2+dot))

    raw = original_triangle_replay()
    momenta = sp.symbols('p0:8')
    theta = sp.symbols('left0:2') + sp.symbols('right0:2')
    corner_parameter, total_parameter = sp.symbols('corner_parameter total_parameter')
    parameters = { (0, 0): 1-corner_parameter-total_parameter,
                   (1, 1): total_parameter,
                   (1, 0): corner_parameter,
                   (0, 1): corner_parameter }
    plus = [[sum(cv.SIG[mu][0, dot]*momenta[4*which+mu] for mu in range(4))
             for dot in range(2)] for which in range(2)]
    vector_variation = [cv.XIV.T*cv.C4*gamma for gamma in cv.GAMMA]
    ward = {family: defaultdict(lambda: sp.S.Zero) for family in raw}
    finite = {family: defaultdict(lambda: sp.S.Zero) for family in raw}
    corner_records = []
    formal_denominator_nonzero_terms = 0
    generator_degrees = set()
    for family, data in raw.items():
        for (colour, signature), polynomial in data['results'].items():
            number, lines, slots = signature
            assert number == 3 and len(slots) == 2
            assert [slot[0] for slot in slots] == ['X', 'Y']
            # At a simplex vertex the shift contains just that original
            # propagator's signed external momentum.  This obtains all
            # corners directly from integer routing coefficients.
            corners = []
            for slot in slots:
                letter, weight, loop, external = slot
                assert weight == '1'
                corners.append([tuple(external[j]-loop*line_loop*line_external[j]
                                      for j in range(2))
                                for line_loop, line_external in lines])
            for vertex in range(3):
                check(f'full_four_vector_slot_sum_{family}_{colour}_{signature}_{vertex}',
                      tuple(a+b for a, b in zip(corners[0][vertex], corners[1][vertex])) == (1, 1))
            for reverse in (False, True):
                left_corners = [corner[::-1] if reverse else corner for corner in corners[0]]
                singles = set(left_corners) - {(0, 0), (1, 1)}
                check(f'original_corner_permutation_{family}_{colour}_{signature}_{reverse}',
                      len(set(left_corners)) == 3 and len(singles) == 1
                      and next(iter(singles)) in ((1, 0), (0, 1)))
                single = next(iter(singles))
                cell = 'p' if single == (1, 0) else 'q'
                corner_records.append({'family': family, 'colour': colour,
                                       'reverse': reverse, 'signature': signature,
                                       'source_antiscalar_corners': left_corners})
                for powers, dimensions in polynomial.items():
                    for degree, tensor in dimensions.items():
                        if tensor.is_zero:
                            continue
                        if powers[-1]:
                            formal_denominator_nonzero_terms += 1
                        check(f'no_formal_denominator_term_{family}_{colour}_{signature}_{powers}_{degree}',
                              powers[-1] == 0)
                        assert degree in (0, 1)
                        multiplier = sp.prod(momenta[(j+4)%8 if reverse else j]**power
                                             for j, power in enumerate(powers[:8]))
                        multiplier *= sp.prod(parameters[corner]**power
                                              for corner, power in zip(left_corners, powers[8:11]))
                        for mu, original_spinor in itertools.product(range(4), repeat=2):
                            for explicit in range(tensor.shape[-2]):
                                for generator, monomial in enumerate(data['monomials']):
                                    coefficient = tensor[mu, original_spinor, explicit, generator]
                                    if not coefficient:
                                        continue
                                    assert explicit == 0 and all(var < 4 for var in monomial)
                                    generator_degrees.add(len(monomial))
                                    value = F.expression(coefficient)*multiplier*sp.prod(theta[var] for var in monomial)
                                    if degree == 0:
                                        for new_spinor in range(4):
                                            first, second = ((original_spinor, new_spinor) if reverse
                                                             else (new_spinor, original_spinor))
                                            ward[family][colour, first, second, cell] += (
                                                (-1 if reverse else 1)*vector_variation[mu][new_spinor]*value)
                                    elif not reverse:
                                        finite[family][colour, mu, original_spinor, cell] += -2*value
    check('formal_shifted_denominator_coefficient_zero', formal_denominator_nonzero_terms == 0)
    check('full_source_generator_has_only_degrees_zero_and_one', generator_degrees == {0, 1})
    complete_rows = []
    for colour, first, second, cell in itertools.product(
            ('trace', 'transpose_trace'), range(4), range(4), ('p', 'q')):
        key = colour, first, second, cell
        original_fermion = sp.expand(ward['fermion'].get(key, 0))
        original_scalar = sp.expand(ward['scalar'].get(key, 0))
        expected = sp.S.Zero
        if colour == 'trace' and min(first, second) >= 2:
            a, b = first-2, second-2
            expected = 2*sp.I*cv.EPS_UP[a, b]
            if cell == 'p':
                right_momentum = [(1-corner_parameter-total_parameter)*plus[0][dot]
                                  +(1-total_parameter)*plus[1][dot] for dot in range(2)]
                expected -= 2*(theta[a]-theta[2+a])*sum(
                    cv.EPS_UP[b, dot]*right_momentum[dot] for dot in range(2))
            else:
                right_momentum = [(1-total_parameter)*plus[0][dot]
                                  +(1-corner_parameter-total_parameter)*plus[1][dot]
                                  for dot in range(2)]
                expected += 2*(theta[b]-theta[2+b])*sum(
                    cv.EPS_UP[a, dot]*right_momentum[dot] for dot in range(2))
        check('independent_complete_ordinary_density_'+str(key),
              sp.expand(original_fermion-expected) == 0 and sp.expand(original_scalar+expected) == 0)
        expected_finite = sp.S.Zero
        if colour == 'transpose_trace' and cell == 'q' and second >= 2:
            expected_finite = -sp.I*sum(cv.SIG[first][0, dot]*cv.EPS_UP[dot, second-2]
                                       for dot in range(2))
        check('independent_complete_finite_hatted_density_'+str(key),
              sp.expand(finite['fermion'].get(key, 0)-expected_finite) == 0
              and sp.expand(finite['scalar'].get(key, 0)) == 0)
        complete_rows.append({'colour': colour, 'original_output_entries': [first, second],
                              'cell': cell, 'ordinary_fermion_density': str(original_fermion),
                              'ordinary_scalar_density': str(original_scalar),
                              'finite_hatted_density': str(sp.expand(finite['fermion'].get(key, 0)))})

    # Independently integrate the polynomial of each selected derivative
    # allocation, and compare the closed factorial coefficient.  This
    # tests both placement multiplicities and the simplex normalization.
    x, y = sp.symbols('x y')
    allocation_checks = 0
    for r, s in itertools.product(range(4), repeat=2):
        for a, b in itertools.product(range(r+1), range(s+1)):
            polynomial = sp.Poly(sp.expand(x**a*(x+y)**(r-a)*(1-x)**b*(1-x-y)**(s-b)), x, y)
            integrated = 0
            for (u, v), coefficient in polynomial.terms():
                # Integrate y from 0 to 1-x, then x from 0 to 1.
                integrated += coefficient*sp.Rational(math.factorial(u)*math.factorial(v),
                                                      math.factorial(u+v+2))
            formula = sum(sp.Rational(math.comb(r-a, k)*math.comb(b, l)
                                     *math.factorial(a+k)*math.factorial(r-a-k+l)*math.factorial(s-l),
                                     math.factorial(r+s+2))
                          for k in range(r-a+1) for l in range(b+1))
            check(f'factorial_allocation_{r}_{s}_{a}_{b}', sp.expand(integrated-formula) == 0)
            allocation_checks += 1
    return {'scope': 'Independent all-word ordinary density, original parameter maps, formal shifted-denominator exclusion, and exact allocation coefficients',
            'all_checks_pass': True, 'check_count': len(checks), 'checks': checks,
            'original_parameter_maps': corner_records,
            'complete_original_density_rows': complete_rows,
            'source_generator_degrees': sorted(generator_degrees),
            'nonzero_formal_shifted_denominator_terms': formal_denominator_nonzero_terms,
            'factorial_allocation_checks': allocation_checks,
            'limitations': ['ordinary densities are UV-pole generating coefficients',
                            'finite hatted density and exact ordinary partner are separately retained',
                            'general-theory other outputs, coupling monomials, and physical Noether matching are not claimed']}


def main():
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
                      'original_parameter_maps': len(result['original_parameter_maps']),
                      'factorial_allocation_checks': result['factorial_allocation_checks']}))


if __name__ == '__main__':
    main()
