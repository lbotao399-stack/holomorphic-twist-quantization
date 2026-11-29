#!/usr/bin/env python3
"""Original ordinary source/partner matching with two distributed derivatives.

The original scalar and fermion connection insertions are both included.
Complete external tensors are kept, and every momentum component is formal.
This module is independent of any reduced-letter or heat-kernel calculation.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import sympy as sp

import chiral_derivative_matching as ONE

K, C, F, D, M = ONE.K, ONE.C, ONE.F, ONE.D, ONE.M


class HigherClosedRing(ONE.ClosedRing):
    def __init__(self, colour_kind):
        F.ExactFPRing.__init__(self, C.E.Model, F.ExactFPEngine(2, nx=3), ldeg=2)
        self.word = ('AB', False, False)
        self.contractions = set()
        self.colour_kind = colour_kind
        self.directed_contractions = set()


def connections(partner=False):
    terms = []
    for letter, sign, first in (('X', 1, 1), ('Y', -1, 3)):
        for dot in range(2):
            original = ONE.connection_source(dot, partner).terms[0]
            values = [[[sign*F.expression(original.tensor[mu, j])*int(axis == first+dot)
                        for axis in range(5)] for j in range(4)] for mu in range(4)]
            term = F.decorated_term(original, ['X', letter, 'Y'],
                                    weight=['1', 's', '1'], tensor=values,
                                    genE=True,
                                    name=('Q_' if partner else '')+letter+'_connection')
            terms.append(term)
    return M.vertex('Q_all_connections' if partner else 'all_connections', terms, 0)


def collect_raw(source, sequences, externals):
    total = {}
    census = []
    for colour_kind in ('trace', 'transpose_trace'):
        ring = HigherClosedRing(colour_kind)
        for sequence in sequences:
            result = ring.run(source, sequence, externals, order=2)
            for key, polynomial in result.items():
                for powers, dimensions in polynomial.items():
                    out = total.setdefault(key, {}).setdefault(powers, {})
                    for degree, tensor in dimensions.items():
                        out[degree] = out[degree]+tensor if degree in out else tensor
            census.append({'colour': colour_kind,
                           'vertices': [vertex.name for vertex in sequence],
                           'angular_ranks': sorted(ring.E.angular_ranks),
                           'delta_powers': sorted(ring.E.delta_powers),
                           'raw_barred_degrees_in_evanescent_branches':
                               sorted(ring.E.raw_barred_degrees_in_evanescent_branches)})
    return {'results': {'ordinary': total}, 'mons': ring.mons, 'census': census}


def calculate():
    yukawa = C.yukawa_bar()
    external = [('V', 0, 'A'), ('L', 1, 'B')]
    out = {}
    for name, vertex in (('fermion', ONE.fermion_gauge()), ('scalar', ONE.scalar_gauge())):
        out[name] = collect_raw(ONE.plain_source(), [[vertex, yukawa], [yukawa, vertex]], external)
        print(json.dumps({'family': name, 'finished': True}), flush=True)
    out['connection'] = collect_raw(connections(), [[yukawa]], external)
    print(json.dumps({'family': 'connection', 'finished': True}), flush=True)
    out['partner'] = collect_raw(connections(True), [[yukawa]], [('L', 0, 'A'), ('L', 1, 'B')])
    print(json.dumps({'family': 'partner', 'finished': True}), flush=True)
    return out


def coefficients(data, left, right, degree):
    return D.evaluate_words(data, left, right, degree)


def restoring_source(left, right):
    moment = K.uniform_moment(left, right)
    return {(colour, (mu, b)): sp.expand(sp.I*moment*sum(
                F.CV.SIG[mu][0, dot]*F.CV.EPS_UP[dot, b-2] for dot in range(2))/2)
            for colour in ('trace', 'transpose_trace')
            for mu in range(4) for b in (2, 3)}


def independent_connection_bubble(left, right):
    """Full ordinary bubble pole from its one-parameter integral.

    Source antiscalar momentum is -ell+x*q, source matter momentum is
    ell+(1-x)*q. A holomorphic loop derivative cannot pair with another
    such derivative or with the original row gamma.q numerator.
    """
    momenta = sp.symbols('p0:8')
    x = sp.Symbol('x')
    p = [sum(F.CV.SIG[mu][0, dot]*momenta[mu] for mu in range(4)) for dot in range(2)]
    q = [sum(F.CV.SIG[mu][0, dot]*momenta[4+mu] for mu in range(4)) for dot in range(2)]
    qslash = sum((momenta[4+mu]*F.CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
    output = {}
    for mu, b in itertools.product(range(4), repeat=2):
        if b < 2:
            continue
        polynomial = 0
        for position, dot in enumerate(left):
            multiplier = sp.prod(sp.I*(p[a]+x*q[a]) if j < position else sp.I*x*q[a]
                                 for j, a in enumerate(left) if j != position)
            multiplier *= sp.prod(sp.I*(1-x)*q[a] for a in right)
            polynomial -= F.CV.SIG[mu][0, dot]*multiplier
        for position, dot in enumerate(right):
            multiplier = sp.prod(sp.I*x*q[a] for a in left)
            multiplier *= sp.prod(sp.I*(p[a]+(1-x)*q[a]) if j < position else sp.I*(1-x)*q[a]
                                  for j, a in enumerate(right) if j != position)
            polynomial += F.CV.SIG[mu][0, dot]*multiplier
        polynomial = sp.Poly(sp.expand(sp.I*(1-x)*qslash[0, b]*polynomial), x)
        value = sp.expand(sum(coefficient/sp.Integer(power[0]+1)
                              for power, coefficient in polynomial.terms()))
        if value:
            output['trace', (mu, b)] = value
    return output


def independent_partner_bubble(left, right, epsilon=sp.S.Zero):
    """Full nonlocal partner, with the common scalar radial factor removed.

    The removed factor is exp(gamma_E*epsilon)*(mu^2)^epsilon/(16*pi^2)
    *Gamma(epsilon)*Gamma(1-epsilon)^2/Gamma(2-2*epsilon).
    The two (q^2)^(-epsilon), (p^2)^(-epsilon) factors remain explicit.
    Couplings and sqrt(2) use the same units as all other coefficients.
    """
    momenta = sp.symbols('p0:8')
    x = sp.Symbol('x')
    p = [sum(F.CV.SIG[mu][0, dot]*momenta[mu] for mu in range(4)) for dot in range(2)]
    q = [sum(F.CV.SIG[mu][0, dot]*momenta[4+mu] for mu in range(4)) for dot in range(2)]
    qslash = sum((momenta[4+mu]*F.CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
    q_square = sum(momenta[4+mu]**2 for mu in range(4))
    exchange = {momenta[j]: momenta[(j+4)%8] for j in range(8)}
    directed = {}
    for c, d in itertools.product(range(4), repeat=2):
        if min(c, d) < 2:
            continue
        polynomial = 0
        for position, dot in enumerate(left):
            multiplier = sp.prod(sp.I*(p[a]+x*q[a]) if j < position else sp.I*x*q[a]
                                 for j, a in enumerate(left) if j != position)
            multiplier *= sp.prod(sp.I*(1-x)*q[a] for a in right)
            polynomial += 2*int(c == 2+dot)*multiplier
        for position, dot in enumerate(right):
            multiplier = sp.prod(sp.I*x*q[a] for a in left)
            multiplier *= sp.prod(sp.I*(p[a]+(1-x)*q[a]) if j < position else sp.I*(1-x)*q[a]
                                  for j, a in enumerate(right) if j != position)
            polynomial -= 2*int(c == 2+dot)*multiplier
        polynomial = sp.Poly(sp.expand(sp.I*(1-x)*qslash[0, d]*polynomial), x)
        value = sum(coefficient*sp.rf(1-epsilon, power[0])/sp.rf(2-2*epsilon, power[0])
                    for power, coefficient in polynomial.terms())
        directed[c, d] = sp.cancel(value)*q_square**(-epsilon)
    output = {}
    for c, d in itertools.product(range(4), repeat=2):
        reverse = directed.get((d, c), sp.S.Zero).subs(exchange, simultaneous=True)
        value = sp.expand(directed.get((c, d), 0)-reverse)
        if value:
            output['trace', (c, d)] = value
    return output


def covariant_two_derivative_pole(left, right):
    assert len(left)+len(right) == 2
    momenta = sp.symbols('p0:8')
    p = [sum(F.CV.SIG[mu][0, dot]*momenta[mu] for mu in range(4)) for dot in range(2)]
    q = [sum(F.CV.SIG[mu][0, dot]*momenta[4+mu] for mu in range(4)) for dot in range(2)]
    field_strength = [-sp.Rational(1, 2)*sum(
        (F.CV.SIG[r][0, 0]*F.CV.SIG[mu][0, 1]-F.CV.SIG[r][0, 1]*F.CV.SIG[mu][0, 0])*momenta[r]
        for r in range(4)) for mu in range(4)]
    a, b = (*left, *right)
    if len(left) == 2:
        coefficients = (-sp.Rational(1, 3), -sp.Rational(1, 3), 0, -1)
    elif len(left) == 1:
        coefficients = (sp.Rational(1, 3), -sp.Rational(2, 3), 1, -1)
    else:
        coefficients = (sp.Rational(2, 3), sp.Rational(2, 3), 0, 1)
    output = {}
    for mu, external in itertools.product(range(4), repeat=2):
        value = sp.I*field_strength[mu]*(
            coefficients[0]*p[a]*int(external == b+2)
            +coefficients[1]*p[b]*int(external == a+2)
            +coefficients[2]*q[a]*int(external == b+2)
            +coefficients[3]*q[b]*int(external == a+2))
        if sp.expand(value):
            output['trace', (mu, external)] = sp.expand(value)
    return output


def certificate():
    raw = calculate()
    checks, records = {}, []

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    for dot in range(2):
        row = sum((F.CV.SIG[mu][0, dot]*F.CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))[0, :]
        check('bubble_holomorphic_loop_contraction_'+str(dot), row == sp.zeros(1, 4))
    words = [((), ())]
    for degree in (1, 2):
        for left_count in range(degree+1):
            for indices in itertools.product(range(2), repeat=degree):
                words.append((indices[:left_count], indices[left_count:]))
    for left, right in words:
        name = str((left, right))
        families = {key: {'pole': coefficients(value, left, right, 0),
                          'finite_hatted_residue': coefficients(value, left, right, 1)}
                    for key, value in raw.items()}
        total = ONE.add(*(families[key]['pole'] for key in ('fermion', 'scalar', 'connection')))
        partner = families['partner']['pole']
        varied = ONE.vector_variation(total)
        check('complete_source_partner_pole_'+name,
              not ONE.add(varied, {key: -value for key, value in partner.items()}))
        check('connection_partner_pole_'+name,
              not ONE.add(ONE.vector_variation(families['connection']['pole']),
                          {key: -value for key, value in partner.items()}))
        check('bare_matter_triangles_variation_'+name,
              not ONE.vector_variation(ONE.add(families['fermion']['pole'], families['scalar']['pole'])))
        for key in ('scalar', 'connection', 'partner'):
            check('no_hatted_residue_'+key+'_'+name,
                  not families[key]['finite_hatted_residue'])
        restoration = restoring_source(left, right)
        transpose = {key: value for key, value in restoration.items() if key[0] == 'transpose_trace'}
        check('complete_hatted_residue_matching_'+name,
              not ONE.add(families['fermion']['finite_hatted_residue'], transpose))
        check('independent_connection_bubble_'+name,
              not ONE.add(families['connection']['pole'],
                          {key: -value for key, value in independent_connection_bubble(left, right).items()}))
        check('independent_full_partner_bubble_pole_'+name,
              not ONE.add(partner, {key: -value for key, value in independent_partner_bubble(left, right).items()}))
        if len(left)+len(right) == 2:
            check('full_covariant_source_pole_'+name,
                  not ONE.add(total, {key: -value for key, value in covariant_two_derivative_pole(left, right).items()}))
        records.append({'left_word': left, 'right_word': right,
                        'total_source_pole': ONE.serial(total),
                        'varied_source_pole': ONE.serial(varied),
                        'partner_pole': ONE.serial(partner),
                        'full_partner_with_common_radial_factor_removed': ONE.serial(
                            independent_partner_bubble(left, right, sp.Symbol('epsilon'))),
                        'families': {key: {name: ONE.serial(value) for name, value in family.items()}
                                     for key, family in families.items()}})
        print(json.dumps({'left_word': left, 'right_word': right, 'matched': True}), flush=True)
    by_word = {(tuple(row['left_word']), tuple(row['right_word'])): row for row in records}
    momenta = sp.symbols('p0:8')
    def unrecord(rows):
        return {(row['colour'], tuple(row['indices'])): sp.sympify(row['value']) for row in rows}
    for left, right in words:
        if len(left)+len(right) >= 2:
            continue
        for dot in range(2):
            factor = sp.I*sum(F.CV.SIG[mu][0, dot]*(momenta[mu]+momenta[4+mu]) for mu in range(4))
            for key in ('total_source_pole', 'partner_pole'):
                original = unrecord(by_word[left, right][key])
                a = unrecord(by_word[(dot,)+left, right][key])
                b = unrecord(by_word[left, (dot,)+right][key])
                check('translation_'+str((left, right, dot, key)),
                      not ONE.add(a, b, {k: -factor*v for k, v in original.items()}))
            moment = K.uniform_moment(left, right)+K.uniform_moment(left, right, True)
            translated = K.uniform_moment((dot,)+left, right)+K.uniform_moment((dot,)+left, right, True)
            translated += K.uniform_moment(left, (dot,)+right)+K.uniform_moment(left, (dot,)+right, True)
            check('translation_recovered_triangle_coefficient_'+str((left, right, dot)),
                  sp.expand(translated-factor*moment) == 0)
    return {'scope': 'Complete original ordinary source/partner poles and finite hatted source residues through two distributed holomorphic derivatives, g^2, gauge-singlet completed matter source',
            'units': 'sqrt(2)*g^2/(16*pi^2); pole coefficients multiply 1/epsilon',
            'normalization': 'Minimal poles, the explicitly calculated finite ordinary-gauge restoring source, zero independent homogeneous finite source and partner terms',
            'complete_partner_common_radial_factor': 'exp(EulerGamma*epsilon)*(mu^2)^epsilon/(16*pi^2) * gamma(epsilon)*gamma(1-epsilon)^2/gamma(2-2*epsilon)',
            'null_direction_degree': 2,
            'census': {key: value['census'] for key, value in raw.items()},
            'results': records, 'check_count': len(checks),
            'all_checks_pass': all(checks.values()), 'checks': checks}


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
