#!/usr/bin/env python3
"""Independent Majorana and polynomial-source checks for the open matter result.

The original source is barh_i(barphi)*(psi_+^i+i*sqrt(2)*barF^dagger_i).
This certificate retains its full colour Jacobian and proves the stated
leading two-gaugino coefficient in the zero-homogeneous-finite-source
prescription.  It is not a computation of every matter source channel.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import sympy as sp

from chiral_recovery import setup
import chiral_backend as C

HERE = Path(__file__).resolve().parent


def contraction(source_derivative, matrix):
    return sum(source_derivative[i, j] * matrix[i, j]
               for i, j in itertools.product(range(matrix.rows), repeat=2))


def literal_open_susy(rho_a, rho_b, count, component):
    gamma, charge, chirality, xi, right, external = setup(count)
    source = external[component].T
    n = rho_a.rows
    def defect(rho, end):
        vector, axial = (rho-rho.T)/2, (rho+rho.T)/2
        matrix = sp.zeros(charge.rows*n)
        for j, g in enumerate(gamma):
            kinetic = sp.kronecker_product(charge*g, vector)
            if j < 4:
                kinetic += sp.kronecker_product(charge*g*chirality, axial)
            matrix += -sp.I/2*kinetic*(xi.T*charge*g*end)[0]
        matrix += -2*sp.I*sp.kronecker_product((charge*right*end)*(xi.T*charge), rho)
        return matrix-matrix.T
    da = [defect(rho_a, e) for e in external]
    db = [defect(rho_b, e) for e in external]
    outputs = {(i, j): [] for i, j in itertools.product(range(n), repeat=2)}
    for g in gamma:
        prop = sp.kronecker_product(-sp.I*g*charge.inv(), sp.eye(n))
        left = [sp.kronecker_product(source, sp.eye(n)[:,i].T)*prop for i in range(n)]
        right_a = {(a,j): prop*sp.kronecker_product(charge*right*external[a], rho_a[:,j])
                   for a, j in itertools.product(range(4), range(n))}
        right_b = {(b,j): prop*sp.kronecker_product(charge*right*external[b], rho_b[:,j])
                   for b, j in itertools.product(range(4), range(n))}
        for i, j in outputs:
            value = sp.zeros(4)
            for a, b in itertools.product(range(4), repeat=2):
                value[a,b] = ((left[i]*da[a]*right_b[b,j])[0]
                              -(left[i]*db[b]*right_a[a,j])[0])
            outputs[i,j].append(value)
    return outputs


def certificate():
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    units = []
    for i, j in itertools.product(range(2), repeat=2):
        unit = sp.zeros(2)
        unit[i,j] = 1
        units.append(unit)
    for ia, ib, component in itertools.product(range(4), range(4), (0,1)):
        rho_a, rho_b = units[ia], units[ib]
        output = literal_open_susy(rho_a, rho_b, 1, component)
        colour = rho_a.T*rho_b+rho_b.T*rho_a
        for (i,j), directions in output.items():
            physical = sum(directions[:4], sp.zeros(4))
            target = sp.zeros(4)
            if component == 0:
                target[2:4,2:4] = -2*sp.I*colour[i,j]*C.CV.EPS_UP
            for a, b in itertools.product(range(4), repeat=2):
                check(f'open_Majorana_bar_{ia}_{ib}_{component}_{i}_{j}_{a}_{b}', physical[a,b] == 0)
                check(f'open_Majorana_hat_{ia}_{ib}_{component}_{i}_{j}_{a}_{b}', directions[4][a,b] == target[a,b])

    # Three hatted directions give the same individual tensor, with no
    # trace over the original open matter-colour indices.
    rho_a = sp.Matrix([[1, 2], [-1, 3]])
    rho_b = sp.Matrix([[2, -sp.I], [sp.I, -1]])
    output = literal_open_susy(rho_a, rho_b, 3, 0)
    colour = rho_a.T*rho_b+rho_b.T*rho_a
    for (i,j), directions in output.items():
        physical = sum(directions[:4], sp.zeros(4))
        target = sp.zeros(4)
        target[2:4,2:4] = -2*sp.I*colour[i,j]*C.CV.EPS_UP
        for a, b in itertools.product(range(4), repeat=2):
            check(f'complex_open_colour_bar_{i}_{j}_{a}_{b}', physical[a,b] == 0)
            for hat in range(3):
                check(f'complex_open_colour_hat_{hat}_{i}_{j}_{a}_{b}', sp.expand(directions[4+hat][a,b]-target[a,b]) == 0)

    # A potentially nonzero Tr(J rho) does not invalidate the pure-gauge
    # breaking bridge. Keep its third endpoint completely open.
    bridge_entries = 0
    for count in (1,3):
        gamma, charge, chirality, xi, right, external = setup(count)
        def original_delta(a,b,c):
            return sum((a.T*charge*g*c)[0]*(xi.T*charge*g*b)[0] for g in gamma)
        for a, b, j in itertools.product(range(4), range(4), range(charge.rows)):
            endpoints = (external[a], external[b], sp.eye(charge.rows)[:,j])
            total = sum(original_delta(*ordering) for ordering in itertools.permutations(endpoints))
            check(f'pure_gauge_breaking_bridge_{count}_{a}_{b}_{j}', sp.expand(total) == 0)
            bridge_entries += 1

    # Polynomial differentiation is the exact sum over the one scalar
    # field contracted into the one-loop cycle.  The proof is the product
    # rule for every degree; these fixtures include repeated factors.
    fields = sp.symbols('barphi0:3')
    for degree in range(7):
        for word in itertools.combinations_with_replacement(range(3), degree):
            polynomial = sp.prod(fields[j] for j in word)
            for index in range(3):
                direct = sum(sp.prod(fields[entry] for position, entry in enumerate(word) if position != omitted)
                             for omitted, entry in enumerate(word) if entry == index)
                check(f'one_contracted_scalar_{word}_{index}', sp.expand(direct-sp.diff(polynomial,fields[index])) == 0)

    # Keep the two Majorana matrix orders until the final symmetric
    # two-gaugino spinor bilinear.  The ordinary ghost output stays ordered.
    source_derivative = sp.Matrix([[1,2,-1], [3,0,2], [4,-2,1]])
    rho_a = sp.Matrix([[0,1,2], [-1,0,3], [-2,-3,0]])
    rho_b = sp.Matrix([[1,2,0], [0,-1,1], [3,0,0]])
    unitary = sp.diag(1,sp.I,1)
    transformed_source = unitary.inv().T*source_derivative*unitary.T
    transformed_a, transformed_b = unitary*rho_a*unitary.inv(), unitary*rho_b*unitary.inv()
    raw = sp.I/2*contraction(source_derivative,rho_a.T*rho_b+rho_b.T*rho_a)
    primitive_ab = sp.I/2*contraction(source_derivative,(rho_a+rho_a.T)*rho_b)
    primitive_ba = sp.I/2*contraction(source_derivative,(rho_b+rho_b.T)*rho_a)
    recovered = sp.expand(raw-primitive_ab-primitive_ba)
    target = -sp.I/2*contraction(source_derivative,rho_a*rho_b+rho_b*rho_a)
    check('full_open_source_recovery', recovered == target)
    transformed_raw = sp.I/2*contraction(transformed_source,transformed_a.T*transformed_b+transformed_b.T*transformed_a)
    transformed_target = -sp.I/2*contraction(transformed_source,transformed_a*transformed_b+transformed_b*transformed_a)
    check('raw_open_source_basis_dependence_detected', sp.expand(raw-transformed_raw) != 0)
    check('recovered_open_source_basis_covariance', sp.expand(target-transformed_target) == 0)

    # Nonzero cubic-superpotential example h_i=barphi_i*barW.  The
    # calculation includes contractions into barW, not only its spectator
    # multiplication of the linear-source result.
    for word in itertools.combinations_with_replacement(range(3),3):
        potential = sp.prod(fields[j] for j in word)
        euler = sum(fields[i]*sp.diff(potential,fields[i]) for i in range(3))
        check(f'cubic_classical_partner_{word}', sp.expand(euler-3*potential) == 0)
        for i, j in itertools.product(range(3), repeat=2):
            expected = int(i==j)*potential+fields[i]*sp.diff(potential,fields[j])
            check(f'nonlinear_superpotential_source_{word}_{i}_{j}',
                  sp.expand(sp.diff(fields[i]*potential,fields[j])-expected) == 0)

    triangles = json.loads((HERE/'chiral_open_colour.json').read_text())
    check('full_directed_original_triangles_pass', triangles['all_checks_pass'] is True)
    check('all_eight_directed_words_present',
          all(len(row['enumeration']) == 8 for row in triangles['results']))

    return {
        'scope': 'Leading one-loop g^2 coefficient with two original barred gauginos and all uncontracted barred-scalar factors for every gauge-covariant polynomial barh_i(barphi), in the declared zero-homogeneous-finite-source and partner prescription. Other matter outputs and higher-coupling restoration remain separate.',
        'source': 'barh_i(barphi)*(psi_+^i+i*sqrt(2)*barF^dagger_i)',
        'classical_partner': '-i*sqrt(2)*barh_i*(partial barW/partial barphi_i)',
        'raw_density': 'i*sqrt(2)*g^2/(16*pi^2)*(partial barh_i/partial barphi_j)*(rho_A^T*rho_B)^i_j*barlambda_A_dot_a*barlambda_B^dot_a',
        'ordinary_gauge_density': '-i*sqrt(2)*g^2/(32*pi^2)*(partial barh_i/partial barphi_j)*((rho_A+rho_A^T)*rho_B)^i_j*(partial_+dot_a c_A)*barlambda_B^dot_a',
        'finite_restoring_source': 'i*sqrt(2)*g^2/(32*pi^2)*(partial barh_i/partial barphi_j)*((rho_A+rho_A^T)*rho_B)^i_j*V_A_+dot_a*barlambda_B^dot_a',
        'recovered_density': 'i*sqrt(2)*g^2/(16*pi^2)*(partial barh_i/partial barphi_j)*(t_A*t_B)^i_j*barlambda_A_dot_a*barlambda_B^dot_a, with t_A=i*rho_A',
        'Majorana_statement': 'Both matter matchings and both external assignments retained before any colour contraction. The open output is rho_A^T*rho_B plus rho_B^T*rho_A; the gauge ghost/gaugino output retains ordered (rho_A+rho_A^T)*rho_B.',
        'one_loop_cycle': 'Every vertex in a connected one-loop one-particle-irreducible graph lies on its single cycle and has exactly two internal half-edges. The required source fermion is internal, so exactly one barred scalar is internal. All remaining barred scalars are spectators. The two gauginos require the original breaking vertex and one gauge Yukawa. An additional cubic W or barW vertex has another external leg and cannot contribute to this stated output.',
        'pure_gauge_bridge': 'With one open endpoint, each hatted Delta0 summand has a rank-one bilinear between two identical constant hatted spinors, hence zero. The barred summands share one scalar open-hat overlap and their complete original four-dimensional Fierz sum is zero.',
        'pure_gauge_bridge_original_entries_checked': bridge_entries,
        'ordinary_source_pole': 'A nonzero g^1 ordinary source bubble is retained and evaluated in chiral_generalized_source_review.json. Its covariant D_+barlambda completion has exactly zero ghost-free Q variation before Laurent expansion.',
        'bulk_finite_source_brackets': 'The psi-antifield multiplier has engineering dimension two and cannot contain two gauginos. The barphi-antifield multiplier is a single fermion and leaves the original psi. Differentiating the completed auxiliary antifield leaves barh and a dimension-two bulk multiplier. None gives two gauginos with one fewer barred scalar at tree order.',
        'classical_partner_census': 'For massless cubic barW the partner has r+2 barred scalars when barh has degree r. A one-loop cycle can consume only two; its r remaining spectators already exceed the r-1 scalars in the stated two-gaugino output.',
        'ghost_bridge': 'The computed local ghost-source vertex and its restoring-source variation cancel pointwise before multiplication by the ghost propagator and original rigid-ghost mixing.',
        'normalization': 'Minimal pole subtraction; the displayed gauge-restoring source is included; independent homogeneous finite source and partner counterterms are zero. Nonlinear polynomial sources admit nontrivial alternative finite source prescriptions, recorded in the independent review.',
        'nonzero_superpotential_example': {
            'source': 'barW*barphi_i*(psi_+^i+i*sqrt(2)*barF^dagger_i)',
            'classical_partner': '-3*i*sqrt(2)*barW^2',
            'recovered_coefficient': 'i*sqrt(2)*g^2/(16*pi^2)*[barW*Tr_R(t_A*t_B)+barphi_i*(t_A*t_B)^i_j*(partial barW/partial barphi_j)]*barlambda_A_dot_a*barlambda_B^dot_a',
            'cross_contractions': 'The second term is from contracting the scalar inside barW; it is retained.'},
        'check_count': len(checks), 'all_checks_pass': all(checks.values()), 'checks': checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = certificate()
    content = json.dumps(result,indent=2)+'\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == content, 'chiral_generalized.json differs'
    else:
        path.write_text(content)
    print(json.dumps({'check_count': result['check_count'], 'all_checks_pass': result['all_checks_pass']}))


if __name__ == '__main__':
    main()
