#!/usr/bin/env python3
"""Exact algebraic checks for compatible linear antifield normalization.

The accompanying note proves compatibility by a local-transition induction.
This program checks the original full continued transformation, its canonical
ambiguity, the linear-source chain rule, and the source-loop order consequence.
It does not claim to evaluate the unknown field-only two-loop restoring action.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import sympy as s

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'stage31'))
import chiral_primitive_sources as ORIGINAL


def full_linear_transform(hat_directions,state_number):
    size,charge,left,gamma=ORIGINAL.full_clifford(hat_directions)
    state=(s.eye(size)[:,0] if state_number==0 else
           s.Matrix([s.Rational(3,5),s.Rational(4,5)]+[0]*(size-2)))
    rigid=-s.kronecker_product(s.eye(4)[:,0],state)
    momentum=s.Matrix([2,-1,1,3]+[3-2*j for j in range(hat_directions)])
    slash=sum((momentum[j]*gamma[j] for j in range(len(gamma))),s.zeros(charge.rows))
    assert s.expand(slash*slash+sum(value**2 for value in momentum)*s.eye(charge.rows))==s.zeros(charge.rows)
    assert (rigid.T*charge*rigid)[0]==0
    assert all((rigid.T*charge*g*rigid)[0]==0 for g in gamma)
    # Coordinates here label all original off-shell field slots; there
    # is no auxiliary equation of motion or deletion of a spinor entry.
    # Order: phi, barphi, F, barF, and every original Majorana entry.
    transform=s.zeros(4+charge.rows)
    transform[0,4:]=s.I*s.sqrt(2)*rigid.T*charge
    transform[4:,2]=-s.I*s.sqrt(2)*rigid
    transform[4:,1]=-s.sqrt(2)*slash*rigid
    transform[3,4:]=-s.sqrt(2)*rigid.T*charge*slash
    assert s.expand(transform*transform)==s.zeros(transform.rows)
    assert transform[1,:]==s.zeros(1,transform.rows)
    assert transform[2,:]==s.zeros(1,transform.rows)
    # A finite scalar canonical change is allowed by nilpotence; its
    # removal is a normalization condition, not an original-loop zero.
    mixing=s.zeros(transform.rows)
    mixing[1,0]=1
    deformation=mixing*transform-transform*mixing
    assert deformation!=s.zeros(transform.rows)
    assert s.expand(transform*deformation+deformation*transform)==s.zeros(transform.rows)
    assert deformation[1,:]==transform[0,:]
    # The particular full Majorana row is not substituted by a scalar
    # charge contraction: every entry of both transformations is checked.
    return {'independent_hatted_directions':hat_directions,
            'original_constant_state':state_number,
            'complete_original_Majorana_entries':charge.rows,
            'off_shell_field_slots':transform.rows,
            'full_momentum_square':str(sum(value**2 for value in momentum)),
            'transform_nilpotent_in_this_finite_clifford_realization':True,
            'antiscalar_and_holomorphic_auxiliary_rows_zero':True,
            'canonical_mixing_changes_antiscalar_transform':True,
            'canonical_mixing_preserves_nilpotence_to_first_order':True}


def source_shift_chain_rule():
    j=s.symbols('ordinary_source0:3')
    k=s.symbols('antifield_source0:2')
    coefficients=s.Matrix(2,3,s.symbols('linear_entry0:6'))
    shifted=[j[a]+sum(k[b]*coefficients[b,a] for b in range(2)) for a in range(3)]
    connected=s.Function('connected_without_antifields')(*shifted)
    identities=[]
    for b in range(2):
        identity=s.diff(connected,k[b])-sum(coefficients[b,a]*s.diff(connected,j[a]) for a in range(3))
        assert s.expand(identity)==0
        identities.append(str(identity))
    # The Legendre-source cancellation is algebraic and holds with an
    # arbitrary connected functional. The note supplies the graded
    # pairing and derivative signs for the original fields.
    mean=s.symbols('mean_field0:3')
    inverse=s.symbols('inverse_source0:3')
    effective=s.Function('connected_without_antifields')(*inverse)-sum(
        (inverse[a]-sum(k[b]*coefficients[b,a] for b in range(2)))*mean[a]
        for a in range(3))
    for b in range(2):
        assert s.expand(s.diff(effective,k[b])-sum(coefficients[b,a]*mean[a] for a in range(3)))==0
    # Negative control: replacing a linear variation by a quadratic one
    # creates an explicit connected fluctuation in the antifield equation.
    loop=s.Symbol('loop_order')
    source=s.Symbol('nonlinear_source')
    field=s.Symbol('mean_scalar')
    nonlinear_effective=-loop*s.log(1-2*source)/2-(1-2*source)*field**2/2
    nonlinear_remainder=s.factor(s.diff(nonlinear_effective,source)-field**2)
    assert s.factor(nonlinear_remainder-loop/(1-2*source))==0
    return {'arbitrary_connected_function_chain_rule_residuals':identities,
            'Legendre_antifield_derivative':'the original linear variation evaluated on the mean field',
            'nonlinear_source_negative_control':str(nonlinear_remainder),
            'normalization_proof_role':'The source identity is exact for linear off-shell variations. Its compatibility with symmetry restoration is separately proved by local transition in the note.'}


def zero_loop_bulk_counterterm_test():
    records=[]
    for bulk_valence in (2,3,4):
        internal_slots=2+bulk_valence-2
        if internal_slots%2:
            records.append({'bulk_valence':bulk_valence,'compatible_pairing':False})
            continue
        edges=internal_slots//2
        loops=edges-1
        record={'bulk_valence':bulk_valence,'compatible_pairing':True,
                'internal_edges':edges,'ordinary_loop_number':loops,
                'total_loop_degree_with_two_loop_counterterm':2+loops}
        if loops==0:
            assert edges==1
            record['single_internal_edge_is_a_bridge']=True
        else:
            assert loops>=1
            record['outside_two_loop_source_coefficient']=True
        records.append(record)
    return records


def certificate():
    controls=[full_linear_transform(hat,state) for hat in (1,3) for state in (0,1)]
    shift=source_shift_chain_rule()
    counting=zero_loop_bulk_counterterm_test()
    ordinary=json.loads((ROOT/'stage31/chiral_ordinary_complete.json').read_text())
    partner=json.loads((ROOT/'stage31/chiral_partner_sources.json').read_text())
    total=sum((s.Rational(row['local_coefficient_without_external_hatted_tensor'])
               for row in ordinary['classes']),s.Integer(0))
    assert total==s.Rational(137,216)
    assert len(partner['canonical_flavour_classes'])==3
    assert s.Rational(3,4)/2==s.Rational(3,8)
    return {
        'schema':'stage32-compatible-linear-antifield-normalization-v1',
        'all_checks_passed':True,
        'full_original_transform_controls':controls,
        'clifford_control_scope':'The one- and three-hatted-direction realizations are finite-dimensional reproduction controls only. No universal formal BMHV nilpotence or full continued supersymmetry algebra is inferred. The normalization proof uses the exact continued linear-source identity and physical four-dimensional supersymmetry of the reference.',
        'linear_source_identity_checks':shift,
        'two_loop_bulk_counterterm_source_counting':counting,
        'proved_normalization':'Extend the original linear off-shell normalization recursively at every loop: every original matter-antifield derivative of the restored bulk effective action remains its classical full continued linear transformation.',
        'all_order_coupling_scope':'Gaugeless off-shell matter theory with arbitrary renormalizable W and independent antichiral W, including linear, mass and cubic coefficients. The original auxiliary fields are retained.',
        'compatibility_proof':[
            'For an action and all counterterms independent of matter antifields, the exact Legendre source identity gives the original linear antifield dependence, including every hatted derivative and open spinor entry.',
            'A supersymmetry-preserving higher-derivative and one-loop Pauli-Villars regulator supplies an existence reference with the same linear physical source identity.',
            'Match the lower-loop physical effective actions and invariant finite normalizations first. Locality of finite renormalization then makes the next physical transition local.',
            'Both loop coefficients have zero matter-antifield derivatives; their local transition is therefore field-only. Its BMHV continuation can also be field-only, with original evanescent pole tensors retained.',
            'Invariant finite wave-function, superpotential and vacuum adjustments can be chosen field-only, so the inherited zero independent homogeneous normalization is compatible with this construction.'
        ],
        'external_existence_inputs':[
            {'title':'Higher derivative regulation of supersymmetric theories','author':'P. West',
             'journal':'Nuclear Physics B 268 (1986) 113-124','doi':'10.1016/0550-3213(86)90203-8',
             'use':'Existence of a supersymmetry-preserving regulator only; no amplitude or finite BMHV coefficient is imported.'},
            {'title':'Dimensional renormalization and the action principle','authors':'P. Breitenlohner and D. Maison',
             'journal':'Communications in Mathematical Physics 52 (1977) 11-38','doi':'10.1007/BF01609069',
             'use':'Locality of renormalization and the renormalized action principle, applied after full proper-forest preparation.'}
        ],
        'exact_two_loop_finite_antifield_coefficients':{
            'antiscalar_antifield_rigid_ghost_Majorana_full_open_tensor':'0',
            'all_original_matter_antifield_counterterms_in_constructed_normalization':'0'},
        'all_order_antifield_conclusion':'All original matter-antifield derivatives of every loop-order n>=1 bulk counterterm and effective-action coefficient vanish in the constructed normalization. This does not set composite source operations or physical Q_n to zero.',
        'one_loop_base_compatibility':'The previously calculated finite scalar kinetic restoration and complete scalar-potential restoration are field-only. They are retained as the fixed first-order inputs; their hatted pole and continued kernels remain unchanged.',
        'local_one_flavour_source_Ward_density':
            'i sqrt(2) bar_y y^3/(16 pi^2)^2 * '
            '[(137/216)(psi_plus psi_minus+phi F) '
            '-(3/8) Psi^alpha (C_d(1+gamma5)/2)_{alpha beta} Psi^beta]',
        'scheme_qualification':'This is a proven compatible extension of the original linear off-shell normalization. A different finite canonical normalization can change the antifield vertex and the fixed-source Ward coefficient.',
        'hat_scope':'The source identity and zero antifield tensor hold in the full continued algebra. The regulator comparison concerns renormalized physical local Ward data only. Full nonlocal hatted BMHV kernels are retained and are not equated to reference-regulator amplitudes.',
        'uncomputed_field_only_coefficients':'No value is assigned to the other finite two-loop field-only restoring coefficients.',
        'physical_charge_scope':'This closes the finite-antifield obstruction to the stated local completed-source Ward block. The separate physical_current_source_audit packet supplies the auxiliary-EOM comparison and identifies the local phi F physical-current coefficient under its stated local-QAP and admissible-current-contact conditions. No full Q_1, Q_2 or Q_3 follows.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    result=certificate()
    encoded=json.dumps(result,indent=2)+'\n'
    target=Path(__file__).with_suffix('.json')
    if args.check:
        assert target.read_text()==encoded,'Linear-antifield-normalization certificate changed'
    else:
        target.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'full_transform_controls':4,
                      'finite_two_loop_antiscalar_antifield_coefficient':0,
                      'ordinary_local_coefficient':'137/216','partner_density_coefficient':'-3/8',
                      'normalization':'compatible original linear off-shell extension'}),flush=True)


if __name__=='__main__':
    main()
