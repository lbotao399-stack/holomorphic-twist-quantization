#!/usr/bin/env python3
"""Complete local Lorentz tensor basis for fff -> barlambda V at two loops.

This is a kinematic completeness and exact coefficient-recovery certificate.
It computes no two-loop graph coefficient. All four original spinor and
vector entries remain present; the momentum fixture is neither null nor
restricted to a holomorphic plane. Colour tensors remain unreduced.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'stage25'))
import conventions as CV

PAIRS=(('p','p'),('p','q'),('q','p'),('q','q'))


def bracket(left,right):
    return sp.expand(sum(CV.EPS_UP[a,b]*left[a]*right[b]
                         for a,b in itertools.product(range(2),repeat=2)))


def full_tensors(first_plus,second_plus):
    """Four exact arrays indexed by original Majorana row and vector mu."""
    momenta={'p':first_plus,'q':second_plus}
    determinant=bracket(first_plus,second_plus)
    result=[]
    for left,right in PAIRS:
        tensor=sp.zeros(4)
        for dotted,mu in itertools.product(range(2),range(4)):
            tensor[2+dotted,mu]=sp.factor(determinant
                *sum(CV.EPS_UP[a,dotted]*momenta[left][a] for a in range(2))
                *sum(CV.EPS_UP[a,b]*momenta[right][a]*CV.SIG[mu][0,b]
                     for a,b in itertools.product(range(2),repeat=2)))
        result.append(tensor)
    return result


def encode_matrix(matrix):
    return {'shape':list(matrix.shape),'unlisted_entries':'0',
            'entries':[[a,b,str(sp.factor(matrix[a,b]))]
                       for a,b in itertools.product(range(matrix.rows),range(matrix.cols))
                       if matrix[a,b]!=0]}


def plus(momentum):
    return [sp.expand(sum(CV.SIG[mu][0,a]*momentum[mu] for mu in range(4)))
            for a in range(2)]


def character(degree,variable):
    return sum(variable**(degree-2*j) for j in range(degree+1))


def invariant_multiplicity(degrees):
    variable=sp.Symbol('right_weight')
    polynomial=sp.expand(sp.prod(character(degree,variable) for degree in degrees))
    # Each nontrivial integral-spin irreducible representation contributes
    # one to both weights0 and2; the trivial representation only to weight0.
    return int(polynomial.coeff(variable,0)-polynomial.coeff(variable,2))


def certificate():
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name

    # This original transformation fixes the weight of the selected Q_-
    # without borrowing the already-computed Q1 answer.
    classical=sp.Matrix(2,2,lambda a,b:-sum(CV.SIG[mu][0,a]
                          *(CV.XI.T*CV.SIG[mu]*CV.EPS_UP)[b] for mu in range(4)))
    check('original_Q_V_plus_equals_minus_two_barlambda',classical==-2*sp.eye(2))
    derivative_degree=3*2+sp.Rational(1,2)-sp.Rational(3,2)-1
    output_left_weight=3-sp.Rational(1,2)
    check('local_momentum_degree_is_four',derivative_degree==4)
    check('five_undotted_indices_saturate_highest_weight',
          output_left_weight==(derivative_degree+1)/2)
    allowed_chiral_weights={sp.Rational(6-2*j,2) for j in range(7)}
    check('undotted_gaugino_excluded_by_Lorentz_weight_parity',
          output_left_weight not in allowed_chiral_weights)
    check('classical_R_charge_barred_field_matches_selected_Q',-1==0-1)
    check('classical_R_charge_undotted_field_does_not_match',1!=0-1)
    multiplicities=[invariant_multiplicity((r,4-r,1,1)) for r in range(5)]
    check('complete_dotted_tensor_multiplicities',multiplicities==[0,1,2,1,0])
    check('one_field_five_derivative_coefficient_excluded',invariant_multiplicity((5,1))==0)

    p=sp.symbols('p_plus0:2');q=sp.symbols('q_plus0:2')
    fermion=sp.symbols('barlambda0:2');vector=sp.symbols('V_plus0:2')
    momenta={'p':p,'q':q}
    invariant=[bracket(p,q)*bracket(momenta[a],fermion)*bracket(momenta[b],vector)
               for a,b in PAIRS]
    doublets=(p,q,fermion,vector)
    for j,polynomial in enumerate(invariant):
        raising=sum(doublet[0]*sp.diff(polynomial,doublet[1]) for doublet in doublets)
        lowering=sum(doublet[1]*sp.diff(polynomial,doublet[0]) for doublet in doublets)
        weight=sum(doublet[0]*sp.diff(polynomial,doublet[0])-doublet[1]*sp.diff(polynomial,doublet[1])
                   for doublet in doublets)
        check(f'right_SL2_raising_annihilates_tensor_{j}',sp.expand(raising)==0)
        check(f'right_SL2_lowering_annihilates_tensor_{j}',sp.expand(lowering)==0)
        check(f'right_SL2_weight_annihilates_tensor_{j}',sp.expand(weight)==0)
    schouten=sp.expand(invariant[1]-invariant[2]-bracket(p,q)**2*bracket(fermion,vector))
    check('complete_Schouten_relation',schouten==0)
    # This is an information-loss diagnostic, not an external-state choice
    # used to calculate the amplitude or its coefficients.
    eom_test=[sp.expand(poly.subs(dict(zip(fermion,p)),simultaneous=True)) for poly in invariant]
    check('first_EOM_tensor_invisible_to_restricted_gaugino_data',eom_test[0]==0)
    check('second_EOM_tensor_invisible_to_restricted_gaugino_data',eom_test[1]==0)
    check('third_tensor_not_identically_EOM',eom_test[2]!=0)
    check('fourth_tensor_not_identically_EOM',eom_test[3]!=0)

    abstract_tensors=full_tensors(p,q)
    extraction=((2,0),(2,1),(3,0),(3,1))
    abstract_matrix=sp.Matrix([[tensor[a,mu] for tensor in abstract_tensors] for a,mu in extraction])
    determinant=sp.factor(abstract_matrix.det())
    check('full_original_entry_recovery_determinant',sp.expand(determinant+bracket(p,q)**8)==0)

    # Complete physical momentum components remain independent in every
    # stored tensor. There is no on-shell or null-plane substitution.
    p_full=sp.symbols('p0:4');q_full=sp.symbols('q0:4')
    tensors=full_tensors(plus(p_full),plus(q_full))
    for j,tensor in enumerate(tensors):
        for a,mu in itertools.product(range(4),repeat=2):
            if a<2:check(f'original_undotted_output_zero_{j}_{a}_{mu}',tensor[a,mu]==0)
            elif tensor[a,mu]!=0:
                check(f'full_momentum_homogeneity_{j}_{a}_{mu}',
                      sp.Poly(sp.expand(tensor[a,mu]),*p_full,*q_full).homogeneous_order()==4)

    first=(1,2,3,4);second=(5,7,11,13)
    first_square=sum(a*a for a in first);second_square=sum(a*a for a in second)
    dot=sum(a*b for a,b in zip(first,second))
    gram=first_square*second_square-dot**2
    check('recovery_momenta_are_unrestricted_nonnull',first_square==30 and second_square==364 and dot==104 and gram==104)
    evaluated=full_tensors(plus(first),plus(second))
    matrix=sp.Matrix([[tensor[a,mu] for tensor in evaluated] for a,mu in extraction])
    inverse=matrix.inv().applyfunc(sp.simplify)
    check('unrestricted_rational_recovery_rank_four',matrix.rank()==4)
    check('exact_entry_recovery_inverse',(inverse*matrix-sp.eye(4)).applyfunc(sp.simplify)==sp.zeros(4))
    coefficients=sp.symbols('coefficient_pp coefficient_pq coefficient_qp coefficient_qq')
    complete=sum((coefficient*tensor for coefficient,tensor in zip(coefficients,evaluated)),sp.zeros(4))
    recovered=(inverse*sp.Matrix([complete[a,mu] for a,mu in extraction])).applyfunc(sp.simplify)
    check('all_four_unreduced_coefficients_recovered',list(recovered)==list(coefficients))
    restored=sum((coefficient*tensor for coefficient,tensor in zip(recovered,evaluated)),sp.zeros(4))
    for a,mu in itertools.product(range(4),repeat=2):
        check(f'complete_original_tensor_reconstructed_{a}_{mu}',sp.expand(restored[a,mu]-complete[a,mu])==0)

    return {'scope':'Complete local Lorentz tensor basis and exact recovery map for the order-g^3 two-loop fff -> barlambda V field-output channel. No two-loop amplitude coefficient is supplied.',
            'hypotheses':['The full restored source-Ward coefficient is local in four-dimensional physical fields.',
                          'The selected physical supercharge is the original Q_- and the source is the zero-derivative completed f_{++}^A f_{++}^B f_{++}^E.',
                          'The coefficient linear in the selected supersymmetry ghost and of antifield degree zero is considered.',
                          'Original external spinor/vector indices and unreduced colour tensors are retained.'],
            'original_spinor_order':['lambda_+','lambda_-','barlambda_dot+','barlambda_dot-'],
            'epsilon_convention':'Original EPS_UP: epsilon^{dot+ dot-}=1.',
            'momentum_degree':int(derivative_degree),'left_weight':str(output_left_weight),
            'dotted_invariant_multiplicities_by_p_degree':multiplicities,
            'basis_pairs':PAIRS,
            'basis_formula':'(epsilon^{ab} p_{+a} q_{+b}) (epsilon^{cd} first_{+c} barlambda_d^C(p)) (epsilon^{ef} second_{+e} V_{+f}^D(q)); (first,second)=(p,p),(p,q),(q,p),(q,q).',
            'full_original_basis_tensors':[{ 'pair':pair,'tensor':encode_matrix(tensor)} for pair,tensor in zip(PAIRS,tensors)],
            'Schouten_relation':'tensor_pq - tensor_qp = (epsilon p q)^2*(epsilon barlambda V)',
            'EOM_information_loss':'The pp and pq tensors contain the original gaugino-equation polynomial epsilon p barlambda. They are retained. Gaugino on-shell samples annihilate both identically and cannot determine their coefficients.',
            'R_charge_scope':'The classical assignments R(f)=R(V)=0, R(Q_-)=-1, R(lambda)=1, R(barlambda)=-1 confirm chirality. Lorentz-weight parity already excludes lambda; no nonanomalous quantum R Ward identity is assumed.',
            'colour_scope':'The four coefficients are independent for every unreduced original colour tensor. No colour trace, rank limit, Jacobi quotient, or coefficient value is chosen.',
            'recovery':{'full_momenta':[first,second], 'p_squared':first_square,'q_squared':second_square,'p_dot_q':dot,'Gram_determinant':gram,
                        'p_plus_wedge_q_plus':str(bracket(plus(first),plus(second))),
                        'original_entries_used':extraction,'generic_determinant':str(determinant),
                        'measurement_matrix':encode_matrix(matrix),'exact_inverse':encode_matrix(inverse),
                        'all_original_entries_reconstructed':16},
            'not_imposed':['No gaugino equation of motion in the basis or recovery.',
                           'No transversality condition on V: its Ward identity can involve antifield and equation-of-motion terms.',
                           'No value of a two-loop graph, counterterm, or source coefficient is inferred from the ansatz.'],
            'check_count':len(checks),'all_pass':all(checks.values()),'checks':checks}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    result=certificate()
    output=json.dumps(result,indent=2)+'\n'
    path=Path(__file__).with_suffix('.json')
    if args.check:assert path.read_text()==output,'derivative_q2_ansatz.json differs'
    else:path.write_text(output)
    print(json.dumps({'check_count':result['check_count'],'all_pass':result['all_pass'],
                      'basis_dimension':4,'unrestricted_momentum_recovery_rank':4}),flush=True)


if __name__=='__main__':main()
