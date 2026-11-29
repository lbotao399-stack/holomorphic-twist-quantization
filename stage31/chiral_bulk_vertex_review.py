#!/usr/bin/env python3
"""Independent full tensor/Gamma review of four original bulk-vertex sources.

Only the independently written Gaussian boundary/master evaluator is
imported. Original Clifford words are specified explicitly as inputs;
literal Majorana graph enumeration belongs to the original-source packet.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import importlib.util
import json
from pathlib import Path

import sympy as sp

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location('independent_primitive_boundary',HERE/'chiral_primitive_review.py')
BOUNDARY=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BOUNDARY)
epsilon,hat_ratio=BOUNDARY.e,BOUNDARY.h
variables=(BOUNDARY.x,BOUNDARY.y,BOUNDARY.z,BOUNDARY.t,BOUNDARY.w)


def vector_data(family):
    k=sp.Matrix([1,0,0]);r=sp.Matrix([0,1,0]);p=sp.Matrix([0,0,1])
    if family=='class2':
        return (k,r,k,r),'scalar',(2,1,2,0,1)
    if family=='class14':
        return (k,r,r,k),'scalar',(2,1,2,0,1)
    if family=='class3':
        return (k-r,-r-p,k,k),'mixed',(2,1,1,1,1)
    assert family=='class8'
    return (k,k-r,k,-r-p),'scalar',(2,1,1,1,1)


def momentum_balance():
    k=sp.Matrix([1,0,0]);ell=sp.Matrix([0,1,0]);p=sp.Matrix([0,0,1]);zero=sp.zeros(3,1)
    records={}
    for repeated in (True,False):
        chain=(k,ell,ell,k) if repeated else (k,k,ell,ell-k-p)
        if repeated:
            residuals=(chain[0]-(k+p)+p,
                       -chain[0]+chain[1]+k-ell,
                       -chain[1]+chain[2],
                       -chain[2]+chain[3]-(k-ell),
                       -chain[3]+k+p-p)
        else:
            residuals=(chain[0]-(k+p)+p,
                       -chain[0]+chain[1],
                       -chain[1]+chain[2]+k-ell,
                       -chain[2]+chain[3]+k+p,
                       -chain[3]-(k-ell)-p)
        assert all(value==zero for value in residuals)
        records['class2_and_class14' if repeated else 'class3_and_class8']={
            'chain_in_k_ell_p_basis':[list(map(int,value)) for value in chain],
            'scalar_edges_in_k_ell_p_basis':[list(map(int,k+p)),list(map(int,k-ell))],
            'all_five_vertex_momentum_balances':True}
    return records


def angular_polynomial(family):
    # All means and scalar products are derived from one Gram matrix.
    # Four independent transverse vectors are retained until the complete
    # rank-four rotational trace system has been solved.
    x,y,z,t,w=variables
    vectors,kind,start=vector_data(family)
    p=sp.Matrix([0,0,1])
    gram=sp.Matrix([[x,(x+z-w)/2,(y-x-1)/2],
                    [(x+z-w)/2,z,(t-z-1)/2],
                    [(y-x-1)/2,(t-z-1)/2,1]])
    means=[(vector.T*gram*p)[0] for vector in vectors]
    dots={(a,b):(vectors[a].T*gram*vectors[b])[0]
          for a in range(4) for b in range(a+1,4)}
    covariance={pair:dot-means[pair[0]]*means[pair[1]] for pair,dot in dots.items()}
    transverse_dimension=3-2*epsilon
    pairings=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
    system=sp.Matrix(3,3,lambda a,b:transverse_dimension**2 if a==b else transverse_dimension)
    traces=sp.Matrix([covariance[a]*covariance[b] for a,b in pairings])
    fourth=system.inv()*traces
    assert sp.simplify(system*fourth-traces)==sp.zeros(3,1)
    if kind=='scalar':
        # Original numerator -(bar(v0).bar(v1))*(hat(v2).hat(v3)).
        mean_contraction=hat_ratio*(1-hat_ratio)
        pairs={pair:-hat_ratio*(1-hat_ratio) for pair in dots}
        pairs[0,1]=hat_ratio*(3+hat_ratio)
        pairs[2,3]=(1-hat_ratio)*(-2*epsilon-hat_ratio)
        fourth_contractions=((3+hat_ratio)*(-2*epsilon-hat_ratio),
                             hat_ratio*(1-hat_ratio),hat_ratio*(1-hat_ratio))
        sign=-1
    else:
        # Full tensor hat(v0)_M bar(v1)_N [hat(v2).hat(v3)].
        # Every invariant is a coefficient of hat(p)_M bar(p)_N.
        mean_contraction=hat_ratio
        pairs={(0,1):-hat_ratio,(0,2):1-hat_ratio,(0,3):1-hat_ratio,
               (1,2):-hat_ratio,(1,3):-hat_ratio,(2,3):-2*epsilon-hat_ratio}
        fourth_contractions=(2*epsilon+hat_ratio,-(1-hat_ratio),-(1-hat_ratio))
        sign=1
    answer=sp.prod(means)*mean_contraction
    for pair,coefficient in pairs.items():
        answer+=coefficient*covariance[pair]/transverse_dimension*sp.prod(
            means[index] for index in range(4) if index not in pair)
    answer+=sum(a*b for a,b in zip(fourth_contractions,fourth))
    return sp.Poly(sign*answer,*variables),start


def finite_targets():
    return {
        'class2':(1-hat_ratio)**2/12,
        'class14':(1-hat_ratio)**2/12,
        'class3':(1+12*sp.zeta(3)+(12*sp.zeta(3)-9)*hat_ratio)/60,
        'class8':-sp.Rational(1,12)+(7-36*sp.zeta(3))*hat_ratio/60
                 +(12*sp.zeta(3)-9)*hat_ratio**2/60,
    }


@lru_cache(None)
def scalar_integral(indices):
    if min(indices)>0:
        assert indices==(1,1,1,1,1)
        return BOUNDARY.master()
    a,b,c,d,f=indices
    if f>=0:
        return BOUNDARY.boundary(indices)
    assert f==-1
    # With the central propagator in the numerator, the two loops
    # factorize. Use (k-r)^2=k^2+r^2-2 k.r and retain the vector
    # bubble means. The common normalization has p^2=1 here.
    def vector_bubble(first,second):
        result={}
        BOUNDARY.add(result,BOUNDARY.bubble(first,second-1),sp.Rational(1,2))
        BOUNDARY.add(result,BOUNDARY.bubble(first-1,second),-sp.Rational(1,2))
        BOUNDARY.add(result,BOUNDARY.bubble(first,second),-sp.Rational(1,2))
        return result
    result={}
    BOUNDARY.add(result,BOUNDARY.multiply(BOUNDARY.bubble(a-1,b),BOUNDARY.bubble(c,d)))
    BOUNDARY.add(result,BOUNDARY.multiply(BOUNDARY.bubble(a,b),BOUNDARY.bubble(c-1,d)))
    BOUNDARY.add(result,BOUNDARY.multiply(vector_bubble(a,b),vector_bubble(c,d)),-2)
    return {signature:sp.cancel(rational) for signature,rational in result.items() if rational!=0}


def integrate(family):
    polynomial,start=angular_polynomial(family)
    total={};ledger=[];interior=0
    for powers,coefficient in polynomial.terms():
        indices=tuple(a-b for a,b in zip(start,powers))
        coefficient=sp.factor(coefficient)
        if min(indices)>0:
            interior+=1
        value=scalar_integral(indices)
        BOUNDARY.add(total,value,coefficient)
        ledger.append({'indices':indices,'independent_angular_coefficient':str(coefficient)})
    total={signature:sp.factor(sp.cancel(rational)) for signature,rational in total.items()}
    total={signature:rational for signature,rational in total.items() if rational!=0}
    assert all(not value.atoms(sp.Float) for value in total.values())
    laurent=BOUNDARY.gamma_finite(total)
    assert all(laurent[power]==0 for power in (-3,-2,-1)),(family,laurent)
    assert sp.expand(laurent[0]-finite_targets()[family])==0,(family,laurent[0])
    return {'independent_angular_monomials':len(ledger),
            'independent_scalar_integral_ledger':ledger,
            'five_positive_power_master_terms':interior,
            'independent_exact_Gamma_products':[
                {'Gamma_1_plus_multiple_epsilon_powers':[[str(c),str(p)] for c,p in signature],
                 'rational_coefficient':str(total[signature])} for signature in sorted(total)],
            'Laurent_coefficients':{str(power):str(value) for power,value in laurent.items()},
            'finite_full_hat_coefficient':str(sp.expand(laurent[0])),
            'all_original_poles_zero':True}


def compare_published(independent):
    # The primary JSON is read only after the independent integrations.
    # Neither its angular polynomial nor any reduction routine is used
    # as input to this calculation.
    primary=json.loads((HERE/'chiral_bulk_vertex_integrals.json').read_text())['classes']
    mapping={'class2':'classes_2_and_14','class14':'classes_2_and_14',
             'class3':'class_3','class8':'class_8'}
    checked={}
    for family,target_name in mapping.items():
        actual=independent[family];target=primary[target_name]
        angular={tuple(row['indices']):sp.sympify(row['angular_coefficient'])
                 for row in target['scalar_integral_ledger']}
        assert len(angular)==actual['independent_angular_monomials']
        for row in actual['independent_scalar_integral_ledger']:
            assert sp.cancel(sp.sympify(row['independent_angular_coefficient'])-angular[tuple(row['indices'])])==0
        def gamma_dictionary(rows):
            return {tuple((sp.sympify(c),sp.sympify(p)) for c,p in row['Gamma_1_plus_multiple_epsilon_powers']):
                    sp.sympify(row['rational_coefficient']) for row in rows}
        actual_gamma=gamma_dictionary(actual['independent_exact_Gamma_products'])
        target_gamma=gamma_dictionary(target['all_epsilon_scalar'])
        assert set(actual_gamma)==set(target_gamma)
        assert all(sp.cancel(actual_gamma[signature]-target_gamma[signature])==0 for signature in actual_gamma)
        assert sp.expand(sp.sympify(actual['finite_full_hat_coefficient'])
                         -sp.sympify(target['finite_full_hat_coefficient']))==0
        checked[family]={'all_exact_angular_coefficients_agree':True,
                         'all_exact_Gamma_quotients_agree':True,'finite_full_hat_coefficient_agrees':True}
    return checked


def independent_local_period():
    # Combine the k^4 and (k+p)^2 Schwinger parameters into A; integrating
    # the squared-propagator weight gives A^2/2. The ell^4 weight is B.
    # The original mixed covariance numerator is +2epsilon*C^2/U^2.
    # After the radial residue epsilon*Gamma(2epsilon)->1/2 and C=1,
    # the complete constant coefficient is the convergent period below.
    A,B=sp.symbols('A B',positive=True)
    inner=sp.integrate(A**2*B/(A*B+A+B)**4,(B,0,sp.oo))
    assert sp.factor(inner-1/(6*(A+1)**2))==0
    period=sp.integrate(inner,(A,0,sp.oo))/2
    assert period==sp.Rational(1,12)
    # Independently factor the newly required negative-central boundary.
    common=scalar_integral((1,1,1,2,-1))
    expected_signature=((-2,-2),(-1,4),(1,2))
    assert set(common)=={expected_signature}
    assert sp.cancel(common[expected_signature]-(1-epsilon)/(epsilon**2*(1-2*epsilon)**2))==0
    return {'Schwinger_projective_integrand':'A^2 B/[2(AB+A+B)^4]',
            'after_B_integration':str(sp.factor(inner/2)),
            'local_coefficient':str(period),
            'negative_central_boundary_indices':[1,1,1,2,-1],
            'negative_central_boundary_rational_coefficient':str(sp.factor(common[expected_signature])),
            'negative_central_boundary_Gamma_powers':[[str(c),str(p)] for c,p in expected_signature]}


def convergence_and_proper_pole():
    # These powers come directly from the full original numerators. The
    # squared propagators cannot be dropped in either the soft or UV count.
    repeated_soft={
        'k_zero':1-2*epsilon,'ell_zero':1-2*epsilon,
        'k_minus_ell_zero':1-2*epsilon,'k_plus_p_zero':1-2*epsilon,
        'k_and_ell_zero':1-4*epsilon,
        'ell_zero_k_minus_p':3-4*epsilon,
        'k_and_ell_minus_p':3-4*epsilon,
    }
    general_soft={
        'k_zero':1-2*epsilon,'r_zero':1-2*epsilon,
        'r_plus_p_zero':2-2*epsilon,'k_minus_r_zero':2-2*epsilon,
        'k_plus_p_zero':1-2*epsilon,
        'k_r_zero':2-4*epsilon,'k_zero_r_minus_p':4-4*epsilon,
        'k_minus_p_r_zero':3-4*epsilon,'k_and_r_minus_p':3-4*epsilon,
    }
    repeated_uv={'k_large':-3-2*epsilon,'ell_large':-1-2*epsilon,
                 'k_ell_large_difference_fixed':-3-2*epsilon,'overall':-1-4*epsilon}
    general_uv={'k_large':-2-2*epsilon,'r_large':-1-2*epsilon,
                'k_r_large_difference_fixed':-4-2*epsilon,'overall':-1-4*epsilon}
    for table in (repeated_soft,general_soft):
        assert all(value.subs(epsilon,0)>-1 and value.subs(epsilon,sp.Rational(1,2))>=-1
                   for value in table.values())
    for table in (repeated_uv,general_uv):
        assert all(value.subs(epsilon,0)<=-1 and value.subs(epsilon,sp.Rational(1,4))<-1
                   for value in table.values())
    # Each actual proper triangle has degree zero and exactly one barred
    # and one hatted open slash. Its only local tensor coefficient is the
    # mixed metric. This is algebraically zero before taking epsilon->0.
    return {'class2_and_class14':{
                'soft_radial_powers':{name:str(value) for name,value in repeated_soft.items()},
                'UV_radial_powers':{name:str(value) for name,value in repeated_uv.items()}},
            'class3_and_class8':{
                'soft_radial_powers':{name:str(value) for name,value in general_soft.items()},
                'UV_radial_powers':{name:str(value) for name,value in general_uv.items()}},
            'common_original_integral_strip':'0 < Re(epsilon) < 1/2',
            'proper_bulk_triangle_degree':0,
            'proper_counterterm_tensor':'Only bar(g) hat(g) can multiply the local logarithmic pole; its complete tensor is zero exactly.',
            'proper_counterterm':0,
            'retained_finite_triangle':'The finite mixed barred/hatted triangle is retained in the complete original two-loop integral.',
            'finite_bulk_convention':'No additional independent finite Yukawa vertex normalization is inserted in this review.'}


def certificate():
    result={}
    for family in ('class2','class3','class8'):
        result[family]=integrate(family)
        print('PASS independent bulk-source kernel:',family,flush=True)
    second,second_start=angular_polynomial('class2')
    fourteenth,fourteenth_start=angular_polynomial('class14')
    assert second_start==fourteenth_start and sp.expand(second.as_expr()-fourteenth.as_expr())==0
    # The two classes retain distinct original flavour tensors. Their
    # scalar integrands agree, which is checked before any integration.
    result['class14']={**result['class2'],'same_exact_integrand_as':'class2',
                       'distinct_original_flavour_class_retained':True}
    return {'schema':'stage31-independent-original-bulk-vertex-source-review-v1',
            'all_checks_passed':True,'momentum_balance':momentum_balance(),
            'independently_integrated_source_kernels':result,
            'comparison_after_independent_integration':compare_published(result),
            'independent_local_period_and_boundary':independent_local_period(),
            'proper_counterterm_and_convergence':convergence_and_proper_pole(),
            'source_words':{
                'class2':'-original_source_row * slashhat(k) slashhat(ell) slashbar(ell) slashbar(k)',
                'class14':'-original_source_row * slashbar(k) slashbar(ell) slashhat(ell) slashhat(k)',
                'class3':'+hat(k)^2 * original_source_row * slashhat(ell) slashbar(ell-k-p)',
                'class8':'-original_source_row * slashbar(k) slashbar(ell) slashhat(k) slashhat(ell-k-p)'},
            'full_output_tensors':{
                'class2':'original_source_row','class14':'original_source_row',
                'class3':'original_source_row * slashhat(p) slashbar(p)/p^2',
                'class8':'original_source_row'},
            'loop_normalization':'(16 pi^2)^-2 times each distinct original open flavour tensor',
            'independence':'No primary integral or source module is imported. Vector means and products are derived from an independent Gram matrix; all rank-four coefficients solve the three rotational trace equations. Boundary integrals use the independent Gaussian heat-polynomial evaluator, and the single five-propagator master is reduced by its explicit bubble identity. Laurent series use exact rational coefficient division.',
            'scope':'Independent integration and proper-local-pole review of the four specified original open Clifford words at zero scalar-output momentum, including all external hatted components. Literal Majorana Wick enumeration and its signs are checked in the original-source packet. No complete physical Q2 or Q3 is inferred.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--check',action='store_true');args=parser.parse_args()
    result=certificate();encoded=json.dumps(result,indent=2)+'\n';path=Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text()==encoded,'Independent bulk-vertex review changed'
    else:
        path.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'original_classes':4,
                      'independent_scalar_integrands':3,
                      'angular_monomials':{name:row['independent_angular_monomials'] for name,row in result['independently_integrated_source_kernels'].items()},
                      'finite_coefficients':{name:row['finite_full_hat_coefficient'] for name,row in result['independently_integrated_source_kernels'].items()}}),flush=True)


if __name__=='__main__':
    main()
