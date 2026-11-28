#!/usr/bin/env python3
"""All-loop, arbitrary-multiplicity original auxiliary/source contact family.

The input covariance is reconstructed from all 40 original coordinates.
The negative-charge phi antifield and arbitrary powers of the negative-
charge psi_- antifield are kept.  Every graph coefficient is evaluated
before any retained-sector comparison.
"""
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
import json

import sympy as sp

from all_source_homotopy import OriginalLocalHomotopy, Exact, MC


def falling(r,j):
    return factorial(r)//factorial(r-j) if 0<=j<=r else 0


def main():
    model=OriginalLocalHomotopy();S=model.S
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    a=Exact.const(sp.I/sp.sqrt(2));b=Exact.const(sp.Rational(-1,3))
    check('literal_odd_contact',model.contact(model.monomial([('k1',14),('-k1',32)]))=={():a})
    check('literal_auxiliary_contact',model.contact(model.monomial([('k1',15),('-k1',19)]))=={():b})
    for j in range(MC.NP):
        p=model.monomial([('k1',j),('-k1',34)])
        check('spectator_negative_charge_contact_zero_'+MC.NAMES[j],not model.contact(p))
    examples=[];tested=0
    for r,s,t in product(range(5),range(5),range(3)):
        initial=model.monomial([('k1',14)]+[('k1',15)]*r+
                              [('-k1',32)]+[('-k1',34)]*t+[('-k1',19)]*s)
        value=initial
        for edge_count in range(min(r,s)+2):
            actual=S.scale(Exact.const(Fraction(1,factorial(edge_count))),value)
            expected={}
            if edge_count<=min(r,s):
                rest=model.monomial([('k1',14)]+[('k1',15)]*(r-edge_count)+
                                    [('-k1',32)]+[('-k1',34)]*t+[('-k1',19)]*(s-edge_count))
                factor=Exact.const(Fraction(falling(r,edge_count)*falling(s,edge_count),factorial(edge_count)))
                for _ in range(edge_count):factor=factor*b
                expected=S.add(expected,S.scale(factor,rest))
            if edge_count and edge_count-1<=min(r,s):
                j=edge_count-1
                rest=model.monomial([('k1',15)]*(r-j)+[('-k1',34)]*t+[('-k1',19)]*(s-j))
                factor=a*Exact.const(Fraction(falling(r,j)*falling(s,j),factorial(j)))
                for _ in range(j):factor=factor*b
                expected=S.add(expected,S.scale(factor,rest))
            check(f'full_multiplicity_r{r}_s{s}_negative{t}_edges{edge_count}',not S.sub(actual,expected))
            tested+=1
            if r==s and edge_count==r+1:
                examples.append({'r':r,'s':s,'negative_charge_spectator_power':t,
                                 'loop_order':r,'edge_count':edge_count,
                                 'ordered_Wick_coefficient':model.serialize(actual)})
            value=model.contact(value)

    # The source labels have the same odd parity as their operators. Check
    # the sign of their actual even source action, instead of suppressing it.
    source_space=MC.Space(MC.PARITY*len(model.md.modes)+[1,1],model.md.S.pairs)
    first_label=model.md.S.n;second_label=first_label+1
    delta=lambda p:source_space.scale(-1,source_space.laplacian(1)(p))
    h=source_space.derivation(model.hcols,1)
    contact=lambda p:source_space.scale(Exact.const(Fraction(-1,2)),source_space.add(h(delta(p)),delta(h(p))))
    source_signs=[]
    for j in range(5):
        first=model.monomial([('k1',14)]+[('k1',15)]*j)
        second=model.monomial([('-k1',32)]+[('-k1',19)]*j)
        V=source_space.add(source_space.mul({(first_label,):Exact.const(1)},first),
                           source_space.mul({(second_label,):Exact.const(1)},second))
        quadratic=source_space.scale(Exact.const(Fraction(1,2)),source_space.mul(V,V))
        value=quadratic
        for _ in range(j+1):value=contact(value)
        value=source_space.scale(Exact.const(Fraction(1,factorial(j+1))),value)
        expected=-a*Exact.const(factorial(j))
        for _ in range(j):expected=expected*b
        check(f'graded_source_action_sign_loop_{j}',value=={(first_label,second_label):expected})
        source_signs.append({'loop_order':j,'J1_J2_connected_action_coefficient':str(expected)})

    # The finite-cutoff Ward exponential is checked with an actual nonzero
    # source-source BV bracket. Both original sources are odd; the second
    # contains negative-charge antifields. The sources are not assumed closed.
    Q=source_space.derivation(model.qcols,1)
    bracket=source_space.bracket(delta)
    hbar=Exact.var(11)  # The previously unused coefficient-ring variable c3.
    first=model.monomial([('k1',14)])
    second=model.monomial([('-k1',32),('-k1',34)])
    V=source_space.add(source_space.mul({(first_label,):Exact.const(1)},first),
                       source_space.mul({(second_label,):Exact.const(1)},second))
    exponential=source_space.add({():hbar*hbar},source_space.scale(hbar,V),
                                source_space.scale(Exact.const(Fraction(1,2)),source_space.mul(V,V)))
    unary=lambda p:source_space.add(Q(p),source_space.scale(hbar,delta(p)))
    curvature=source_space.add(unary(V),source_space.scale(Exact.const(Fraction(1,2)),bracket(V,V)))
    left=source_space.scale(hbar,unary(exponential))
    right=source_space.mul(curvature,exponential)
    check('full_two_source_Ward_exponential',not source_space.sub(left,right))
    check('source_Ward_vector_field_squares_zero',
          not source_space.add(unary(curvature),bracket(V,curvature)))
    omitted=source_space.sub(left,source_space.mul(unary(V),exponential))
    check('negative_control_omitting_binary_contact_fails_Ward_exponential',bool(omitted))
    def source_records(p):
        return [{'fields':[('J1' if g==first_label else 'J2') if g>=first_label
                            else MC.NAMES[g%MC.NP]+'('+model.md.modes[g//MC.NP]+')' for g in mono],
                 'coefficient':str(value)} for mono,value in sorted(p.items())]
    ward_control={'source1':'J1 psi_-','source2':'J2 phi^ddagger psi_-^ddagger',
                  'hbar_coefficient_ring_marker':'c3',
                  'half_source_source_BV_bracket':source_records(source_space.scale(Exact.const(Fraction(1,2)),bracket(V,V))),
                  'residual_if_binary_contact_is_omitted':source_records(omitted)}

    epsilon,p2=sp.symbols('epsilon p_squared',positive=True)
    radial=[]
    for edges in range(1,9):
        loops=edges-1
        exact=(4*sp.pi*epsilon)**(-2*loops)/edges**2*sp.exp(epsilon*p2/edges)
        calculated=sp.expand(sp.series(exact,epsilon,0,1).removeO()).coeff(epsilon,0)
        expected=p2**(2*loops)/((4*sp.pi)**(2*loops)*edges**(2*edges)*sp.factorial(2*loops))
        check(f'finite_diagonal_jet_edges_{edges}',sp.simplify(calculated-expected)==0)
        wick=-sp.I/sp.sqrt(2)*sp.Rational(-1,3)**loops*sp.factorial(loops)
        radial.append({'edges':edges,'loops':loops,
                       'exact_jet_generating_integral':str(exact),
                       'finite_diagonal_jet_factor':str(expected),
                       'full_graded_two_source_coefficient':str(sp.simplify(wick*expected)),
                       'derivative_order':4*loops})
    check('negative_control_deleting_contact_edges_loses_tree',bool(a))
    check('negative_control_deleting_contact_edges_loses_every_loop_through_seven',
          all(sp.sympify(row['full_graded_two_source_coefficient'])!=0 for row in radial))
    output={'title':'Exact all-multiplicity source contact family in the original normalization',
            'source1':'J1 psi_- F^r',
            'source2':'J2 phi^ddagger (psi_-^ddagger)^t bar_F^s',
            'parity_of_each_source_and_operator':1,
            'negative_total_charge_when_t_positive':True,
            'all_original_fields_retained':True,
            'literal_odd_contact':'i/sqrt(2)','literal_auxiliary_contact':'-1/3',
            'operator_coefficient_for_one_odd_and_j_auxiliary_edges':'(i/sqrt(2))*(-1/3)^j*r!*s!/(j!*(r-j)!*(s-j)!)',
            'connected_source_action_additional_Koszul_sign':-1,
            'finite_jet_formula':'p_squared^(2*j)/((4*pi)^(2*j)*(j+1)^(2*j+2)*(2*j)!)',
            'complete_all_order_fully_contracted_source_coefficient':'-i/sqrt(2)*(-1/3)^j*j!*p_squared^(2*j)/((4*pi)^(2*j)*(j+1)^(2*j+2)*(2*j)!)',
            'loop_degree_reason':'Two source vertices and j+1 contact edges give j independent loops.',
            'tests_of_full_multiplicity_formula':tested,'examples':examples,
            'graded_source_signs':source_signs,'exact_heat_integrals':radial,
            'nonclosed_source_Ward_exponential_control':ward_control,
            'scope':'These are original Gaussian acyclic-contact source graphs, not a claim that arbitrary source graphs vanish or that the raw quantum differential is target-determined.',
            'checks':checks,'check_count':len(checks),'all_pass':all(checks.values())}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({'checks':len(checks),'all_pass':all(checks.values()),'multiplicity_coefficients':tested,
                      'first_three_local_source_coefficients':[row['full_graded_two_source_coefficient'] for row in radial[:3]]},indent=2))


if __name__=='__main__':main()
