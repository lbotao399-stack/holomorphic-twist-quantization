#!/usr/bin/env python3
"""Complete actual cubic-antiscalar partner with two Majorana outputs.

All three canonical flavour classes are reconstructed from the original
source, all 288 Wick contractions, and the full open charge tensor.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import itertools
import json
from math import factorial
from pathlib import Path
import sympy as sp
import chiral_primitive_sources as ORIGINAL
import chiral_primitive_integrals as INTEGRALS

SOURCE=ORIGINAL.SOURCE


def target_flavours():
    return {
        'spectator_at_middle':SOURCE.canonical_factors((
            ('bar_y','j','a','b'),('y','i','c','d'),('y','k','a','c'),('y','ell','b','d'))),
        'spectator_at_zero_momentum_endpoint':SOURCE.canonical_factors((
            ('bar_y','j','a','b'),('y','i','k','c'),('y','a','c','d'),('y','b','d','ell'))),
        'spectator_at_p_momentum_endpoint':SOURCE.canonical_factors((
            ('bar_y','j','a','b'),('y','i','ell','c'),('y','a','c','d'),('y','b','d','k'))),
    }


@lru_cache(maxsize=1)
def all_original_matchings():
    names=('original_three_antiscalar_partner',)+('holomorphic_Yukawa',)*3
    species=(('Pb','Pb','Pb'),)+tuple(SOURCE.ACTION[name] for name in names[1:])
    slots=[(vertex,slot) for vertex,row in enumerate(species) for slot in range(len(row))]
    fields={slot:species[slot[0]][slot[1]] for slot in slots}
    targets={value:key for key,value in target_flavours().items()}
    records={name:[] for name in targets.values()}
    rejected_unknown=[]
    for external in itertools.permutations(slots,2):
        if tuple(fields[slot] for slot in external)!=('M','M'):
            continue
        for lines in SOURCE.pairings([slot for slot in slots if slot not in external],fields):
            if not SOURCE.irreducible(set(range(4)),lines):
                continue
            flavour=SOURCE.canonical_factors(SOURCE.tensor_flavour(names,species,external,lines,True))
            if flavour not in targets:
                rejected_unknown.append(flavour)
                continue
            name=targets[flavour]
            first,last=external[0][0],external[1][0]
            middle=next(v for v in range(1,4) if v not in (first,last))
            chain=(first,middle,last)
            fermion_edges={tuple(sorted((a[0],b[0]))) for a,b in lines if fields[a]=='M'}
            assert fermion_edges=={tuple(sorted((first,middle))),tuple(sorted((middle,last)))}
            scalar_edges={tuple(sorted((a[0],b[0]))) for a,b in lines if fields[a]!='M'}
            assert scalar_edges=={(0,1),(0,2),(0,3)}
            spectator=next(b[0] if a==(0,0) else a[0] for a,b in lines if (0,0) in (a,b))
            assert spectator=={'spectator_at_middle':middle,
                               'spectator_at_zero_momentum_endpoint':first,
                               'spectator_at_p_momentum_endpoint':last}[name]
            proper=SOURCE.proper_candidates(names,species,external,lines)
            assert not proper
            records[name].append({'external':external,'lines':lines,'chain':chain,
                                  'spectator_vertex':spectator,
                                  'wick_sign':ORIGINAL.wick_sign(slots,fields,lines,external),
                                  'proper_ultraviolet_candidates':proper})
    assert not rejected_unknown,'An additional original partner flavour class was found'
    return names,species,fields,records


def full_open_replay(hat_directions):
    original,contract=SOURCE.ORIGINAL,SOURCE.OPEN.contract
    size,charge,left,gamma=ORIGINAL.full_clifford(hat_directions)
    k=sp.Matrix([1,2,3,4]+[2+a for a in range(hat_directions)])
    ell=sp.Matrix([3,1,-2,2]+[1+a for a in range(hat_directions)])
    slash=lambda vector,indices:sum((vector[index]*gamma[index] for index in indices),sp.zeros(charge.rows))
    names,species,fields,records=all_original_matchings()
    result=[]
    for name,graphs in records.items():
        total=sp.zeros(charge.rows)
        for graph in graphs:
            # i sqrt(2) is factored out; the original source is -1/2.
            tensors=[([],original.E.array(-sp.Rational(1,2)))]
            tensors += [([(vertex,1),(vertex,2)],original.E.array((charge*left/2).tolist()))
                        for vertex in range(1,4)]
            for a,b in graph['lines']:
                if fields[a]!='M':
                    continue
                for index,(first,last) in enumerate(zip(graph['chain'],graph['chain'][1:])):
                    if {a[0],b[0]}=={first,last}:
                        momentum=(k,ell)[index]
                        if a[0]!=first:
                            momentum=-momentum
                        break
                else:
                    raise AssertionError('Original partner fermion edge was not routed')
                tensors.append(([a,b],original.E.array(
                    (-sp.I*slash(momentum,range(len(gamma)))*charge.inv()).tolist())))
            value=contract(tensors,list(graph['external']))
            total += graph['wick_sign']/sp.Integer(factorial(3))*sp.Matrix(
                charge.rows,charge.rows,[original.E.QQ_I.to_sympy(value[i,j])
                                         for i in range(charge.rows) for j in range(charge.rows)])
        expected=sp.expand(charge*left*slash(k,range(4,len(gamma)))*slash(ell,range(4,len(gamma))))
        assert total==expected,(hat_directions,name)
        result.append({'flavour_class':name,'original_labelled_contractions':len(graphs),
                       'all_open_matrix_entries':charge.rows**2,'all_entries_agree':True})
    return {'independent_hatted_directions':hat_directions,'full_spinor_dimension':charge.rows,
            'classes':result,'original_source_coefficient':'-i sqrt(2)/2',
            'summed_full_numerator':'i sqrt(2) C_d (1+gamma5)/2 slashhat(k) slashhat(ell)',
            'Majorana_vertex_to_density_factor':'1/2'}


def certificate():
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    census=SOURCE.census()['actual_classical_partner_two_loop']
    targets=target_flavours()
    grouped={name:[] for name in targets}
    raw_classes=[]
    for pool in census['M_M']:
        for graph in pool['topology_and_open_flavour_classes']:
            raw_classes.append(graph)
            target=SOURCE.canonical_factors(graph['open_flavour_tensor'])
            matching=[name for name,value in targets.items() if value==target]
            check('raw_class_'+str(len(raw_classes))+'_has_one_canonical_assignment',len(matching)==1)
            grouped[matching[0]].append(graph)
    check('all_six_original_raw_partner_classes',len(raw_classes)==6)
    for name,graphs in grouped.items():
        check(name+'_two_raw_classes_96_contractions',len(graphs)==2 and sum(g['labelled_matchings'] for g in graphs)==96)
        check(name+'_has_no_proper_ultraviolet_subgraph',all(not g['proper_ultraviolet_candidates'] for g in graphs))
    check('no_original_phi_F_irreducible_partner',all(not pool['topology_and_open_flavour_classes'] for pool in census['P_F']))
    records=all_original_matchings()[3]
    check('all_288_original_Majorana_contractions',sum(map(len,records.values()))==288)
    check('each_canonical_class_has_96_literal_contractions',all(len(graphs)==96 for graphs in records.values()))
    replays=[full_open_replay(hat) for hat in (1,3)]
    check('six_complete_full_output_matrix_replays',sum(len(row['classes']) for row in replays)==6)
    exchanged={}
    for name,flavour in targets.items():
        exchanged[name]=SOURCE.canonical_factors(tuple((factor[0],)+tuple(
            {'k':'ell','ell':'k'}.get(index,index) for index in factor[1:]) for factor in flavour))
    check('middle_flavour_is_symmetric_in_outputs',exchanged['spectator_at_middle']==targets['spectator_at_middle'])
    check('endpoint_flavours_exchange_with_outputs',
          exchanged['spectator_at_zero_momentum_endpoint']==targets['spectator_at_p_momentum_endpoint'] and
          exchanged['spectator_at_p_momentum_endpoint']==targets['spectator_at_zero_momentum_endpoint'])
    products=INTEGRALS.gamma_decomposition(INTEGRALS.exact_partner())
    finite=sp.expand(sum(INTEGRALS.series_from_signature(sig,rat) for sig,rat in products.items()))
    epsilon,hat_ratio=INTEGRALS.e,INTEGRALS.h
    for order in (-3,-2,-1):
        check('complete_partner_pole_'+str(order),finite.coeff(epsilon,order)==0)
    check('common_full_finite_kernel',sp.factor(finite-sp.Rational(1,4)+hat_ratio/2)==0)
    original_IR=ORIGINAL.infrared_audit()
    return {'schema':'stage31-complete-cubic-antiscalar-partner-v1',
            'checks':checks,'check_count':len(checks),'all_checks_passed':True,
            'actual_original_partner':'-i sqrt(2)/2 * sum bar_y^{jmn} barphi_i barphi_m barphi_n',
            'output_momenta':'Psi^k_alpha(0), Psi^ell_beta(p), p^2>0; p fully continued',
            'canonical_flavour_classes':targets,'complete_raw_original_classes':grouped,
            'literal_matchings':records,'full_open_replays':replays,
            'common_routed_denominator':'(k^2)^2 ell^2 (ell+p)^2 (k-ell)^2',
            'common_full_vertex':'i sqrt(2)/(16 pi^2)^2 * (1/4-hat(p)^2/(2p^2)) * [C_d (1+gamma5)/2]_{alpha beta} times the sum of all three displayed flavour tensors',
            'common_all_epsilon_Gamma_products':[
                {'Gamma_1_plus_multiple_epsilon_powers':[[str(c),str(power)] for c,power in sig],
                 'rational_coefficient':str(sp.factor(rat))} for sig,rat in products.items()],
            'common_loop_factor':'exp(2 gamma_E epsilon) * (mu^2/p^2)^(2 epsilon) / (16 pi^2)^2',
            'Majorana_density_factor':'1/2 relative to the full vertex',
            'proper_and_overall_counterterms':'All three classes have no proper UV candidate and zero overall source pole.',
            'finite_restoring_scope':'No lower-loop graph with these two outputs and the same y^3 bar_y degree accepts an inherited finite bulk restoring insertion. Independent finite partner and coupling changes are zero in the stated convention.',
            'infrared_radial_powers':original_IR['radial_powers']['actual_partner'],
            'infrared_convergence_strip':original_IR['common_original_integral_strip'],
            'tensor_scope':'The nondegenerate full C_d(1+gamma5)/2 tensor is retained. It is not identified with an ordinary-source/rigid-ghost rank-one tensor.',
            'completion_scope':'The complete actual cubic-antiscalar partner into two Majorana fields at the stated massless, zero-gauge-coupling, y^3 bar_y order and momenta. No complete physical Q2, Q3, general output momenta, or derivative-word result is asserted.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    result=certificate()
    encoded=json.dumps(result,indent=2)+'\n'
    target=Path(__file__).with_suffix('.json')
    if args.check:
        assert target.read_text()==encoded,'Complete classical-partner certificate differs from exact regeneration'
    else:
        target.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'check_count':result['check_count'],
                      'complete_canonical_flavour_classes':3,'original_labelled_contractions':288,
                      'complete_Majorana_matrix_replays':6,'finite_kernel':'1/4-hat(p)^2/(2p^2)'}),flush=True)


if __name__=='__main__':
    main()
