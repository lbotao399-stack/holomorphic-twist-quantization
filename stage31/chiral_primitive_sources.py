#!/usr/bin/env python3
"""Original Wick and open-flavour audit for three primitive chiral sources.

The three primitive ordinary classes and the matching actual classical
partner are reconstructed from original labelled Majorana slots. No open
output row is replaced by a constant-state contraction or a spinor trace.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import itertools
import json
from math import factorial
from pathlib import Path
import sys

import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'stage30'))
import chiral_two_loop_source as SOURCE


def target_flavours():
    return {
        'scalar_source':SOURCE.canonical_factors((
            ('bar_y','j','a','b'),('y','ell','a','c'),
            ('y','i','c','d'),('y','k','b','d'))),
        'open_source':SOURCE.canonical_factors((
            ('bar_y','ell','a','b'),('y','i','a','c'),
            ('y','j','b','d'),('y','k','c','d'))),
        'auxiliary_source':SOURCE.canonical_factors((
            ('bar_y','a','b','c'),('y','ell','a','d'),
            ('y','i','b','k'),('y','j','c','d'))),
    }


def wick_sign(slots,fields,lines,external):
    order=[slots.index(slot) for edge in lines for slot in edge if fields[slot]=='M']
    order += [slots.index(slot) for slot in external if fields[slot]=='M']
    return (-1)**sum(a>b for index,a in enumerate(order) for b in order[index+1:])


@lru_cache(maxsize=1)
def ordinary_matchings():
    names=('ordinary_source',)+('holomorphic_Yukawa',)*3+('antiholomorphic_Yukawa',)
    species=(('Pb','M'),)+tuple(SOURCE.ACTION[name] for name in names[1:])
    slots=[(vertex,slot) for vertex,row in enumerate(species) for slot in range(len(row))]
    fields={slot:species[slot[0]][slot[1]] for slot in slots}
    targets={value:key for key,value in target_flavours().items() if key!='auxiliary_source'}
    records={name:[] for name in targets.values()}
    for external in itertools.permutations(slots,2):
        if tuple(fields[slot] for slot in external)!=('P','M'):
            continue
        for lines in SOURCE.pairings([slot for slot in slots if slot not in external],fields):
            if not SOURCE.irreducible(set(range(5)),lines):
                continue
            flavour=SOURCE.canonical_factors(SOURCE.tensor_flavour(names,species,external,lines))
            if flavour not in targets:
                continue
            name=targets[flavour]
            scalar_output=external[0][0]
            if name=='scalar_source':
                fermion_output=external[1][0]
                middle=next(v for v in range(1,4) if v not in (scalar_output,fermion_output))
                chain=(0,4,scalar_output,middle,fermion_output)
            else:
                first=next(b[0] if a==(0,1) else a[0]
                           for a,b in lines if (0,1) in (a,b))
                middle=next(v for v in range(1,4) if v not in (scalar_output,first))
                chain=(0,first,scalar_output,middle,4)
            proper=SOURCE.proper_candidates(names,species,external,lines)
            assert not proper
            records[name].append({'external':external,'lines':lines,'chain':chain,
                                  'wick_sign':wick_sign(slots,fields,lines,external),
                                  'proper_ultraviolet_candidates':proper})
    return names,species,fields,records


@lru_cache(maxsize=1)
def auxiliary_matchings():
    names=('ordinary_source','holomorphic_Yukawa','holomorphic_Yukawa',
           'holomorphic_auxiliary','antiholomorphic_auxiliary')
    species=(('Pb','M'),)+tuple(SOURCE.ACTION[name] for name in names[1:])
    slots=[(vertex,slot) for vertex,row in enumerate(species) for slot in range(len(row))]
    fields={slot:species[slot[0]][slot[1]] for slot in slots}
    records=[]
    for external in itertools.permutations(slots,2):
        if tuple(fields[slot] for slot in external)!=('P','M'):
            continue
        for lines in SOURCE.pairings([slot for slot in slots if slot not in external],fields):
            if not SOURCE.irreducible(set(range(5)),lines):
                continue
            flavour=SOURCE.canonical_factors(SOURCE.tensor_flavour(names,species,external,lines))
            if flavour!=target_flavours()['auxiliary_source']:
                continue
            proper=SOURCE.proper_candidates(names,species,external,lines)
            assert not proper
            assert external[0][0]==3
            last=external[1][0]
            records.append({'external':external,'lines':lines,'chain':(0,3-last,last),
                            'wick_sign':wick_sign(slots,fields,lines,external),
                            'proper_ultraviolet_candidates':proper})
    return names,species,fields,records


@lru_cache(maxsize=1)
def partner_matchings():
    names=('original_three_antiscalar_partner',)+('holomorphic_Yukawa',)*3
    species=(('Pb','Pb','Pb'),)+tuple(SOURCE.ACTION[name] for name in names[1:])
    slots=[(vertex,slot) for vertex,row in enumerate(species) for slot in range(len(row))]
    fields={slot:species[slot[0]][slot[1]] for slot in slots}
    records=[]
    for external in itertools.permutations(slots,2):
        if tuple(fields[slot] for slot in external)!=('M','M'):
            continue
        for lines in SOURCE.pairings([slot for slot in slots if slot not in external],fields):
            if not SOURCE.irreducible(set(range(4)),lines):
                continue
            flavour=SOURCE.canonical_factors(SOURCE.tensor_flavour(names,species,external,lines,True))
            if flavour!=target_flavours()['scalar_source']:
                continue
            first,last=external[0][0],external[1][0]
            middle=next(v for v in range(1,4) if v not in (first,last))
            proper=SOURCE.proper_candidates(names,species,external,lines)
            assert not proper
            records.append({'external':external,'lines':lines,'chain':(first,middle,last),
                            'wick_sign':wick_sign(slots,fields,lines,external),
                            'proper_ultraviolet_candidates':proper})
    return names,species,fields,records


def full_clifford(hat_directions):
    original=SOURCE.ORIGINAL
    hats=SOURCE.hats(hat_directions)
    size=hats[0].rows
    charge=sp.kronecker_product(original.CV.C4,sp.eye(size))
    left=sp.kronecker_product((sp.eye(4)+original.CV.G5)/2,sp.eye(size))
    gamma=[sp.kronecker_product(g,sp.eye(size)) for g in original.CV.GAMMA]
    gamma += [sp.kronecker_product(original.CV.G5,g) for g in hats]
    return size,charge,left,gamma


def ordinary_replay(hat_directions,state_number,exchanged=False):
    original,contract=SOURCE.ORIGINAL,SOURCE.OPEN.contract
    size,charge,left,gamma=full_clifford(hat_directions)
    right=sp.eye(charge.rows)-left
    state=(sp.eye(size)[:,0] if state_number==0 else
           sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(size-2)))
    row=sp.kronecker_product(sp.eye(4)[0,:],state.T)
    k=sp.Matrix([1,2,3,4]+[2+a for a in range(hat_directions)])
    ell=sp.Matrix([3,1,-2,2]+[1+a for a in range(hat_directions)])
    p=sp.Matrix([2,-1,1,3]+[3-2*a for a in range(hat_directions)])
    slash=lambda vector,indices:sum((vector[index]*gamma[index] for index in indices),sp.zeros(charge.rows))
    all_indices=range(len(gamma));barred=range(4);hatted=range(4,len(gamma))
    names,species,fields,records=ordinary_matchings()
    checks=[]
    for name,graphs in records.items():
        if exchanged and name!='scalar_source':
            continue
        total=sp.zeros(1,charge.rows)
        for graph in graphs:
            tensors=[([(0,1)],original.E.array(list(row)))]
            tensors += [([(vertex,1),(vertex,2)],original.E.array(
                (charge*left/2 if vertex!=4 else -charge*right/2).tolist()))
                        for vertex in range(1,5)]
            for a,b in graph['lines']:
                if fields[a]!='M':
                    continue
                for index,(first,last) in enumerate(zip(graph['chain'],graph['chain'][1:])):
                    if {a[0],b[0]}=={first,last}:
                        momentum=((k,ell,ell+p,ell-k) if exchanged else (k,ell,ell,ell-k-p))[index]
                        if a[0]!=first:
                            momentum=-momentum
                        break
                else:
                    raise AssertionError('Original chain edge was not routed')
                tensors.append(([a,b],original.E.array(
                    (-sp.I*slash(momentum,all_indices)*charge.inv()).tolist())))
            value=contract(tensors,[graph['external'][1]])
            total += graph['wick_sign']/sp.Integer(factorial(3))*sp.Matrix(
                1,charge.rows,[original.E.QQ_I.to_sympy(value[index]) for index in range(charge.rows)])
        if name=='scalar_source':
            expected=-row*slash(k,barred)*slash(ell,barred)
            expected*=slash(ell+p if exchanged else ell,hatted)*slash(ell-k if exchanged else ell-k-p,hatted)
        else:
            expected=sum(ell[index]**2 for index in hatted)*row*slash(k,hatted)*slash(ell-k-p,barred)
        assert total==sp.expand(expected),(name,hat_directions,state_number)
        checks.append({'family':name,'original_labelled_matchings':len(graphs),
                       'full_open_output_entries':charge.rows,'all_entries_agree':True})
    return {'hat_directions':hat_directions,'constant_source_state':state_number,
            'external_momentum_assignment':'scalar(p),fermion(0)' if exchanged else 'scalar(0),fermion(p)',
            'closed_fermion_loops':0,'matrix_replays':checks,
            'normalization':'All four original Yukawa halves, one antiholomorphic minus, 1/3! expansion, and every original Majorana Wick sign are retained.'}


def partner_replay(hat_directions):
    original,contract=SOURCE.ORIGINAL,SOURCE.OPEN.contract
    size,charge,left,gamma=full_clifford(hat_directions)
    k=sp.Matrix([1,2,3,4]+[2+a for a in range(hat_directions)])
    ell=sp.Matrix([3,1,-2,2]+[1+a for a in range(hat_directions)])
    slash=lambda vector,indices:sum((vector[index]*gamma[index] for index in indices),sp.zeros(charge.rows))
    names,species,fields,graphs=partner_matchings()
    total=sp.zeros(charge.rows)
    for graph in graphs:
        # i sqrt(2) is factored out. The actual source coefficient is
        # -i sqrt(2)/2, not a fitted symmetry factor.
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
                raise AssertionError('Original partner edge was not routed')
            tensors.append(([a,b],original.E.array(
                (-sp.I*slash(momentum,range(len(gamma)))*charge.inv()).tolist())))
        value=contract(tensors,list(graph['external']))
        total += graph['wick_sign']/sp.Integer(factorial(3))*sp.Matrix(
            charge.rows,charge.rows,[original.E.QQ_I.to_sympy(value[i,j])
                                     for i in range(charge.rows) for j in range(charge.rows)])
    expected=sp.expand(charge*left*slash(k,range(4,len(gamma)))*slash(ell,range(4,len(gamma))))
    assert total==expected,hat_directions
    return {'hat_directions':hat_directions,'original_labelled_matchings':len(graphs),
            'full_open_matrix_entries':charge.rows**2,'all_entries_agree':True,
            'full_numerator':'i sqrt(2) C_d (1+gamma5)/2 slashhat(k) slashhat(ell)',
            'closed_fermion_loops':0}


def auxiliary_replay(hat_directions,state_number):
    original,contract=SOURCE.ORIGINAL,SOURCE.OPEN.contract
    size,charge,left,gamma=full_clifford(hat_directions)
    state=(sp.eye(size)[:,0] if state_number==0 else
           sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(size-2)))
    row=sp.kronecker_product(sp.eye(4)[0,:],state.T)
    k=sp.Matrix([1,2,3,4]+[2+a for a in range(hat_directions)])
    ell=sp.Matrix([3,1,-2,2]+[1+a for a in range(hat_directions)])
    slash=lambda vector,indices:sum((vector[index]*gamma[index] for index in indices),sp.zeros(charge.rows))
    names,species,fields,graphs=auxiliary_matchings()
    total=sp.zeros(1,charge.rows)
    for graph in graphs:
        # Both original F-vertex halves and the actual internal F/bar-F
        # propagator -1 remain. No auxiliary equation of motion is used.
        tensors=[([(0,1)],original.E.array(list(row))),([],original.E.array(-sp.Rational(1,4)))]
        tensors += [([(vertex,1),(vertex,2)],original.E.array((charge*left/2).tolist()))
                    for vertex in (1,2)]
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
                raise AssertionError('Original auxiliary-source edge was not routed')
            tensors.append(([a,b],original.E.array(
                (-sp.I*slash(momentum,range(len(gamma)))*charge.inv()).tolist())))
        value=contract(tensors,[graph['external'][1]])
        total += sp.Rational(graph['wick_sign'],2)*sp.Matrix(
            1,charge.rows,[original.E.QQ_I.to_sympy(value[index]) for index in range(charge.rows)])
    expected=sp.expand(row*slash(k,range(4,len(gamma)))*slash(ell,range(4,len(gamma))))
    assert total==expected,(hat_directions,state_number)
    return {'hat_directions':hat_directions,'constant_source_state':state_number,
            'original_labelled_matchings':len(graphs),'full_open_output_entries':charge.rows,
            'all_entries_agree':True,'full_numerator':'original plus-source row slashhat(k) slashhat(ell)',
            'internal_auxiliary_propagator':'-1; both original auxiliary vertices and every scalar slot remain',
            'interaction_expansion':'1/2! for the two identical holomorphic Yukawa vertices'}


def infrared_audit():
    epsilon=sp.Symbol('epsilon')
    regions={
        'four_Yukawa_primitives':{
            'single_k_zero':2-2*epsilon,'single_k_plus_p_zero':1-2*epsilon,
            'single_ell_zero':1-2*epsilon,'single_k_minus_ell_zero':1-2*epsilon,
            'single_k_minus_ell_plus_p_zero':2-2*epsilon,
            'joint_k_ell_zero':2-4*epsilon,'joint_k_minus_p_ell_zero':2-4*epsilon,
            'joint_k_ell_minus_p':3-4*epsilon,'joint_k_zero_ell_p':5-4*epsilon,
            'proper_one_loop_UV_k_large':-3-2*epsilon,
            'proper_one_loop_UV_ell_large':-2-2*epsilon,
            'proper_one_loop_UV_k_ell_large_fixed_difference':-2-2*epsilon,
        },
        'actual_partner':{
            'single_k_zero':-2*epsilon,'single_ell_zero':2-2*epsilon,
            'single_ell_plus_p_zero':1-2*epsilon,'single_k_minus_ell_zero':1-2*epsilon,
            'joint_k_ell_zero':1-4*epsilon,'joint_k_ell_minus_p':3-4*epsilon,
            'joint_k_zero_ell_minus_p':2-4*epsilon,
            'proper_one_loop_UV_k_large':-2-2*epsilon,
            'proper_one_loop_UV_ell_large':-2-2*epsilon,
            'proper_one_loop_UV_k_ell_large_fixed_difference':-3-2*epsilon,
        },
        'auxiliary_primitive':{
            'single_k_zero':2-2*epsilon,'single_ell_zero':2-2*epsilon,
            'single_k_plus_p_zero':1-2*epsilon,'single_ell_plus_p_zero':1-2*epsilon,
            'single_k_minus_ell_zero':1-2*epsilon,
            'joint_k_ell_zero':3-4*epsilon,'joint_k_ell_minus_p':1-4*epsilon,
            'joint_k_zero_ell_minus_p':4-4*epsilon,'joint_k_minus_p_ell_zero':4-4*epsilon,
            'proper_one_loop_UV_k_large':-2-2*epsilon,
            'proper_one_loop_UV_ell_large':-2-2*epsilon,
            'proper_one_loop_UV_k_ell_large_fixed_difference':-3-2*epsilon,
        },
        'exchanged_four_Yukawa_scalar_primitive':{
            'single_k_zero':2-2*epsilon,'single_ell_zero':2-2*epsilon,
            'single_k_plus_p_zero':1-2*epsilon,'single_ell_plus_p_zero':2-2*epsilon,
            'single_k_minus_ell_zero':-2*epsilon,
            'joint_k_ell_zero':2-4*epsilon,'joint_k_ell_minus_p':1-4*epsilon,
            'joint_k_zero_ell_minus_p':5-4*epsilon,'joint_k_minus_p_ell_zero':4-4*epsilon,
            'proper_one_loop_UV_k_large':-3-2*epsilon,
            'proper_one_loop_UV_ell_large':-2-2*epsilon,
            'proper_one_loop_UV_k_ell_large_fixed_difference':-2-2*epsilon,
        },
    }
    for family,powers in regions.items():
        for name,power in powers.items():
            if 'UV' in name:
                assert power.subs(epsilon,0)<-1
            else:
                assert power.subs(epsilon,0)>-1 and power.subs(epsilon,sp.Rational(1,2))>=-1
    return {'radial_powers':{family:{name:str(power) for name,power in powers.items()}
                            for family,powers in regions.items()},
            'common_original_integral_strip':'0 < Re(epsilon) < 1/2',
            'overall_UV_radial_power':'-1-4 epsilon',
            'ordinary_r_routing':'r=k-ell; r=0 is k=ell, r=-p is ell=k+p, k=r is ell=0',
            'scope':'All finite soft hyperplanes and their nonempty overlapping corners for p^2>0 are retained. The bound is for full external hatted momenta. Individual scalar integrals generated by tensor reduction may have infrared poles; they are used only through meromorphic identities and summed before taking epsilon to zero.'}


def open_ward_difference():
    hat_ratio=sp.Symbol('hat_p_squared_over_p_squared')
    ordinary=(sp.Rational(1,6)+(sp.zeta(3)/5-sp.Rational(2,5))*hat_ratio
              +(sp.Rational(11,20)-2*sp.zeta(3)/5)*hat_ratio**2)
    exchanged=(sp.Rational(1,6)+(sp.Rational(3,40)-sp.zeta(3)/10)*hat_ratio
               +(sp.Rational(47,120)-3*sp.zeta(3)/10)*hat_ratio**2)
    partner=sp.Rational(1,4)-hat_ratio/2
    assert sp.factor(exchanged-ordinary-(19-12*sp.zeta(3))*hat_ratio*(3-hat_ratio)/120)==0
    records=[]
    for hat_directions,state_number in itertools.product((1,3),(0,1)):
        size,charge,left,gamma=full_clifford(hat_directions)
        state=(sp.eye(size)[:,0] if state_number==0 else
               sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(size-2)))
        plus=sp.kronecker_product(sp.eye(4)[0,:],state.T)
        minus=sp.kronecker_product(sp.eye(4)[1,:],state.T)
        source_tensor=plus.T*minus-minus.T*plus
        charge_tensor=charge*left
        # Direct exterior differentiation retains BOTH independently
        # calculated momentum routings. Fermion antisymmetry exchanges
        # momenta as well as output indices; it is not an assertion of
        # antisymmetry at a fixed asymmetric momentum assignment.
        direct=sp.zeros(charge.rows)
        for a,b in itertools.product(range(charge.rows),repeat=2):
            direct[a,b]=(exchanged*plus[a]*minus[b]-ordinary*minus[a]*plus[b]
                         -partner*(charge_tensor[a,b]-charge_tensor[b,a])/2)
        expected=exchanged*plus.T*minus-ordinary*minus.T*plus-partner*charge_tensor
        reversed_momenta=ordinary*plus.T*minus-exchanged*minus.T*plus-partner*charge_tensor
        assert direct==expected
        assert expected==-reversed_momenta.T
        assert expected.T!=-expected
        assert expected.subs(hat_ratio,0)==sp.Rational(1,6)*source_tensor-sp.Rational(1,4)*charge_tensor
        assert source_tensor!=charge_tensor
        records.append({'hat_directions':hat_directions,'constant_state':state_number,
                        'all_full_output_entries':charge.rows**2,'all_entries_agree':True,
                        'source_tensor_and_charge_tensor_are_distinct':True,
                        'local_full_matrix_is_nonzero':True,
                        'Fermi_exchange_includes_momentum_exchange':True,
                        'wrong_fixed_momentum_antisymmetry_is_rejected':True})
    return {'finite_two_fermion_vertex':
            'i sqrt(2)/(16 pi^2)^2 * sum bar_y^{jab} y_{ell ac} y_{icd} y_{kbd} * '
            '{[1/6+(3/40-zeta(3)/10)h+(47/120-3 zeta(3)/10)h^2] s_plus^T s_minus '
            '-[1/6+(zeta(3)/5-2/5)h+(11/20-2 zeta(3)/5)h^2] s_minus^T s_plus '
            '-(1/4-h/2) C_d (1+gamma5)/2}',
            'local_two_fermion_vertex':
            'i sqrt(2)/(16 pi^2)^2 * sum bar_y^{jab} y_{ell ac} y_{icd} y_{kbd} * '
            '{(1/6)(s_plus^T s_minus-s_minus^T s_plus) -(1/4) C_d (1+gamma5)/2}',
            'meaning':'The calculated two-fermion part of (S,R^(2)O)-R^(2)s_0O in the displayed primitive flavour class, with full outputs at momenta(0,p). Both scalar/fermion momentum assignments of the ordinary source have been independently integrated. Source and rigid-ghost rows are the original rows.',
            'local_full_matrix':'(1/6)(s_plus^T s_minus-s_minus^T s_plus)-(1/4)C_d(1+gamma5)/2',
            'density_normalization':'The vertex is antisymmetric under joint exchange of Majorana output and momentum labels; its density has1/2.',
            'replays':records,
            'scope':'The two ordinary momentum kernels are unequal by(19-12 zeta(3))h(3-h)/120. No contraction of the full output matrix or physical-current identification is performed.'}


def certificate():
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    original=SOURCE.census()
    targets=target_flavours()
    selected={name:[] for name in targets}
    primitive=[]
    for pool in original['ordinary_two_loop_source']:
        for graph in pool['topology_and_open_flavour_classes']:
            if not graph['proper_ultraviolet_candidates']:
                primitive.append(graph)
            for name,target in targets.items():
                if SOURCE.canonical_factors(graph['open_flavour_tensor'])==target:
                    selected[name].append(graph)
    check('exactly_three_original_ordinary_primitive_classes',len(primitive)==3)
    for name,graphs in selected.items():
        check(name+'_is_one_complete_flavour_class',len(graphs)==1 and graphs[0]['labelled_matchings']==(32 if name=='auxiliary_source' else 96))
        check(name+'_has_no_proper_subgraph',not graphs[0]['proper_ultraviolet_candidates'])
    ordinary=ordinary_matchings()[3]
    check('192_original_ordinary_contractions',sum(map(len,ordinary.values()))==192)
    auxiliary=auxiliary_matchings()[3]
    check('32_original_auxiliary_source_contractions',len(auxiliary)==32)
    partners=partner_matchings()[3]
    check('96_original_matching_partner_contractions',len(partners)==96)
    target=targets['scalar_source']
    exchanged=tuple((factor[0],)+tuple({'k':'ell','ell':'k'}.get(index,index)
                                     for index in factor[1:]) for factor in target)
    check('scalar_source_flavour_is_symmetric_in_outputs',SOURCE.canonical_factors(exchanged)==target)
    partner_rows=[]
    for output,pools in original['actual_classical_partner_two_loop'].items():
        matching=[graph for pool in pools for graph in pool['topology_and_open_flavour_classes']
                  if SOURCE.canonical_factors(graph['open_flavour_tensor'])==target]
        check('actual_partner_'+output+'_count',sum(graph['labelled_matchings'] for graph in matching)==(96 if output=='M_M' else 0))
        partner_rows.extend({'output':output,**graph} for graph in matching)
        check('auxiliary_source_absent_from_actual_partner_'+output,
              all(SOURCE.canonical_factors(graph['open_flavour_tensor'])!=targets['auxiliary_source']
                  for pool in pools for graph in pool['topology_and_open_flavour_classes']))
    lower=[]
    for name,outputs in original['ordinary_one_loop_lower_source_operation'].items():
        for output,pools in outputs.items():
            for pool in pools:
                for graph in pool['topology_and_open_flavour_classes']:
                    flavour=SOURCE.composed_lower_flavour(name,graph['open_flavour_tensor'])
                    lower.append({'source':name,'output':output,'flavour':flavour})
                    check('selected_flavour_absent_from_composed_lower_'+str(len(lower)),flavour!=target)
                    check('auxiliary_flavour_absent_from_composed_lower_'+str(len(lower)),
                          flavour!=targets['auxiliary_source'])
    replays=[ordinary_replay(count,state) for count,state in itertools.product((1,3),(0,1))]
    partner_replays=[partner_replay(count) for count in (1,3)]
    auxiliary_replays=[auxiliary_replay(count,state) for count,state in itertools.product((1,3),(0,1))]
    exchanged_replays=[ordinary_replay(count,state,True) for count,state in itertools.product((1,3),(0,1))]
    check('four_complete_original_ordinary_matrix_replays',len(replays)==4)
    check('two_complete_original_partner_matrix_replays',len(partner_replays)==2)
    check('four_complete_original_auxiliary_matrix_replays',len(auxiliary_replays)==4)
    check('four_complete_exchanged_routing_original_matrix_replays',len(exchanged_replays)==4)
    infrared=infrared_audit()
    check('complete_original_IR_and_proper_UV_power_audit',True)
    ward=open_ward_difference()
    check('exact_common_basis_open_Ward_difference',len(ward['replays'])==4)
    # The 1/2 factor is the exact Majorana source-density/vertex relation.
    # Independent two-generator exterior differentiation yields the same
    # off-diagonal antisymmetric vertex, with no extra half in the vertex.
    for a,b in itertools.product(range(4),repeat=2):
        matrix=SOURCE.ORIGINAL.CV.C4*(sp.eye(4)+SOURCE.ORIGINAL.CV.G5)/2
        check('Majorana_density_second_derivative_'+str(a)+'_'+str(b),
              (matrix[a,b]-matrix[b,a])/2==matrix[a,b])
    return {'schema':'stage31-original-primitive-chiral-source-audit-v1',
            'checks':checks,'check_count':len(checks),'all_checks_passed':True,
            'input':'barphi_i (psi_plus^j+i sqrt(2) barF-antifield^j)',
            'coupling_scope':'massless, zero gauge coupling, original y^3 bar_y sector',
            'kinematics':'scalar-output momentum zero; full continued fermion-output p with p^2>0',
            'complete_ordinary_selected_classes':selected,
            'actual_classical_partner_matching_classes':partner_rows,
            'ordinary_literal_matchings':ordinary,
            'partner_literal_matchings':partners,
            'auxiliary_literal_matchings':auxiliary,
            'ordinary_matrix_replays':replays,'partner_matrix_replays':partner_replays,
            'auxiliary_matrix_replays':auxiliary_replays,'infrared_and_UV_audit':infrared,
            'exchanged_ordinary_matrix_replays':exchanged_replays,
            'calculated_open_Ward_difference':ward,
            'composed_lower_source_flavour_audit':lower,
            'restoring_scope':'Each target has only its displayed primitive ordinary class. Proper source/bulk counterterms and fixed one-loop scalar-restoring insertions have different flavour contractions. The actual cubic-antiscalar partner is retained; independent finite source/partner changes are zero in the inherited convention.',
            'isolated_recovered_phi_F_local_coefficients':{
                'four_Yukawa_primitive':'i sqrt(2)/[6 (16 pi^2)^2] times sum bar_y^{j a b} y_{ell a c} y_{i c d} y_{k b d}',
                'auxiliary_primitive':'i sqrt(2)/[4 (16 pi^2)^2] times sum bar_y^{a b c} y_{ell a d} y_{i b k} y_{j c d}'},
            'two_fermion_scope':'The Q0 variation of the ordinary source has the original source-row/rigid-ghost-row tensor. The subtracted actual partner has C_d(1+gamma5)/2 with coefficient -i sqrt(2)/[8 (16 pi^2)^2] in its Majorana density. These different open tensors are not identified.',
            'physical_charge_scope':'No complete physical Q2 or Q3 is inferred. Remaining source classes, general external scalar momentum, derivative words and physical-current matching are separate.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    result=certificate()
    encoded=json.dumps(result,indent=2)+'\n'
    target=Path(__file__).with_suffix('.json')
    if args.check:
        assert target.read_text()==encoded,'Primitive-source audit differs from complete regeneration'
    else:
        target.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'check_count':result['check_count'],
                      'ordinary_matchings':224,'actual_partner_matchings':96,
                      'ordinary_matrix_replays':4,'auxiliary_matrix_replays':4,
                      'exchanged_ordinary_matrix_replays':4,
                      'partner_matrix_replays':2}),flush=True)


if __name__=='__main__':
    main()
