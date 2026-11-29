#!/usr/bin/env python3
"""Original same-chirality scalar insertion with its complete open spinor row.

The scalar output has zero momentum. All continued components of the
fermion-output momentum remain, as do the strict and finite scalar
counterterms. This is one ordinary source class, not the physical Q2.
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

epsilon,logarithm=SOURCE.NESTED.epsilon,SOURCE.NESTED.L
hat_ratio=sp.Symbol('hat_p_squared_over_p_squared')


def target_flavour():
    return SOURCE.canonical_factors((
        ('bar_y','ell','a','b'),('y','i','c','d'),
        ('y','a','c','d'),('y','b','j','k')))


@lru_cache(maxsize=1)
def original_matchings():
    names=('ordinary_source',)+('holomorphic_Yukawa',)*3+('antiholomorphic_Yukawa',)
    species=(('Pb','M'),)+tuple(SOURCE.ACTION[name] for name in names[1:])
    slots=[(v,slot) for v,row in enumerate(species) for slot in range(len(row))]
    fields={slot:species[slot[0]][slot[1]] for slot in slots}
    records=[]
    for external in itertools.permutations(slots,2):
        if tuple(fields[slot] for slot in external)!=('P','M'):
            continue
        for lines in SOURCE.pairings([slot for slot in slots if slot not in external],fields):
            if not SOURCE.irreducible(set(range(5)),lines):
                continue
            flavour=SOURCE.canonical_factors(SOURCE.tensor_flavour(names,species,external,lines))
            if flavour!=target_flavour():
                continue
            assert external[1][0]==4
            inner_first=next(b[0] if a==(0,0) else a[0]
                             for a,b in lines if (0,0) in (a,b))
            inner_last=next(v for v in range(1,4) if v not in (inner_first,external[0][0]))
            bubble=[edge for edge in lines if {edge[0][0],edge[1][0]}=={inner_first,inner_last}]
            assert len(bubble)==2 and all(fields[edge[0]]=='M' for edge in bubble)
            order=[slots.index(slot) for edge in lines for slot in edge if fields[slot]=='M']
            order.append(slots.index(external[1]))
            sign=(-1)**sum(a>b for index,a in enumerate(order) for b in order[index+1:])
            proper=SOURCE.proper_candidates(names,species,external,lines)
            assert len(proper)==1 and proper[0]['role']=='bulk'
            assert proper[0]['external_species']==['P','P']
            assert proper[0]['superficial_degree']==2
            assert set(proper[0]['edge_indices'])=={lines.index(edge) for edge in bubble}
            records.append({'external':external,'lines':lines,'inner_first':inner_first,
                            'inner_last':inner_last,'wick_sign':sign,
                            'proper_uv_candidates':proper})
    assert len(records)==48
    return names,species,fields,records


def literal_replay(hat_directions,state_number):
    original=SOURCE.ORIGINAL
    hats=SOURCE.hats(hat_directions)
    size=hats[0].rows
    state=(sp.eye(size)[:,0] if state_number==0 else
           sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(size-2)))
    charge=sp.kronecker_product(original.CV.C4,sp.eye(size))
    left=sp.kronecker_product((sp.eye(4)+original.CV.G5)/2,sp.eye(size))
    right=sp.eye(charge.rows)-left
    gamma=[sp.kronecker_product(g,sp.eye(size)) for g in original.CV.GAMMA]
    gamma += [sp.kronecker_product(original.CV.G5,g) for g in hats]
    row=sp.kronecker_product(sp.eye(4)[0,:],state.T)
    k=sp.Matrix([1,2,3,4]+[2+a for a in range(hat_directions)])
    p=sp.Matrix([2,-1,1,3]+[3-2*a for a in range(hat_directions)])
    ell=sp.Matrix([3,1,-2,2]+[1+a for a in range(hat_directions)])
    q=k+p
    slash=lambda vector,indices:sum((vector[index]*gamma[index] for index in indices),sp.zeros(charge.rows))
    names,species,fields,records=original_matchings()
    total=sp.zeros(1,charge.rows)
    for record in records:
        external,lines,inner=record['external'],record['lines'],record['inner_first']
        tensors=[([(0,1)],original.E.array(list(row)))]
        tensors += [([(v,1),(v,2)],original.E.array(
            (charge*left/2 if v!=4 else -charge*right/2).tolist())) for v in range(1,5)]
        for first,second in lines:
            if fields[first]!='M':
                continue
            if 0 in (first[0],second[0]):
                start,momentum=(0,1),-k
            elif {first[0],second[0]}=={external[0][0],4}:
                start=first if first[0]==external[0][0] else second
                momentum=-k
            else:
                start=first if first[0]==inner else second
                momentum=ell if start[1]==1 else q-ell
            if first!=start:
                momentum=-momentum
            tensors.append(([first,second],original.E.array(
                (-sp.I*slash(momentum,range(len(gamma)))*charge.inv()).tolist())))
        value=SOURCE.OPEN.contract(tensors,[external[1]])
        # Only the genuine closed Majorana loop is normalized to Tr(1)=4.
        total += sp.Rational(record['wick_sign'],factorial(3)*size)*sp.Matrix(
            1,charge.rows,[original.E.QQ_I.to_sympy(value[index]) for index in range(charge.rows)])
    inner=sum(ell[index]*(q[index]-ell[index]) for index in range(4,len(gamma)))
    expected=inner*row*slash(k,range(4,len(gamma)))*slash(k,range(4))
    assert total==sp.expand(expected)
    return {'hat_directions':hat_directions,'constant_source_state':state_number,
            'original_labelled_matchings':len(records),'full_open_output_entries':charge.rows,
            'all_entries_agree':True,
            'complete_numerator':'+hat(ell) dot hat(k+p-ell) * original_source_row * slashhat(k) * slashbar(k)',
            'normalization':'1/3!, four original Yukawa halves, antiholomorphic minus, every Majorana Wick sign; Tr(1)=4 only for the closed loop'}


def tensor_ratios(inner_bubbles):
    assert inner_bubbles in (0,1)
    b=inner_bubbles
    first=(b+1)*epsilon*(1-epsilon)/(2-(b+2)*epsilon)
    second=((b+1)*epsilon*(1-epsilon)
            *(-1+(b-1)*epsilon+epsilon**2+(1-(b+1)**2*epsilon**2)*hat_ratio)
            /((1+b*epsilon)*(2-(b+2)*epsilon)*(3-(b+2)*epsilon)))
    return tuple(sp.factor(value) for value in (first,second))


def direct_gamma_ratios(inner_bubbles):
    b=inner_bubbles
    half_dimension=2-epsilon
    beta=lambda first,second:sp.gamma(first)*sp.gamma(second)/sp.gamma(first+second)
    scalar=(sp.gamma((b+1)*epsilon)*sp.gamma(1-epsilon)*sp.gamma(1-(b+1)*epsilon)
            /(sp.gamma(1+b*epsilon)*sp.gamma(2-(b+2)*epsilon)))
    first_power,second_power=sp.Integer(2),1+b*epsilon
    radial=first_power+second_power-half_dimension
    rank_two=sp.gamma(radial)*beta(second_power+2-radial,first_power-radial)
    rank_two/=sp.gamma(first_power)*sp.gamma(second_power)
    second_power+=1
    radial+=1
    rank_four=(sp.gamma(radial-1)*(
        -epsilon*beta(second_power+3-radial,first_power+1-radial)
        -beta(second_power+2-radial,first_power+2-radial))
        +hat_ratio*sp.gamma(radial)*beta(second_power+2-radial,first_power+2-radial))
    rank_four/=sp.gamma(first_power)*sp.gamma(second_power)
    return tuple(sp.factor(sp.simplify(sp.expand_func(value/scalar))) for value in (rank_two,rank_four))


def gaussian_moment_check():
    # Independent finite-dimensional polynomial Wick averages test every
    # barred/hatted output pair, not a chosen external-state contraction.
    x,variance=sp.symbols('feynman_parameter gaussian_variance')
    checks=0
    for hat_directions in (1,3):
        dimension=4+hat_directions
        ell=sp.symbols('ell:'+str(dimension))
        p=[2,-1,1,3]+[3-2*a for a in range(hat_directions)]
        hat_p_squared=sum(p[a]**2 for a in range(4,dimension))
        hat_q_squared=sum((ell[a]+(1-x)*p[a])**2 for a in range(4,dimension))
        def expectation(expression):
            result=0
            for powers,coefficient in sp.Poly(sp.expand(expression),*ell).terms():
                if any(power%2 for power in powers):
                    continue
                result += coefficient*sp.prod(sp.factorial2(power-1)*variance**(power//2)
                                               for power in powers)
            return sp.expand(result)
        for hatted,barred in itertools.product(range(4,dimension),range(4)):
            product=(ell[hatted]-x*p[hatted])*(ell[barred]-x*p[barred])
            assert sp.expand(expectation(product)-x*x*p[hatted]*p[barred])==0
            expected=p[hatted]*p[barred]*(
                (hat_directions*x*x-2*x*(1-x))*variance+x*x*(1-x)**2*hat_p_squared)
            assert sp.expand(expectation(product*hat_q_squared)-expected)==0
            checks+=2
    return {'all_barred_hatted_component_identities':checks,
            'hatted_dimensions_checked':[1,3],
            'dimension_dependence':'The covariance coefficient is n_hat*x^2-2*x*(1-x), with analytic continuation n_hat=-2epsilon.',
            'full_covariance_identity':'hat(p)_M bar(p)_N [(n_hat*x^2-2*x*(1-x))*variance+x^2*(1-x)^2*hat(p)^2]'}


def integrated_kernel():
    bubble=sum(value*epsilon**power for power,value in SOURCE.NESTED.bare(1,2).items())
    nested=sum(value*epsilon**power for power,value in SOURCE.NESTED.bare(2,2).items())
    nested_two,nested_four=tensor_ratios(1)
    outer_two,outer_four=tensor_ratios(0)
    bare=(-epsilon*nested_two+(1-epsilon)*nested_four)*nested/(2*(3-2*epsilon))
    strict=-outer_four*bubble/(6*epsilon)
    restoring=(outer_two-outer_four)*bubble/6
    pieces={'original_bare':bare,'strict_proper_cograph':strict,'finite_bulk_restoring_cograph':restoring,
            'strictly_prepared':bare+strict,'fixed_finite_bulk_normalization':bare+strict+restoring}
    coefficients={}
    for name,expression in pieces.items():
        expanded=sp.series(expression,epsilon,0,1).removeO().expand()
        coefficients[name]={str(power):str(sp.factor(expanded.coeff(epsilon,power)))
                            for power in (-2,-1,0)}
    final=coefficients['fixed_finite_bulk_normalization']
    expected=(1-hat_ratio)*logarithm/36+hat_ratio/24-sp.Rational(1,72)
    assert all(sp.sympify(final[str(power)])==0 for power in (-2,-1))
    assert sp.expand(sp.sympify(final['0'])-expected)==0
    # The wrong deletion of the inner hatted quadratic term destroys this
    # entire continued output. It is retained everywhere in the result.
    wrong=-epsilon*nested_two*nested/(2*(3-2*epsilon))+outer_two*bubble/6
    wrong=sp.series(wrong,epsilon,0,1).removeO().expand()
    assert all(wrong.coeff(epsilon,power)==0 for power in (-2,-1,0))
    return {'full_open_tensor':'original_source_row * slashhat(p) * slashbar(p) / p^2',
            'loop_normalization':'(16*pi^2)^-2',
            'exact_nested_mixed_rank_two_ratio':str(nested_two),
            'exact_nested_mixed_rank_four_ratio':str(nested_four),
            'exact_cograph_mixed_rank_two_ratio':str(outer_two),
            'exact_cograph_mixed_rank_four_ratio':str(outer_four),
            'exact_bare_multiplier_of_nested_scalar_bubble':str(sp.factor((-epsilon*nested_two+(1-epsilon)*nested_four)/(2*(3-2*epsilon)))),
            'exact_strict_multiplier_of_scalar_bubble':str(sp.factor(-outer_four/(6*epsilon))),
            'exact_restoring_multiplier_of_scalar_bubble':str(sp.factor((outer_two-outer_four)/6)),
            'Laurent_coefficients':coefficients,'overall_source_counterterm':'0, after the complete proper subtraction',
            'full_finite_kernel_coefficient':str(expected),
            'incorrect_deletion_of_inner_hatted_numerator_would_give':'0 through finite order; this is not the retained result',
            'scope':'The coefficient multiplies the full mixed hatted/barred open spinor word. Its ordinary output is zero at hat(p)=0, but the full continued kernel is nonzero.'}


def coverage_audit():
    import chiral_two_loop_fermion_edges as FERMION
    import chiral_primitive_sources as PRIMITIVE
    import chiral_triangle_zero_sources as TRIANGLE
    classified={SOURCE.selected_flavour():'existing_mixed_scalar_and_auxiliary_tadpole',
                target_flavour():'new_same_chirality_scalar'}
    classified.update({value:'existing_'+name for name,value in FERMION.target_flavours().items()})
    classified.update({value:'primitive_'+name for name,value in PRIMITIVE.target_flavours().items()})
    classified.update({value:'zero_'+name for name,value in TRIANGLE.targets().items()})
    pools=(('holomorphic_Yukawa',)*3+('antiholomorphic_Yukawa',),
           ('holomorphic_Yukawa','holomorphic_Yukawa','holomorphic_auxiliary','antiholomorphic_auxiliary'))
    rows=[]
    for pool_index,pool in enumerate(pools):
        original=SOURCE.enumerate_pool(('ordinary_source',)+pool,
            (('Pb','M'),)+tuple(SOURCE.ACTION[name] for name in pool),('P','M'))
        assert len(original['topology_and_open_flavour_classes'])==(16 if pool_index==0 else 2)
        for class_index,graph in enumerate(original['topology_and_open_flavour_classes']):
            flavour=SOURCE.canonical_factors(graph['open_flavour_tensor'])
            classification=classified.get(flavour,'remaining_source_or_bulk_vertex')
            if graph['contains_original_scaleless_auxiliary_scalar_subloop']:
                assert classification=='existing_mixed_scalar_and_auxiliary_tadpole'
                classification='existing_exact_auxiliary_scalar_tadpole_zero'
            elif classification=='existing_mixed_scalar_and_auxiliary_tadpole':
                classification='existing_mixed_scalar_edge'
            rows.append({'pool_index':pool_index,'class_index':class_index,
                         'classification_at_this_packet':classification,
                         'labelled_matchings':graph['labelled_matchings'],
                         'open_flavour_tensor':flavour,
                         'canonical_original_graph':graph['canonical_original_graph'],
                         'proper_ultraviolet_candidates':graph['proper_ultraviolet_candidates']})
    remaining=[row for row in rows if row['classification_at_this_packet']=='remaining_source_or_bulk_vertex']
    assert [(row['pool_index'],row['class_index']) for row in remaining]==[(0,index) for index in (0,2,3,8,13,14)]
    assert sum(row['labelled_matchings'] for row in rows)==1504
    assert sum(row['labelled_matchings'] for row in remaining)==576
    return {'classes':rows,'total_topology_classes':18,'total_original_matchings':1504,
            'classes_evaluated_in_this_and_the_specified_preceding_packets':12,
            'remaining_in_this_audit':[(row['pool_index'],row['class_index']) for row in remaining],
            'remaining_original_matchings':576,
            'counting_rule':'The existing mixed scalar flavour has two different original topologies: one 48-contraction mixed Majorana bubble and one 32-contraction auxiliary-scalar tadpole. They count separately. No primitive or same-chirality class is identified with a distinct flavour tensor.',
            'scope':'This coverage snapshot references exactly the preceding scalar/fermion, primitive and closed-triangle packets. Subsequent vertex-family calculations are separate.'}


def certificate():
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    names,species,fields,records=original_matchings()
    check('48_original_labelled_Majorana_graphs',len(records)==48)
    check('only_actual_same_chirality_scalar_proper_subgraph',
          all(len(row['proper_uv_candidates'])==1 for row in records))
    replays=[literal_replay(count,state) for count,state in itertools.product((1,3),(0,1))]
    check('four_complete_original_spinor_row_replays',all(row['all_entries_agree'] for row in replays))
    for inner in (0,1):
        for rank,(actual,expected) in enumerate(zip(direct_gamma_ratios(inner),tensor_ratios(inner))):
            check('unreduced_Gamma_outer_ratio_'+str(inner)+'_'+str(rank),sp.simplify(actual-expected)==0)
    inner=SOURCE.QUADRATIC.open_scalar_coefficients(epsilon)['phi_phi']
    check('full_original_same_chirality_inner_tensor',
          sp.simplify(inner[0]*(1-hat_ratio)+inner[1]*hat_ratio
                      -(-epsilon+(1-epsilon)*hat_ratio)/(2*(3-2*epsilon)))==0)
    gaussian=gaussian_moment_check()
    check('32_independent_Gaussian_component_identities',gaussian['all_barred_hatted_component_identities']==32)
    integrated=integrated_kernel()
    check('complete_forests_have_zero_overall_source_pole',
          all(sp.sympify(integrated['Laurent_coefficients']['fixed_finite_bulk_normalization'][str(power)])==0
              for power in (-2,-1)))
    check('nonzero_full_continued_open_kernel',sp.sympify(integrated['full_finite_kernel_coefficient'])!=0)
    coverage=coverage_audit()
    check('exact_18_class_mapping_without_double_counting',len(coverage['classes'])==18)
    infrared={
        'inner_ell_zero_q_fixed':2-2*epsilon,
        'inner_ell_q_q_fixed':2-2*epsilon,
        'outer_k_zero_after_full_inner_tensor':1-2*epsilon,
        'outer_q_zero_after_full_inner_tensor':1-4*epsilon,
        'strict_or_finite_cograph_k_zero':1-2*epsilon,
        'strict_or_finite_cograph_q_zero':1-2*epsilon,
    }
    for name,power in infrared.items():
        check('infrared_integrable_near_epsilon_zero_'+name,power.subs(epsilon,0)>-1)
    return {'schema':'stage31-original-same-chirality-scalar-source-edge-v1',
            'checks':checks,'check_count':len(checks),'all_checks_passed':True,
            'source':'barphi_i(psi_plus^j+i sqrt(2)barF-antifield^j)',
            'kinematics':'phi^k(0) Psi^ell(p), p^2>0 and all external hatted components retained',
            'couplings':'massless g=0, sum bar_y^{ell a b} y_{i c d} y_{a c d} y_{b j k}',
            'open_flavour_tensor':target_flavour(),'original_matchings':records,
            'literal_full_output_replays':replays,'independent_Gaussian_moments':gaussian,
            'proper_forests':[[],['full_original_holomorphic_holomorphic_scalar_selfenergy']],
            'inner_strict_counterterm':'-sum y_{i c d} y_{a c d} * hat(q)^2/(6 epsilon 16 pi^2)',
            'inner_fixed_finite_restoring_insertion':'+sum y_{i c d} y_{a c d} * bar(q)^2/(6*16*pi^2)',
            'exact_integrated_kernel':integrated,'ordinary_source_class_coverage':coverage,
            'infrared_audit':{'radial_powers':{name:str(value) for name,value in infrared.items()},
                'common_reduced_strip':'0 < Re(epsilon) < 1/2',
                'prescription':'The quadratically divergent inner tensor is first evaluated meromorphically at fixed nonzero q. Its full result and its local strict/finite insertions all vanish quadratically at q=0, before the outer integration. The displayed reduced soft powers are integrable. No absolute convergence of the unsplit quadratically divergent bare double integral near epsilon=0 is asserted.'},
            'scope':'One complete ordinary source graph class at zero scalar-output momentum, with original fields, full open spinor tensor and all its proper strict/finite scalar insertions. No complete physical Q2, Q3 or general external-scalar-momentum kernel is inferred.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--check',action='store_true');args=parser.parse_args()
    result=certificate();encoded=json.dumps(result,indent=2)+'\n';path=Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text()==encoded,'Same-chirality source certificate changed'
    else:
        path.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'check_count':result['check_count'],
                      'original_matchings':48,'full_original_row_replays':4,
                      'independent_Gaussian_component_identities':32,
                      'full_finite_kernel_coefficient':result['exact_integrated_kernel']['full_finite_kernel_coefficient'],
                      'ordinary_classes_in_coverage':18,'remaining_classes_in_this_snapshot':[0,2,3,8,13,14]}),flush=True)


if __name__=='__main__':
    main()
