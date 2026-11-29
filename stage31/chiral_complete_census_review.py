#!/usr/bin/env python3
"""Independent graph/flavour census, ordinary sum and complete partner review.

No primary graph, source, census, aggregate or integral module is imported.
Independent pairing enumeration and multigraph bridge tests reconstruct
the original graph counts. The existing independent primitive reviewer
supplies only its separately derived partner Gamma integral.
"""
from __future__ import annotations

import argparse
from collections import Counter,defaultdict
import importlib.util
import itertools
import json
from math import factorial
from pathlib import Path

import sympy as sp

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location('independent_partner_integral',HERE/'chiral_primitive_review.py')
INDEPENDENT=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(INDEPENDENT)
epsilon,hat_ratio=INDEPENDENT.e,INDEPENDENT.h
logarithm=sp.Symbol('L')

ACTION={
    'holomorphic_Yukawa':('P','M','M'),
    'antiholomorphic_Yukawa':('Pb','M','M'),
    'holomorphic_auxiliary':('F','P','P'),
    'antiholomorphic_auxiliary':('Fb','Pb','Pb'),
}
DUAL={'P':'Pb','Pb':'P','F':'Fb','Fb':'F','M':'M'}


def edge_kind(field):
    return 'fermion' if field=='M' else 'auxiliary' if field in ('F','Fb') else 'scalar'


def perfect_matchings(slots,fields):
    if not slots:
        yield ()
        return
    first=slots[0]
    for position in range(1,len(slots)):
        second=slots[position]
        if fields[second]!=DUAL[fields[first]]:
            continue
        remaining=slots[1:position]+slots[position+1:]
        for tail in perfect_matchings(remaining,fields):
            yield ((first,second),)+tail


def connected_without_bridges(vertices,edges):
    # Tarjan's low-link test treats parallel edges by separate edge IDs.
    # This differs from deleting each edge and rerunning connectivity.
    vertices=set(vertices)
    adjacency={vertex:[] for vertex in vertices}
    for index,(first,last) in enumerate(edges):
        adjacency[first].append((last,index));adjacency[last].append((first,index))
    entered={};low={};bridges=[]
    def visit(vertex,parent_edge):
        entered[vertex]=low[vertex]=len(entered)
        for neighbor,index in adjacency[vertex]:
            if index==parent_edge:
                continue
            if neighbor not in entered:
                visit(neighbor,index)
                low[vertex]=min(low[vertex],low[neighbor])
                if low[neighbor]>entered[vertex]:
                    bridges.append(index)
            else:
                low[vertex]=min(low[vertex],entered[neighbor])
    if not vertices:
        return False
    visit(min(vertices),None)
    return len(entered)==len(vertices) and not bridges


def original_records(species,outputs):
    slots=tuple((v,index) for v,row in enumerate(species) for index in range(len(row)))
    fields={slot:species[slot[0]][slot[1]] for slot in slots}
    records=[]
    for external in itertools.permutations(slots,len(outputs)):
        if tuple(fields[slot] for slot in external)!=outputs:
            continue
        remaining=tuple(slot for slot in slots if slot not in external)
        counts=Counter(fields[slot] for slot in remaining)
        if counts['P']!=counts['Pb'] or counts['F']!=counts['Fb'] or counts['M']%2:
            continue
        for lines in perfect_matchings(remaining,fields):
            if connected_without_bridges(range(len(species)),[(a[0],b[0]) for a,b in lines]):
                records.append((external,lines))
    return fields,records


def balanced_action_pools(source_fields,vertex_count,outputs):
    allowed=[]
    for pool in itertools.combinations_with_replacement(ACTION,vertex_count):
        fields=Counter(source_fields)
        for name in pool:fields.update(ACTION[name])
        for output in outputs:fields[output]-=1
        if (min(fields.values())>=0 and fields['P']==fields['Pb']
                and fields['F']==fields['Fb'] and fields['M']%2==0):
            allowed.append(pool)
    return allowed


def canonical_graph(names,fields,external,lines):
    groups=defaultdict(list)
    for vertex,name in enumerate(names):groups[name].append(vertex)
    groups=list(groups.values())
    possibilities=[]
    for permutations in itertools.product(*(itertools.permutations(group) for group in groups)):
        renamed={old:new for group,permutation in zip(groups,permutations)
                 for old,new in zip(group,permutation)}
        edges=tuple(sorted((min(renamed[a[0]],renamed[b[0]]),max(renamed[a[0]],renamed[b[0]]),edge_kind(fields[a]))
                           for a,b in lines))
        outputs=tuple((renamed[slot[0]],fields[slot]) for slot in external)
        possibilities.append((edges,outputs))
    return min(possibilities)


def canonical_flavour(factors,ordered_source_bar_y=False):
    fixed={'i','j','k','ell'}
    dummy=sorted({index for factor in factors for index in factor[1:]}-fixed)
    alternatives=[]
    for permutation in itertools.permutations(dummy):
        renamed={old:'internal'+str(index) for index,old in enumerate(permutation)}
        rows=[]
        for factor in factors:
            indices=tuple(renamed.get(index,index) for index in factor[1:])
            if not (ordered_source_bar_y and factor[0]=='bar_y'):
                indices=tuple(sorted(indices))
            rows.append((factor[0],)+indices)
        alternatives.append(tuple(sorted(rows)))
    return min(alternatives)


def flavour_from_incidence(names,external,lines,partner=False,ordered_source_bar_y=False):
    labels={}
    for index,line in enumerate(lines):
        source=[slot for slot in line if slot[0]==0]
        if source and (not partner or source[0][1]==0):
            label='i' if source[0][1]==0 else 'j'
        else:
            label='edge'+str(index)
        for slot in line:labels[slot]=label
    labels[external[0]]='k';labels[external[1]]='ell'
    factors=[]
    if partner:
        factors.append(('bar_y','j',labels[0,1],labels[0,2]))
    for vertex,name in enumerate(names[1:],1):
        factor='bar_y' if name.startswith('antiholomorphic') else 'y'
        factors.append((factor,)+tuple(labels[vertex,slot] for slot in range(3)))
    return canonical_flavour(factors,ordered_source_bar_y)


def proper_regions(names,species,graph):
    edges=graph[0]
    regions=[]
    for mask in range(1,2**len(edges)-1):
        selected=[edge for index,edge in enumerate(edges) if mask&(1<<index)]
        vertices={v for edge in selected for v in edge[:2]}
        loops=len(selected)-len(vertices)+1
        if loops<=0 or not connected_without_bridges(vertices,[(a,b) for a,b,kind in selected]):
            continue
        degree=4*loops-sum({'fermion':1,'scalar':2,'auxiliary':0}[kind] for a,b,kind in selected)
        boundary={v:Counter(species[v]) for v in vertices}
        for a,b,kind in selected:
            for vertex in (a,b):
                field=next(field for field in boundary[vertex] if boundary[vertex][field]>0 and edge_kind(field)==kind)
                boundary[vertex][field]-=1
        external=sorted(field for counts in boundary.values() for field,count in counts.items() for _ in range(count))
        regions.append({'loops':loops,'degree':degree,'role':'source' if 0 in vertices else 'bulk',
                        'vertices':sorted(names[v] for v in vertices),'external_species':external})
    return regions


def ordinary_expected():
    h,L=hat_ratio,logarithm;zeta=sp.zeta(3)
    fermion=sp.Rational(1,72)+(2*h-h*h)*L/12+11*h*h/72-19*h/72
    expressions={
        0:('mixed_hat_bar',zeta/5-sp.Rational(29,60)+(zeta/5-sp.Rational(3,20))*h,0),
        1:('mixed_hat_bar',zeta/10-sp.Rational(3,40)+(sp.Rational(11,20)-2*zeta/5)*h,0),
        2:('psi_plus',(1-h)**2/12,0),
        3:('mixed_hat_bar',(1+12*zeta+(12*zeta-9)*h)/60,0),
        4:('psi_plus',sp.Rational(1,27)+(11*h-h*h)*L/36+h*h/24-65*h/72,sp.Rational(1,9)),
        5:('psi_plus',fermion,sp.Rational(1,12)),
        6:('psi_plus',fermion,sp.Rational(1,12)),
        7:('mixed_hat_bar',(1-h)*L/36+h/24-sp.Rational(1,72),0),
        8:('psi_plus',(-5+(7-36*zeta)*h+(12*zeta-9)*h*h)/60,0),
        9:('psi_plus',fermion,sp.Rational(1,12)),
        10:('zero',0,0),11:('zero',0,0),
        12:('psi_plus',sp.Rational(1,6)+(zeta-2)*h/5+(11-8*zeta)*h*h/20,0),
        13:('psi_plus',sp.Rational(1,24)+h*L/2+(2*zeta/5-sp.Rational(73,60))*h
                      +(zeta/5-sp.Rational(3,20))*h*h,sp.Rational(1,4)),
        14:('psi_plus',(1-h)**2/12,0),15:('psi_plus',fermion,sp.Rational(1,12)),
    }
    result={('four_Yukawa',index):(output,sp.sympify(value),sp.sympify(counterterm))
            for index,(output,value,counterterm) in expressions.items()}
    result['auxiliary',0]=('psi_plus',sp.Rational(1,4)+(sp.Rational(1,6)-2*zeta)*h,sp.Integer(0))
    result['auxiliary',1]=('zero',sp.Integer(0),sp.Integer(0))
    return result


def ordinary_review(published):
    pools=(('holomorphic_Yukawa',)*3+('antiholomorphic_Yukawa',),
           ('holomorphic_Yukawa','holomorphic_Yukawa','holomorphic_auxiliary','antiholomorphic_auxiliary'))
    assert balanced_action_pools(('Pb','M'),4,('P','M'))==list(pools)
    expected=ordinary_expected();target={(row['pool'],row['class_index']):row for row in published['classes']}
    records=[];all_flavours=[]
    for pool_index,pool in enumerate(pools):
        name='four_Yukawa' if pool_index==0 else 'auxiliary'
        names=('ordinary_source',)+pool
        species=(('Pb','M'),)+tuple(ACTION[item] for item in pool)
        fields,original=original_records(species,('P','M'))
        grouped=defaultdict(list)
        for external,lines in original:
            grouped[canonical_graph(names,fields,external,lines)].append((external,lines))
        ordered=sorted(grouped,key=repr)
        assert len(ordered)==(16 if pool_index==0 else 2)
        assert len(original)==(1440 if pool_index==0 else 64)
        for index,graph in enumerate(ordered):
            reference=target[name,index]
            target_graph=(tuple(tuple(edge) for edge in reference['canonical_original_graph']['edges']),
                          tuple(tuple(output) for output in reference['canonical_original_graph']['external_vertices_and_species']))
            assert graph==target_graph,(name,index)
            flavours={flavour_from_incidence(names,external,lines) for external,lines in grouped[graph]}
            assert len(flavours)==1
            flavour=next(iter(flavours));all_flavours.append(flavour)
            assert flavour==tuple(tuple(factor) for factor in reference['open_flavour_tensor'])
            assert len(grouped[graph])==reference['labelled_original_contractions']
            regions=proper_regions(names,species,graph)
            actual_uv=sorted((row['loops'],row['degree'],row['role'],tuple(row['vertices']),tuple(row['external_species']))
                             for row in regions if row['degree']>=0)
            target_uv=sorted((row['loops'],row['superficial_degree'],row['role'],tuple(row['original_vertices']),tuple(row['external_species']))
                             for row in reference['proper_ultraviolet_candidates'])
            assert actual_uv==target_uv
            output,value,counterterm=expected[name,index]
            assert reference['full_output_tensor']==output
            assert sp.expand(sp.sympify(reference['complete_finite_coefficient'])-value)==0
            assert sp.sympify(reference['overall_strict_source_counterterm_residue'])==counterterm
            records.append({'pool':name,'class_index':index,'independent_original_contractions':len(grouped[graph]),
                            'independent_flavour_tensor':flavour,'independent_proper_loop_regions':regions,
                            'full_output_tensor':output,'finite_coefficient':str(sp.expand(value)),
                            'overall_counterterm_residue':str(counterterm),
                            'original_census_and_published_row_agree':True})
    assert len(records)==18 and len(set(all_flavours))==17
    scalar=sp.expand(sum(value for output,value,ct in expected.values() if output=='psi_plus'))
    mixed=sp.expand(sum(value for output,value,ct in expected.values() if output=='mixed_hat_bar'))
    counterterm=sum(ct for output,value,ct in expected.values())
    summary=published['one_chiral_multiplet_specialization']
    assert scalar==sp.expand(sp.sympify(summary['psi_plus_coefficient']))
    assert mixed==sp.expand(sp.sympify(summary['mixed_hat_bar_coefficient']))
    assert counterterm==sp.sympify(summary['overall_strict_source_counterterm_residue'])==sp.Rational(25,36)
    assert scalar.subs(hat_ratio,0)==sp.Rational(137,216)
    return {'all_eighteen_original_classes':records,'independent_original_contractions':1504,
            'all_original_action_pools_considered':35,'only_species_balanced_action_pools':pools,
            'independent_distinct_flavour_tensors':17,
            'one_multiplet_scalar_coefficient':str(scalar),'one_multiplet_mixed_coefficient':str(mixed),
            'one_multiplet_overall_strict_counterterm_residue':str(counterterm),
            'scalar_logarithm_coefficients':{'hat_p_squared_over_p_squared':'53/36',
                                            'squared_hat_p_squared_over_p_squared':'-13/36'},
            'normalization':'The original labelled-contraction sums are already included in each family coefficient. Multiplicities are not multiplied into them a second time.'}


def partner_review(published):
    names=('original_three_antiscalar_partner',)+('holomorphic_Yukawa',)*3
    assert balanced_action_pools(('Pb','Pb','Pb'),3,('M','M'))==[('holomorphic_Yukawa',)*3]
    assert balanced_action_pools(('Pb','Pb','Pb'),3,('P','F'))==[
        ('holomorphic_Yukawa','holomorphic_Yukawa','holomorphic_auxiliary')]
    species=(('Pb','Pb','Pb'),)+tuple(ACTION[item] for item in names[1:])
    fields,original=original_records(species,('M','M'))
    assert len(original)==288
    canonical=Counter();raw=Counter();positions=Counter();flavours_by_position=defaultdict(set)
    for external,lines in original:
        graph=canonical_graph(names,fields,external,lines)
        flavour=flavour_from_incidence(names,external,lines,True)
        raw_flavour=flavour_from_incidence(names,external,lines,True,True)
        canonical[flavour]+=1;raw[graph,raw_flavour]+=1
        first,last=external[0][0],external[1][0]
        assert first!=last
        middle=next(vertex for vertex in (1,2,3) if vertex not in (first,last))
        spectator=next(b[0] if a==(0,0) else a[0] for a,b in lines if (0,0) in (a,b))
        position=('spectator_at_middle' if spectator==middle else
                  'spectator_at_zero_momentum_endpoint' if spectator==first else
                  'spectator_at_p_momentum_endpoint')
        positions[position]+=1;flavours_by_position[position].add(flavour)
        # The complete proper cyclic edge census has three convergent
        # cycles, rather than an assumed absence of proper subgraphs.
        regions=proper_regions(names,species,graph)
        assert sorted(region['degree'] for region in regions)==[-2,-1,-1]
    assert len(canonical)==3 and set(canonical.values())=={96}
    assert len(raw)==6 and set(raw.values())=={48}
    assert set(positions.values())=={96}
    grouped={}
    for position,count in positions.items():
        assert len(flavours_by_position[position])==1
        flavour=next(iter(flavours_by_position[position]))
        target=tuple(tuple(factor) for factor in published['canonical_flavour_classes'][position])
        assert flavour==target
        assert len(published['literal_matchings'][position])==96
        assert sum(row['labelled_matchings'] for row in published['complete_raw_original_classes'][position])==96
        grouped[position]={'independent_original_contractions':count,'independent_flavour_tensor':flavour,
                           'proper_cyclic_subgraph_degrees':[-2,-1,-1]}
    # Independent species balance leaves exactly one possible phi,F pool.
    # Its complete matching enumeration contains no irreducible graph.
    phi_F_pools=[]
    for pool in itertools.combinations_with_replacement(ACTION,3):
        names_pf=('original_three_antiscalar_partner',)+pool
        species_pf=(('Pb','Pb','Pb'),)+tuple(ACTION[item] for item in pool)
        _,rows=original_records(species_pf,('P','F'))
        assert not rows
        phi_F_pools.append({'original_vertices':pool,'one_particle_irreducible_graphs':0})
    normalization=sp.Rational(96,factorial(3))*(-sp.Rational(1,2))*sp.Rational(1,2)**3*(-sp.I)**2
    assert normalization==1
    products,laurent=INDEPENDENT.partner_calculation()
    assert sp.expand(laurent[0]-sp.Rational(1,4)+hat_ratio/2)==0
    reference={tuple((sp.sympify(c),sp.sympify(p)) for c,p in row['Gamma_1_plus_multiple_epsilon_powers']):
               sp.sympify(row['rational_coefficient']) for row in published['common_all_epsilon_Gamma_products']}
    assert set(products)==set(reference)
    assert all(sp.cancel(products[sig]-reference[sig])==0 for sig in products)
    # Output exchange fixes the middle class and exchanges the endpoints.
    swapped={}
    for position,record in grouped.items():
        factors=tuple((factor[0],)+tuple({'k':'ell','ell':'k'}.get(index,index) for index in factor[1:])
                      for factor in record['independent_flavour_tensor'])
        swapped[position]=canonical_flavour(factors)
    assert swapped['spectator_at_middle']==grouped['spectator_at_middle']['independent_flavour_tensor']
    assert swapped['spectator_at_zero_momentum_endpoint']==grouped['spectator_at_p_momentum_endpoint']['independent_flavour_tensor']
    assert swapped['spectator_at_p_momentum_endpoint']==grouped['spectator_at_zero_momentum_endpoint']['independent_flavour_tensor']
    return {'independent_original_contractions':288,'raw_ordered_source_classes':6,
            'raw_contractions_per_class':48,'canonical_symmetric_flavour_classes':3,
            'spectator_positions':grouped,'all_phi_F_vertex_pools_checked':phi_F_pools,
            'original_canonical_chain_normalization_after_factoring_i_sqrt2':str(normalization),
            'normalization_factors':'96 * (1/3!) * (-1/2 source) * (1/2)^3 Yukawa * (-i)^2 fermion propagators = 1',
            'all_epsilon_partner_Gamma_quotients_match':True,
            'full_finite_partner_kernel':str(laurent[0]),
            'full_open_partner_tensor':'i sqrt(2) [C_d (1+gamma5)/2]_{alpha beta}',
            'one_multiplet_vertex_coefficient_after_i_sqrt2':str(3*laurent[0]),
            'Majorana_density_factor':'1/2 of the complete vertex coefficient',
            'proper_counterterms':'Zero: each actual proper cyclic subgraph has negative superficial degree.',
            'overall_counterterm':'Zero: the independently integrated full Gamma expression has no Laurent pole.',
            'literal_Wick_limit':'The separate original-source packet supplies the complete spinor-entry Wick replay. This review independently reconstructs its graph/slot multiplicities, flavour incidence, original scalar normalization and full Gamma kernel.'}


def certificate():
    ordinary=json.loads((HERE/'chiral_ordinary_complete.json').read_text())
    partner=json.loads((HERE/'chiral_partner_sources.json').read_text())
    ordinary_result=ordinary_review(ordinary)
    print('PASS independent18-class ordinary graph/flavour aggregate',flush=True)
    partner_result=partner_review(partner)
    print('PASS independent288-contraction complete actual partner',flush=True)
    return {'schema':'stage31-independent-complete-ordinary-and-partner-census-review-v1',
            'all_checks_passed':True,'ordinary_aggregate':ordinary_result,'complete_actual_partner':partner_result,
            'independence':'No primary graph, source, census or aggregate module is imported. Pairings are enumerated from the original field species; a multigraph low-link algorithm tests one-particle irreducibility; flavours are reconstructed from edge incidence and source slots. The original proper edge subsets are enumerated independently. Only the separately derived primitive-review partner Gamma integral is reused.',
            'program_variables':{'h':'hat(p)^2/p^2','L':'log(p^2/mu^2)'},
            'scope':'Complete ordinary eighteen-class census and its stated finite aggregate, plus complete actual cubic-antiscalar partner into two Majorana outputs, all at zero scalar/first-fermion momentum. Full physical Q2/Q3 and general momenta are not inferred.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--check',action='store_true');args=parser.parse_args()
    result=certificate();encoded=json.dumps(result,indent=2)+'\n';path=Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text()==encoded,'Independent complete-census review changed'
    else:
        path.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'ordinary_topology_classes':18,'ordinary_original_contractions':1504,
                      'partner_canonical_flavour_classes':3,'partner_original_contractions':288,
                      'scalar_sum':result['ordinary_aggregate']['one_multiplet_scalar_coefficient'],
                      'mixed_sum':result['ordinary_aggregate']['one_multiplet_mixed_coefficient'],
                      'overall_source_counterterm_residue':'25/36'}),flush=True)


if __name__=='__main__':
    main()
