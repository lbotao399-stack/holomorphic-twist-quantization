#!/usr/bin/env python3
"""Exact original-source factor symmetry and local chirality checks.

Only the two even f factors are exchanged.  The original barlambda,
both ordered external Majorana fields, and every ordinary or pinned
vertex remain labelled.  No field equation or colour identity is used.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

import two_loop_mixed_run as RUN
import two_loop_exact_canonical_review as REVIEW

HERE = Path(__file__).resolve().parent
PERMUTATIONS = ((0,1),(1,0))


def source_permutation(data,family,source_index,permutation):
    source = data[family][0]
    names = source.terms[source_index].name.split('*')
    assert len(names) == 3 and names[2].startswith('L')
    target_names = [names[permutation.index(i)] for i in range(2)]+names[2:]
    lookup = {tuple(term.name.split('*')):i for i,term in enumerate(source.terms)}
    lengths = [1 if name.endswith('_lin') else 2 for name in names[:2]]+[1]
    target_lengths = [lengths[permutation.index(i)] for i in range(2)]+[1]
    slots = {}
    for old,new in enumerate(permutation+(2,)):
        for position in range(lengths[old]):
            slots[sum(lengths[:old])+position] = sum(target_lengths[:new])+position
    return lookup[tuple(target_names)],slots


def permute_source_key(data,key,permutation):
    family,multiset,source_index,indices,lines,assignment = key
    target,slots = source_permutation(data,family,source_index,permutation)
    def mapped(slot):
        vertex,position = slot
        return (0,slots[position]) if vertex == 0 else slot
    state = RUN.COMMON.canonical_contraction(
        multiset,len(data[family][1]),indices,
        [tuple(sorted((mapped(a),mapped(b)))) for a,b in lines],
        {mapped(slot):external for slot,external in assignment})
    return family,multiset,target,*state


def source_orbit_groups(data,tasks):
    counts = dict(tasks)
    zeros,surviving = [],{}
    for key,count in tasks:
        reason = RUN.zero_reason(data,key)
        if reason:
            zeros.append((key,count,reason))
        else:
            surviving[key] = count
    groups = []
    while surviving:
        first = min(surviving)
        orbit = {permute_source_key(data,first,p) for p in PERMUTATIONS}
        representative = min(orbit)
        maps = {}
        for permutation in PERMUTATIONS:
            maps.setdefault(permute_source_key(data,representative,permutation),permutation)
        assert set(maps) == orbit and all(member in surviving for member in orbit)
        members = [(key,counts[key],maps[key]) for key in sorted(orbit)]
        groups.append((representative,counts[representative],members))
        for member in orbit:
            del surviving[member]
    return groups,zeros


def transport_result(result,permutation,weight=Fraction(1)):
    return REVIEW.transport_result(result,permutation+(2,),weight)


def review():
    checks = {}
    def check(name,condition):
        checks[name] = bool(condition)
        assert condition,name
    reports = {}
    chi = (1,1,-1,-1)
    for dotted in (0,1):
        data = RUN.original_data(dotted)
        tasks,original,jobs = RUN.canonical_graphs(data)
        for family in ('E','Delta0'):
            source = data[family][0]
            for source_index,old in enumerate(source.terms):
                for permutation in PERMUTATIONS:
                    target,slots = source_permutation(data,family,source_index,permutation)
                    new = source.terms[target]
                    old_axes = [('field',i) for i,s in enumerate(old.slots) if s.axis()]
                    old_axes += [('momentum',i) for i in old.mom_slots]
                    new_axes = [('field',i) for i,s in enumerate(new.slots) if s.axis()]
                    new_axes += [('momentum',i) for i in new.mom_slots]
                    mapped_axes = [(kind,slots[i]) for kind,i in old_axes]
                    order = tuple(mapped_axes.index(axis) for axis in new_axes)
                    prefix = f'dot{dotted}_{family}_{source_index}_{permutation}'
                    check(prefix+'_full_original_tensor',
                          (np.transpose(old.tensor,order)+(-new.tensor)).is_zero)
                    check(prefix+'_species',all(
                        (s.f,s.hat) == (new.slots[slots[i]].f,new.slots[slots[i]].hat)
                        for i,s in enumerate(old.slots)))
                    labels = {s.col:new.slots[slots[i]].col for i,s in enumerate(old.slots)}
                    labels.update({'A':('A','B')[permutation[0]],
                                   'B':('A','B')[permutation[1]],'E':'E'})
                    check(prefix+'_unreduced_colours',
                          sorted(tuple(labels.get(x,x) for x in colour) for colour in old.colour)
                          == sorted(new.colour))
                    hats = {s.label:new.slots[slots[i]].label for i,s in enumerate(old.slots) if s.hat}
                    for slot,label in old.hat_mom:
                        hats[label] = next(new_label for new_slot,new_label in new.hat_mom
                                           if new_slot == slots[slot])
                    words = [(a if a == 'c' else slots[a],b if b == 'c' else slots[b],
                              [hats[label] for label in word]) for a,b,word in old.bilinears]
                    check(prefix+'_open_Clifford_words',words == new.bilinears)

        degree_counts = Counter()
        for number,(key,count) in enumerate(tasks):
            family,multiset,source_index,indices,lines,assignment = key
            state = indices,lines,assignment
            orbit = REVIEW.independent_action_orbit(multiset,len(data[family][1]),state)
            check(f'dot{dotted}_ordinary_minimum_{number}',min(orbit) == state)
            check(f'dot{dotted}_ordinary_multiplicity_{number}',len(orbit) == count)
            terms = RUN.terms_for_key(data,key)
            momenta,loops = RUN.ENGINE.OLD.route(terms,list(lines),dict(assignment),2)
            momenta,classes,kind = RUN.ENGINE.OLD.theta_basis(list(lines),momenta,2,loops)
            for scheme,substitution,inner in RUN.ENGINE.OLD.scheme_maps(kind):
                if inner is None:
                    continue
                inner_lines = {i for i in range(len(lines)) if classes[i] in inner}
                degree = sum(bool(substitution(*momenta[vertex,slot][:2])[0])
                             for vertex,term in enumerate(terms)
                             for slot in term.mom_slots)
                degree += sum(bool(substitution(*momenta[vertex,slot][:2])[0])
                              for vertex,term in enumerate(terms)
                              for slot,label in term.hat_mom)
                degree += sum(bool(substitution(*momenta[left][:2])[0])
                              for left,right in lines if terms[left[0]].slots[left[1]].f == 'L')
                degree_counts[4+degree-2*len(inner_lines)] += 1
        check(f'dot{dotted}_all_inner_Taylor_degrees_at_most_four',max(degree_counts) <= 4)
        groups,zeros = source_orbit_groups(data,tasks)
        check(f'dot{dotted}_complete_partition',
              len(zeros)+sum(len(members) for key,count,members in groups) == len(tasks))
        check(f'dot{dotted}_all_original_Wick_multiplicities',
              sum(count for key,count,reason in zeros)+
              sum(count for key,n,members in groups for member,count,permutation in members)
              == sum(original.values()))
        check(f'dot{dotted}_equal_orbit_multiplicities',
              all(all(member_count == count for member,member_count,p in members)
                  for key,count,members in groups))
        check(f'dot{dotted}_all_source_orbits_have_two_members',
              all(len(members) == 2 for key,count,members in groups))
        reports[str(dotted)] = {
            'original_Wick_contractions':original,'ordinary_action_representatives':len(tasks),
            'source_orbits':dict(Counter(key[0] for key,count,members in groups)),
            'exact_zero_representatives':dict(Counter(reason for key,count,reason in zeros)),
            'inner_Taylor_degree_census':dict(sorted(degree_counts.items()))}

        # The checks below retain every original tensor entry.  They prove
        # local algebraic constraints; the evaluation driver never deletes
        # an output block on the strength of this certificate.
        original_terms = list(data['E'][0].terms)+list(data['Delta0'][0].terms)
        original_terms += list(data['Delta0'][1][0].terms)+list(data['pool'][0].terms)
        for number,term in enumerate(original_terms):
            axis = {slot:i for i,slot in enumerate(j for j,s in enumerate(term.slots) if s.axis())}
            values = term.tensor.objects()
            nonzero = [index for index in np.ndindex(values.shape) if values[index]]
            for bilinear,(left,right,word) in enumerate(term.bilinears):
                expected = -((-1)**len(word))
                if left == 'c' or right == 'c':
                    slot = right if left == 'c' else left
                    condition = all(chi[index[axis[slot]]] == expected for index in nonzero)
                    kind = 'constant_endpoint'
                else:
                    condition = all(chi[index[axis[left]]]*chi[index[axis[right]]] == expected
                                    for index in nonzero)
                    kind = 'bilinear'
                check(f'dot{dotted}_local_{kind}_{number}_{bilinear}',condition)
    for name,tensor,hat_length in (
        ('barred',RUN.ENGINE.EXACT.EX.Model.GCI,0),
        ('hatted',RUN.ENGINE.EXACT.EX.Model.G5CI,1)):
        values = tensor.objects()
        check(f'full_{name}_propagator_chirality',all(
            not values[index] or chi[index[-2]]*chi[index[-1]] == -((-1)**hat_length)
            for index in np.ndindex(values.shape)))
    check('source_first_Delta0_has_negative_sign',
          all(RUN.original_data(dot)['family_signs']['Delta0'] == -1 for dot in (0,1)))
    return {
        'scope':'full original local tensor identities and exact graph orbit census; no amplitude input',
        'all_checks':True,'number_checks':len(checks),'checks':checks,'cases':reports,
        'chirality_scope':'local matrix identities only; multiple open hat-spinor chains require their complete cross-chain contraction and do not imply all odd chains vanish',
        'fixed_original_source_factor':'barlambda_dot_a^E',
        'free_source_colour_transport':'A <-> B only; C,D,E fixed',
        'permutation_sign':1,
        'external_momenta':RUN.POINT}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = review()
    text = json.dumps(result,indent=2,sort_keys=True)+'\n'
    path = HERE/'two_loop_mixed_canonical.json'
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(f"Mixed source canonical/chirality identities: {result['number_checks']} exact checks passed")
    print(json.dumps(result['cases'],sort_keys=True))
