#!/usr/bin/env python3
"""Exact leading-order exclusion of cross-chain rank-three hat tensors.

This does not set an odd open Clifford word to zero.  It checks every
original canonical topology and every fermion-propagator hat branch.
The only branches that can support two rank-three blades contain the
literal adjacent source/propagator pair hat-slash(k) hat-slash(k).
Its complete Clifford product is scalar before a Taylor or pole operation.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import itertools
import json
from pathlib import Path

import two_loop_mixed_run as RUN

HERE = Path(__file__).resolve().parent


def chains(terms,lines,assignment,hatted_lines):
    edges = []
    adjacent = defaultdict(list)
    constants = set()
    external = {('s',v,s) for (v,s),e in assignment if terms[v].slots[s].f == 'L'}
    nodes = {}
    def add(left,right,word):
        index = len(edges)
        edges.append((left,right,tuple(word)))
        adjacent[left].append(index)
        adjacent[right].append(index)
    for vertex,term in enumerate(terms):
        for bi,(left,right,word) in enumerate(term.bilinears):
            a = ('c',vertex,bi,0) if left == 'c' else ('s',vertex,left)
            b = ('c',vertex,bi,1) if right == 'c' else ('s',vertex,right)
            if left == 'c':
                constants.add(a)
            if right == 'c':
                constants.add(b)
            labels = []
            for position,label in enumerate(word):
                token = ('W',vertex,bi,position)
                labels.append(token)
                nodes[token] = ('vertex',vertex,label)
            add(a,b,labels)
    for line,(left,right) in enumerate(lines):
        if terms[left[0]].slots[left[1]].f != 'L':
            continue
        word = []
        if line in hatted_lines:
            token = ('K',line)
            word.append(token)
            nodes[token] = ('propagator',line)
        add(('s',*left),('s',*right),word)
    endpoints = constants|external
    used = set()
    result = []
    def walk(start,closed):
        current = start
        word = []
        while True:
            unused = [edge for edge in adjacent[current] if edge not in used]
            if not unused:
                break
            edge = unused[0]
            used.add(edge)
            a,b,letters = edges[edge]
            if a == current:
                word.extend(letters)
                current = b
            else:
                word.extend(reversed(letters))
                current = a
            if (closed and current == start) or (not closed and current in endpoints):
                break
        return {'endpoints':(start,current),'closed':closed,'word':tuple(word)}
    for endpoint in sorted(endpoints,key=str):
        if any(edge not in used for edge in adjacent[endpoint]):
            result.append(walk(endpoint,False))
    for node in sorted(adjacent,key=str):
        if any(edge not in used for edge in adjacent[node]):
            result.append(walk(node,True))
    assert len(used) == len(edges)
    return result,nodes,constants,external


def certificate():
    checks = {}
    reports = {}
    witnesses = []
    def check(name,condition):
        checks[name] = bool(condition)
        assert condition,name
    for dotted in (0,1):
        data = RUN.original_data(dotted)
        tasks,original,jobs = RUN.canonical_graphs(data)
        skipped = Counter()
        total_letters = Counter()
        word_lengths = Counter()
        candidates = Counter()
        counts = Counter()
        for graph,(key,multiplicity) in enumerate(tasks):
            reason = RUN.zero_reason(data,key)
            if reason:
                skipped[reason] += 1
                continue
            family,multiset,source_index,indices,lines,assignment = key
            terms = RUN.terms_for_key(data,key)
            momenta,loops = RUN.ENGINE.OLD.route(terms,list(lines),dict(assignment),2)
            momenta,classes,kind = RUN.ENGINE.OLD.theta_basis(list(lines),momenta,2,loops)
            fermion_lines = [i for i,(a,b) in enumerate(lines) if terms[a[0]].slots[a[1]].f == 'L']
            possible_hat = [i for i in fermion_lines if any(momenta[lines[i][0]][:2])]
            for bits in itertools.product((0,1),repeat=len(possible_hat)):
                hatted = {i for i,bit in zip(possible_hat,bits) if bit}
                paths,nodes,constants,external = chains(terms,lines,assignment,hatted)
                label = f'dot{dotted}_graph{graph}_branch'+''.join(map(str,bits))
                opened = [path for path in paths if not path['closed']]
                check(label+'_exactly_two_open_chains',
                      len(constants) == len(external) == len(opened) == 2)
                letters = sum(len(path['word']) for path in paths)
                check(label+'_at_most_six_Clifford_letters',letters <= 6)
                total_letters[(family,letters)] += 1
                lengths = tuple(sorted(len(path['word']) for path in opened))
                word_lengths[(family,lengths)] += 1
                counts['all_propagator_branches'] += 1
                if any(length < 3 for length in lengths):
                    counts['insufficient_open_rank'] += 1
                    continue
                # No closed-chain letter or additional matrix contraction
                # is available here: both open words have exactly rank3.
                check(label+'_only_possible_higher_rank_is_three_by_three',
                      lengths == (3,3) and letters == 6)
                check(label+'_linear_Ef_and_three_gg',
                      family == 'E' and multiset == (0,0,0) and terms[0].order == 0)
                check(label+'_all_three_fermion_propagators_hatted',
                      len(fermion_lines) == 3 and hatted == set(fermion_lines))
                check(label+'_exactly_two_hat_gg_vertices',
                      sum(term.name == 'gg_hat' for term in terms[1:]) == 2)
                check(label+'_unique_source_hat_derivative',len(terms[0].hat_mom) == 1)
                source_slot,source_label = terms[0].hat_mom[0]
                source_node = next(token for token,description in nodes.items()
                                   if description == ('vertex',0,source_label))
                adjacent_line = next(i for i,(a,b) in enumerate(lines)
                                     if (0,source_slot) in (a,b))
                propagator_node = ('K',adjacent_line)
                path = next(path for path in opened if source_node in path['word'])
                check(label+'_source_and_propagator_gammas_are_adjacent',
                      propagator_node in path['word'] and
                      abs(path['word'].index(source_node)-path['word'].index(propagator_node)) == 1)
                source_momentum = momenta[(0,source_slot)][:2]
                propagator_momentum = momenta[lines[adjacent_line][0]][:2]
                check(label+'_identical_momentum_up_to_orientation',
                      source_momentum == propagator_momentum or
                      source_momentum == tuple(-x for x in propagator_momentum))
                # The rank-three blade is the exterior product of the
                # displayed vectors.  Its first two vectors are equal up
                # to sign, so it is exactly zero.  The complete product of
                # those two slashes is their scalar Clifford contraction.
                check(label+'_rank_three_exterior_coefficient_zero',
                      source_momentum[0]*propagator_momentum[1]
                      -source_momentum[1]*propagator_momentum[0] == 0)
                candidates[(family,source_index,indices)] += 1
                counts['rank_three_by_three_candidates_exactly_zero'] += 1
                if len(witnesses) < 2 and dotted == 0:
                    witnesses.append({'key':key,'hatted_fermion_lines':sorted(hatted),
                        'open_words':[path['word'] for path in opened],
                        'source_hat_momentum':[str(x) for x in source_momentum],
                        'adjacent_propagator_hat_momentum':[str(x) for x in propagator_momentum],
                        'identity':'hat_slash(k) hat_slash(k) = -hat(k)^2 times the identity',
                        'rank_three_by_three_coefficient':'0'})
        reports[str(dotted)] = {
            'counts':dict(counts),'proved_zero_graphs':dict(skipped),
            'total_Clifford_letter_census':[
                {'family':family,'letters':letters,'branches':count}
                for (family,letters),count in sorted(total_letters.items())],
            'open_word_length_census':[
                {'family':family,'lengths':lengths,'branches':count}
                for (family,lengths),count in sorted(word_lengths.items())],
            'rank_three_candidates':[
                {'family':family,'source_term':source,'action_terms':indices,'branches':count}
                for (family,source,indices),count in sorted(candidates.items())]}
    # Formal anti-transpose identity for one common commuting hat spinor:
    # (C Gamma^[r])^T = (-1)^(r(r+1)/2) C Gamma^[r].
    check('rank_one_constant_spinor_bilinear_antisymmetric',(-1)**(1*2//2) == -1)
    check('rank_two_constant_spinor_bilinear_antisymmetric',(-1)**(2*3//2) == -1)
    check('rank_three_is_NOT_assumed_antisymmetric',(-1)**(3*4//2) == 1)
    return {'scope':'leading g^3, two-loop ff barlambda -> Lambda Lambda; exact original bare numerator identity, hence stable under linear Taylor and forest operations',
            'all_checks':True,'number_checks':len(checks),'checks':checks,'cases':reports,
            'witnesses':witnesses,
            'general_warning':'normalized trace on each open chain is not a general constant-spinor identity; rank-three cross-chain tensors are retained until the explicit zero above is proved',
            'full_cross_chain_rank_three_sector':'identically zero before all integrations and pole selections',
            'physical_state_assumption':'the same commuting hat spinor with symmetric charge conjugation as in Stage25; no further rank-three normalization is imposed',
            'original_four_component_outputs':'all 16 retained for each source dotted index'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = certificate()
    text = json.dumps(result,indent=2,sort_keys=True)+'\n'
    path = HERE/'two_loop_mixed_hat_certificate.json'
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(f"Mixed complete cross-chain hat certificate: {result['number_checks']} exact checks passed")
    print(json.dumps({dot:value['counts'] for dot,value in result['cases'].items()},sort_keys=True))
