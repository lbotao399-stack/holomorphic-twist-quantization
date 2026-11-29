#!/usr/bin/env python3
"""Independent finite-dimensional replay of every open angular word.

Uses literal gamma matrices and explicit sums; no formal Clifford
normal-form reduction from the calculation is used in this replay.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import sympy as sp
import nonabelian_gauge_ward as ORIGINAL


@lru_cache(None)
def matrices(hats):
    cv=ORIGINAL.ORIGINAL.CV
    original_hats=ORIGINAL.ORIGINAL.OPEN.hats(hats)
    one=sp.eye(original_hats[0].rows)
    gamma=tuple(sp.ImmutableMatrix(sp.kronecker_product(g,one)) for g in cv.GAMMA)
    gamma+=tuple(sp.ImmutableMatrix(sp.kronecker_product(cv.G5,g)) for g in original_hats)
    return gamma,sp.ImmutableMatrix(sp.kronecker_product(cv.G5,one))


@lru_cache(None)
def matrix_word(word,assignment,hats):
    gamma,g5=matrices(hats);assignment=dict(assignment)
    value=sp.eye(g5.rows)
    for label in word:value*=g5 if label=='5' else gamma[assignment[label]]
    return sp.ImmutableMatrix(value)


@lru_cache(None)
def contracted_matrix(word,metrics,domains,hats):
    domains=dict(domains)
    labels={x for x in word if x!='5'}|{x for edge in metrics for x in edge}
    parent={x:x for x in labels}
    def find(x):
        while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
        return x
    for a,b in metrics:
        a,b=find(a),find(b)
        if a!=b:parent[b]=a
    groups=defaultdict(set)
    for label in labels:groups[find(label)].add(label)
    gamma,g5=matrices(hats);answer=sp.zeros(g5.rows)
    if any(len({domains[x] for x in group})>1 for group in groups.values()):return sp.ImmutableMatrix(answer)
    components=list(groups.values());choices=[]
    for group in components:
        if 'e' in group:choices.append((0,))
        else:choices.append(range(4) if domains[next(iter(group))]=='bar' else range(4,4+hats))
    for values in product(*choices):
        assignments={x:value for group,value in zip(components,values) for x in group}
        answer+=matrix_word(word,tuple(sorted(assignments.items())),hats)
    return sp.ImmutableMatrix(answer)


def angular_check(hats,records):
    def integrate(term,domains,extra,denominator_power):
        coefficient,word,colour,factors=term
        labels=tuple(label for label,_ in factors)+tuple(extra)
        radial={0:sp.Integer(1),2:sp.Rational(1,4),4:sp.Rational(1,24)}[len(labels)]
        gamma,g5=matrices(hats);direct=sp.zeros(g5.rows)
        for metric in ORIGINAL.pairings(labels):
            direct+=contracted_matrix(word,tuple(sorted(metric)),tuple(sorted(domains.items())),hats)
        formal=ORIGINAL.angular(term,domains,extra,denominator_power)
        expected=sp.zeros(g5.rows)
        for (_,parity),value in formal.items():expected+=value.subs(ORIGINAL.N,hats)*gamma[0]*(g5 if parity else sp.eye(g5.rows))
        direct*=coefficient*radial
        assert direct==expected,(hats,word,domains,factors,extra,direct-expected)
        records.add((hats,word,tuple(sorted(domains.items())),tuple(label for label,_ in factors),tuple(extra)))
        return formal
    return integrate


def shifted(term,edges,alpha,beta):
    c,w,f,momenta=term
    shift=lambda m:(m[0],m[1]+alpha*m[0],m[2]+beta*m[0])
    return (c,w,f,tuple((label,shift(momentum)) for label,momentum in momenta)),[shift(m) for m in edges]


def run():
    checked=set();graph_checks=0;route_checks=0
    for family,vertices in ORIGINAL.FAMILIES.items():
        for row in ORIGINAL.ORIGINAL.cycles(vertices,('c','M','M')):
            baseline=defaultdict(lambda:0);rerouted=defaultdict(lambda:0)
            for term,domains,edges in ORIGINAL.graph_terms(family,row):
                for hats in (1,3):ORIGINAL.local_taylor(term,domains,edges,angular_check(hats,checked))
                for key,value in ORIGINAL.local_taylor(term,domains,edges).items():baseline[key]+=value
                changed,changed_edges=shifted(term,edges,2,-3)
                for key,value in ORIGINAL.local_taylor(changed,domains,changed_edges).items():rerouted[key]+=value
            for key in set(baseline)|set(rerouted):
                assert sp.diff(sp.expand(baseline[key]-rerouted[key]),ORIGINAL.N).subs(ORIGINAL.N,0)==0
                route_checks+=1
            graph_checks+=1
    totals,rows=ORIGINAL.calculate()
    difference,pieces=ORIGINAL.restored_difference(totals)
    ORIGINAL.universal_zero(difference)
    # Original abelian specialization, including both Majorana amputations.
    aa=totals['linear_two_vector'][('q',(('A','B'),('A','A'),('A','B')),1)]
    assert -4*sp.diff(aa,ORIGINAL.N).subs(ORIGINAL.N,0)==-2*sp.I
    # The hatted-vector axial branches are absent in the literal action,
    # including when the Majorana vertex is traversed in reverse.
    for family,vertices in ORIGINAL.FAMILIES.items():
        for row in ORIGINAL.ORIGINAL.cycles(vertices,('c','M','M')):
            for term,domains,edges in ORIGINAL.graph_terms(family,row):
                if family=='nonlinear_vector':
                    assert domains['m']=='hat'
                    assert sum(kind=='V' and label=='B' for kind,label in term[2])>=1
    return {'schema':'stage31-independent-open-nonabelian-checks-v1','all_pass':True,
            'original_graph_checks':graph_checks,'distinct_open_matrix_angular_checks':len(checked),
            'external_matrix_dimensions':[matrices(h)[1].rows for h in (1,3)],
            'routing_finite_coefficient_equalities':route_checks,
            'abelian_amputated_coefficient':'-2i',
            'universal_nonabelian_restored_sum':'0',
            'method':'Exact SymPy integer/rational matrices; original split Clifford words remain open. Symbolic dimension is derived in nonabelian_gauge_ward.py and never fitted to these finite realizations.'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--check',action='store_true');args=p.parse_args()
    report=run();text=json.dumps(report,indent=2,sort_keys=True)+'\n';target=Path(__file__).with_suffix('.json')
    if args.check:assert target.read_text()==text
    else:target.write_text(text)
    print(json.dumps(report))


if __name__=='__main__':main()
