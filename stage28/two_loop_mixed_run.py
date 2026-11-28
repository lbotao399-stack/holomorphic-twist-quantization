#!/usr/bin/env python3
"""Isolated exact ff barlambda two-loop graph channel.

This reuses the frozen original-field engine.  All ordinary/source
forests remain present.  Source/partner matching for this odd source is
separate from the cubic-field-strength theorem.
"""
from __future__ import annotations

import argparse
from collections import Counter,defaultdict
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path

import two_loop_exact_engine as ENGINE
import two_loop_exact_run as COMMON

HERE = Path(__file__).resolve().parent
EXTERNALS = [('L',0,'C'),('L',1,'D')]
POINT = ((1,0,0,0),(1,0,2,0))


def original_data(dotted):
    assert dotted in (0,1)
    product = ENGINE.EXACT.FV.exact_product
    f = ENGINE.EXACT.FV.f_part
    ef = ENGINE.EXACT.FV.E_f
    fermion = ENGINE.EXACT.FV.spinor_component(2+dotted,'E')
    source = product(product(f('A'),f('B'),'ff').terms,fermion,'ffbarlambda')
    first = product(product(ef('A'),f('B'),'Ef_f').terms,fermion,'Ef_f_barlambda')
    second = product(product(f('A'),ef('B'),'f_Ef').terms,fermion,'f_Ef_barlambda')
    gg,delta = ENGINE.EXACT.EX.exact_vertices()
    return {'E':(ENGINE.B.Vertex('E_ffbarlambda',first.terms+second.terms,0),()),
            'Delta0':(source,(delta,)),
            'pool':[gg,ENGINE.EXACT.FV.three_gluon(),ENGINE.EXACT.ghost_gluon(),ENGINE.four_gluon()],
            'source_dotted_index':dotted,
            'family_signs':{'E':1,'Delta0':-1}}


def items(data,coupling=3):
    for family in ('E','Delta0'):
        source,pinned = data[family]
        for size in range(coupling+1):
            for multiset in itertools.combinations_with_replacement(range(len(data['pool'])),size):
                vertices = list(pinned)+[data['pool'][i] for i in multiset]
                order = sum(vertex.order for vertex in vertices)
                for source_index,term in enumerate(source.terms):
                    if term.order+order != coupling:
                        continue
                    for indices in itertools.product(*(range(len(vertex.terms)) for vertex in vertices)):
                        yield family,multiset,source_index,indices


def canonical_graphs(data,loops=2,coupling=3,externals=EXTERNALS):
    counts = defaultdict(int)
    original = Counter()
    jobs = Counter()
    for family,multiset,source_index,indices in items(data,coupling):
        source,pinned = data[family]
        vertices = list(pinned)+[data['pool'][i] for i in multiset]
        terms = [source.terms[source_index]]+[vertex.terms[i] for vertex,i in zip(vertices,indices)]
        jobs[family] += 1
        for lines,assignment in ENGINE.OLD.contractions(terms,externals,loops):
            state = COMMON.canonical_contraction(multiset,len(pinned),indices,lines,assignment)
            key = (family,multiset,source_index,*state)
            counts[key] += 1
            original[family] += 1
    return sorted(counts.items()),dict(original),dict(jobs)


def terms_for_key(data,key):
    family,multiset,source_index,indices,lines,assignment = key
    source,pinned = data[family]
    vertices = list(pinned)+[data['pool'][i] for i in multiset]
    return [source.terms[source_index]]+[vertex.terms[i] for vertex,i in zip(vertices,indices)]


def zero_reason(data,key):
    lines,assignment = key[-2:]
    if any(a[0] == b[0] for a,b in lines):
        return 'massless_polynomial_self_edge'
    external = dict(assignment)
    for vertex,term in enumerate(terms_for_key(data,key)):
        if any((vertex,slot) in external for slot,label in term.hat_mom):
            return 'explicit_hat_derivative_on_physical_external_field'
    return None


def evaluate_key(engine,data,key,multiplicity,externals=EXTERNALS):
    family,multiset,source_index,indices,lines,assignment = key
    denominator = math.prod(math.factorial(multiset.count(i)) for i in set(multiset))
    weight = Fraction(data['family_signs'][family]*multiplicity,denominator)
    output = {}
    ENGINE.evaluate(engine,terms_for_key(data,key),list(lines),dict(assignment),externals,weight,output)
    return output


def census():
    report = {}
    for dotted in (0,1):
        data = original_data(dotted)
        tasks,original,jobs = canonical_graphs(data)
        zeros = Counter(zero_reason(data,key) for key,count in tasks)
        report[str(dotted)] = {'source_terms':{name:len(data[name][0].terms) for name in ('E','Delta0')},
                              'vertex_term_jobs':jobs,'original_contractions':original,
                              'ordinary_action_representatives':len(tasks),
                              'zero_and_surviving_census':{str(k):v for k,v in zeros.items()},
                              'original_source_parity':'odd','source_first_Delta0_sign':-1}
    return {'scope':'exact graph census only; mixed source/partner matching is independent',
            'source':'f^A f^B barlambda_dot_a^E','output':'original Lambda^C Lambda^D',
            'coupling':'g^3','loops':2,'physical_momentum_degree':3,'cases':report}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--census',action='store_true')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = census()
    text = json.dumps(result,indent=2,sort_keys=True)+'\n'
    path = HERE/'two_loop_mixed_census.json'
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(text)
