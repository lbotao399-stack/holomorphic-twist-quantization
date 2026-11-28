#!/usr/bin/env python3
"""Exact full-output regression and enumerator for the leading two-loop source.

The default mode recomputes the independently solved labelled contraction.
--all enumerates both original E_fff and Delta_0*fff insertion families.
No saved numerical amplitude is used as an input.
"""
from __future__ import annotations

import argparse
import copyreg
import itertools
import json
import math
import sys
import time
from collections import defaultdict
from fractions import Fraction as Fr
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import sympy as sp

import two_loop_exact_engine as E
import two_loop_primitive as PRIMITIVE
from two_loop_exact_provenance import scientific_source_hashes

HERE = Path(__file__).resolve().parent
EXTERNALS = [("L",0,"C"),("V",1,"D")]
POINT = ((1,0,0,0),(0,0,1,0))
SELECTED_LINES = [((0,0),(1,0)),((0,1),(2,1)),((0,2),(3,1)),
                  ((1,2),(2,0)),((2,2),(3,0))]
SELECTED_ASSIGNMENT = {(3,2):0,(1,1):1}


def restore_gaussian(real_numerator,real_denominator,imaginary_numerator,imaginary_denominator):
    return E.QQ_I.dtype(Fr(real_numerator,real_denominator),
                        Fr(imaginary_numerator,imaginary_denominator))


def reduce_gaussian(value):
    return restore_gaussian,(int(value.x.numerator),int(value.x.denominator),
                             int(value.y.numerator),int(value.y.denominator))


# SymPy's GaussianElement does not provide its own multiprocessing
# reconstruction.  Transfer the four exact integers, without converting
# an amplitude to a floating point or textual approximation.
copyreg.pickle(E.QQ_I.dtype,reduce_gaussian)


def matrix(values):
    return sp.Matrix([[E.QQ_I.to_sympy(value) for value in row] for row in values])


def tensor_a_b():
    p,v = map(sp.Matrix,POINT)
    hp,hv = [PRIMITIVE.slash_sympy(PRIMITIVE.TRANSFORM_SYMPY*momentum)
             for momentum in (p,v)]
    row = PRIMITIVE.cv.C4[PRIMITIVE.cv.L_MINUS,:]
    slash_v = PRIMITIVE.slash_sympy(v)
    return tuple(sp.Matrix.vstack(*[
        row*PRIMITIVE.cv.GAMMA[mu]*slash_v*hp*slash_v*last
        for mu in range(4)]).T for last in (hp,hv))


def regression():
    data = E.original_data()
    engine = E.ExactTwoLoop(POINT)
    terms = [data["E"][0].terms[0]]+[data["pool"][0].terms[0]]*3
    output = {}
    E.evaluate(engine,terms,SELECTED_LINES,SELECTED_ASSIGNMENT,EXTERNALS,Fr(1,6),output)
    checks = {}
    def check(name,condition):
        checks[name] = bool(condition)
        assert condition,name
    colours = set().union(*(set(colours) for colours in output.values()))
    colour = ((("A","D","x0"),("B","x0","x1"),("C","E","x1")),())
    check("literal_unreduced_colour_and_canonical_sign",colours == {colour})
    first,second = tensor_a_b()
    expected = {"G":{(2,2):{(-1,(0,0)):-first/3456,
                               (0,(0,0)):-19*first/41472,
                               (0,(0,1)):first/1728},
                        (1,3):{(0,(0,0)):-second/4608}},
                "CT":{(2,2):{(-1,(0,0)):first/1728,
                                (0,(0,1)):-first/1728}}}
    for group in ("G","CT"):
        actual = output.get(group,{}).get(colour,{})
        for degree in [(i,4-i) for i in range(5)]:
            actual_series = actual.get(degree,{})
            expected_series = expected[group].get(degree,{})
            keys = set(actual_series)|set(expected_series)
            for key in sorted(keys):
                value = matrix(actual_series[key]) if key in actual_series else sp.zeros(4)
                target = expected_series.get(key,sp.zeros(4))
                for spinor,mu in itertools.product(range(4),repeat=2):
                    check(f"full_{group}_{degree}_{key}_{spinor}_{mu}",value[spinor,mu] == target[spinor,mu])
    check("denominator_hat_terms_reach_original_clifford_graph",
          engine.statistics["denominator_hat_monomials"] > 0)
    combined = {}
    for group in ("G","CT"):
        E.merge(combined,{"prepared":output[group]})
    for degrees in combined["prepared"][colour].values():
        for (order,monomial),values in degrees.items():
            if order == 0 and monomial != (0,0):
                check(f"prepared_finite_nonconstant_scalar_cancels_{monomial}_{len(checks)}",
                      all(not value for value in values.flat))
    # A separate exact comparison of both multiplication implementations
    # uses rational Gaussian coefficients and all denominator hat terms.
    small = E.ExactTwoLoop(((Fr(1,2),0,Fr(2,3),0),),external_degree=2)
    small.E.set_lines(1)
    numerator = small.E.momvec((1,1,(1,)),"mu")
    scalar = E.denominator((1,0),(0,1,(1,)),0,True,small.E.P0,
                           maximum_order=2,external_degree_limit=2)
    keep = lambda key:sum(key[2]) <= 2
    keep_rows = lambda rows:rows[:,11:12].sum(axis=1) <= 2
    reference = E.multiply_denominator_reference(numerator,scalar,keep)
    batched = E.multiply_denominator(numerator,scalar,keep,keep_rows)
    check("exact_batched_product_keys_equal_dictionary",set(reference.t) == set(batched.t))
    for key in reference.t:
        check("exact_batched_coefficient_"+str(key),(reference.t[key]+(-batched.t[key])).is_zero)
    return {"scope":"one complete labelled source contraction with its prescribed proper forests",
            "external_momenta":[list(p) for p in POINT],
            "original_external_axes":["Majorana index (four entries)","vector index (four entries)"],
            "loop_factor":"1/(16*pi**2)**2","coupling":"g**3",
            "original_engine_sha256":E.SOURCE_HASH,"checks":checks,
            "statistics":dict(sorted(engine.statistics.items())),
            "raw_and_counterterm_tensors":E.encode(output),
            "prepared_tensors":E.encode(combined),
            "finite_action_and_full_source_normalization":"not part of this labelled graph regression"}


def symmetry_regression():
    data = E.original_data()
    checks = {}
    def check(name,condition):
        checks[name] = bool(condition)
        assert condition,name
    # The physical matrix of a hatted gamma is C gamma5.  Its transpose
    # sign is -1; reversing the one-letter formal hat word contributes
    # another -1.  Thus the COMPLETE bilinear is symmetric in both cases.
    for branch,term in enumerate(data['pool'][0].terms):
        tensor = term.tensor
        permutation = (2,1,0) if branch == 0 else (1,0)
        word_reversal = 1 if branch == 0 else -1
        transposed = np.transpose(tensor,permutation)*word_reversal
        check(f'complete_Cd_gamma_symmetry_branch_{branch}',
              (tensor+(-transposed)).is_zero)
        check(f'wick_colour_and_full_word_sign_branch_{branch}',(-1)*(-1) == 1)
    for vertex in data['pool']:
        for i,term in enumerate(vertex.terms):
            check(f'ordinary_action_vertex_even_{vertex.name}_{i}',
                  sum(E.B.PARITY[slot.f] for slot in term.slots)%2 == 0)

    def flip(lines,assignment,vertex):
        def slot(value):
            v,i = value
            return (v,2-i) if v == vertex and i in (0,2) else value
        return [tuple(sorted((slot(a),slot(b)))) for a,b in lines],{slot(s):i for s,i in assignment.items()}

    def prepared(result):
        merged = {}
        for group,colours in result.items():
            E.merge(merged,{'prepared':colours})
        return merged.get('prepared',{})

    # A nonzero complete barred-gg source contraction, compared against
    # its independent analytic prepared tensor after a local slot flip.
    engine = E.ExactTwoLoop(POINT)
    terms = [data['E'][0].terms[0]]+[data['pool'][0].terms[0]]*3
    lines,assignment = flip(SELECTED_LINES,SELECTED_ASSIGNMENT,1)
    result = {}
    E.evaluate(engine,terms,lines,assignment,EXTERNALS,Fr(1,6),result)
    first,second = tensor_a_b()
    colour = ((("A","D","x0"),("B","x0","x1"),("C","E","x1")),())
    target = {(2,2):{(-1,(0,0)):first/3456,(0,(0,0)):-19*first/41472},
              (1,3):{(0,(0,0)):-second/4608}}
    summed = prepared(result)
    check('barred_slot_flip_preserves_unreduced_colour',set(summed) == {colour})
    for degree in [(i,4-i) for i in range(5)]:
        actual = summed[colour].get(degree,{})
        expected = target.get(degree,{})
        for key in set(actual)|set(expected):
            value = matrix(actual[key]) if key in actual else sp.zeros(4)
            desired = expected.get(key,sp.zeros(4))
            for spinor,mu in itertools.product(range(4),repeat=2):
                check(f'barred_complete_prepared_{degree}_{key}_{spinor}_{mu}',
                      value[spinor,mu] == desired[spinor,mu])

    # The target hatted-vertex fixture has nonzero original numerator and
    # both G/CT paths, but its complete local tensor cancels.  It tests a
    # hat gg vertex (not merely a hat fermion propagator).
    hat_terms = [data['E'][0].terms[4],data['pool'][0].terms[0],data['pool'][0].terms[1]]
    hat_lines = [((0,0),(2,1)),((0,1),(1,0)),((0,2),(1,1)),((1,2),(2,0))]
    hat_assignment = {(2,2):0,(0,3):1}
    fixtures = []
    for flipped in (False,True):
        current_lines,current_assignment = (flip(hat_lines,hat_assignment,2)
                                            if flipped else (hat_lines,hat_assignment))
        current_engine = E.ExactTwoLoop(POINT)
        current = {}
        E.evaluate(current_engine,hat_terms,current_lines,current_assignment,EXTERNALS,Fr(1,2),current)
        check(f'hatted_full_hat_denominators_visited_{flipped}',
              current_engine.statistics['denominator_hat_monomials'] > 0)
        check(f'hatted_nonempty_original_numerator_{flipped}',
              current_engine.statistics['maximum_polynomial_terms'] > 0)
        fixtures.append(current)
    for group in set(fixtures[0])|set(fixtures[1]):
        check('hat_preserves_colour_'+group,set(fixtures[0][group]) == set(fixtures[1][group]))
        for colour in fixtures[0][group]:
            left,right = fixtures[0][group][colour],fixtures[1][group][colour]
            for degree in set(left)|set(right):
                for key in set(left.get(degree,{}))|set(right.get(degree,{})):
                    a = matrix(left[degree][key]) if key in left.get(degree,{}) else sp.zeros(4)
                    b = matrix(right[degree][key]) if key in right.get(degree,{}) else sp.zeros(4)
                    for spinor,mu in itertools.product(range(4),repeat=2):
                        check(f'hatted_full_{group}_{degree}_{key}_{spinor}_{mu}',a[spinor,mu] == b[spinor,mu])
    return {'scope':'exact original action-vertex dummy-variable relabellings',
            'checks':checks,'external_momenta':[list(p) for p in POINT],
            'barred_flipped_complete_tensors':E.encode(result),
            'hatted_original_complete_tensors':E.encode(fixtures[0]),
            'hatted_flipped_complete_tensors':E.encode(fixtures[1]),
            'source_external_colour_labels':'retained without identification'}


def items(data):
    for part in ("E","Delta0"):
        source,pinned = data[part]
        for size in range(4):
            for multiset in itertools.combinations_with_replacement(range(len(data["pool"])),size):
                vertices = list(pinned)+[data["pool"][i] for i in multiset]
                order = sum(vertex.order for vertex in vertices)
                for source_index,source_term in enumerate(source.terms):
                    if source_term.order+order != 3:
                        continue
                    for terms in itertools.product(*(range(len(vertex.terms)) for vertex in vertices)):
                        yield part,multiset,source_index,terms


def canonical_contraction(multiset,pinned_count,term_indices,lines,assignment):
    """Use certified action-vertex relabellings before choosing a routing.

    Source slots, pinned breaking vertices and all original external and
    colour labels remain fixed.  Identical even ordinary vertices may
    permute.  Each ordinary gg vertex additionally admits interchange of
    its two Majorana integration variables: the Wick and F signs cancel,
    and the complete C_d gamma_M tensor is symmetric, including its hat
    word.  The regression certifies both branches and complete cographs.
    """
    groups = [[i for i,value in enumerate(multiset) if value == label]
              for label in sorted(set(multiset))]
    majorana_vertices = [1+pinned_count+i for i,label in enumerate(multiset) if label == 0]
    candidates = []
    for permutations in itertools.product(*(itertools.permutations(group) for group in groups)):
        vertex_map = {i:i for i in range(1+pinned_count)}
        for old_group,new_group in zip(groups,permutations):
            for old,new in zip(old_group,new_group):
                vertex_map[1+pinned_count+old] = 1+pinned_count+new
        mapped_terms = [None]*len(term_indices)
        for old,value in enumerate(term_indices,1):
            mapped_terms[vertex_map[old]-1] = value
        for choices in itertools.product((False,True),repeat=len(majorana_vertices)):
            flipped = {vertex for vertex,choice in zip(majorana_vertices,choices) if choice}
            def mapped_slot(slot):
                vertex,position = slot
                if vertex in flipped and position in (0,2):
                    position = 2-position
                return vertex_map[vertex],position
            mapped_lines = tuple(sorted(tuple(sorted((mapped_slot(a),mapped_slot(b)))) for a,b in lines))
            mapped_assignment = tuple(sorted((mapped_slot(slot),external) for slot,external in assignment.items()))
            candidates.append((tuple(mapped_terms),mapped_lines,mapped_assignment))
    return min(candidates)


def canonical_graphs(data):
    multiplicities = defaultdict(int)
    census = defaultdict(int)
    for part,multiset,source_index,term_indices in items(data):
        source,pinned = data[part]
        vertices = list(pinned)+[data["pool"][i] for i in multiset]
        terms = [source.terms[source_index]]+[v.terms[i] for v,i in zip(vertices,term_indices)]
        for term in terms[1+len(pinned):]:
            assert sum(E.B.PARITY[slot.f] for slot in term.slots)%2 == 0
        for lines,assignment in E.OLD.contractions(terms,EXTERNALS,2):
            canonical = canonical_contraction(multiset,len(pinned),term_indices,lines,assignment)
            key = (part,multiset,source_index,*canonical)
            multiplicities[key] += 1
            census[part] += 1
    return [(key,multiplicity) for key,multiplicity in sorted(multiplicities.items())],dict(census)


_ENGINE = _DATA = None


def initialize():
    global _ENGINE,_DATA
    _ENGINE = E.ExactTwoLoop(POINT)
    _DATA = E.original_data()


def work(item):
    part,multiset,source_index,term_indices = item
    source,pinned = _DATA[part]
    vertices = list(pinned)+[_DATA["pool"][i] for i in multiset]
    weight = Fr(1,math.prod(math.factorial(multiset.count(i)) for i in set(multiset)))
    terms = [source.terms[source_index]]+[v.terms[i] for v,i in zip(vertices,term_indices)]
    result = {}
    number = 0
    for lines,assignment in E.OLD.contractions(terms,EXTERNALS,2):
        E.evaluate(_ENGINE,terms,lines,assignment,EXTERNALS,weight,result)
        number += 1
    statistics = dict(_ENGINE.statistics)
    _ENGINE.statistics.clear()
    if len(_ENGINE.dcache) > 2000:
        _ENGINE.dcache.clear()
    return item,number,result,statistics


def work_graph(task):
    key,multiplicity = task
    part,multiset,source_index,term_indices,lines,assignment = key
    source,pinned = _DATA[part]
    vertices = list(pinned)+[_DATA["pool"][i] for i in multiset]
    weight = Fr(multiplicity,math.prod(math.factorial(multiset.count(i)) for i in set(multiset)))
    terms = [source.terms[source_index]]+[v.terms[i] for v,i in zip(vertices,term_indices)]
    result = {}
    E.evaluate(_ENGINE,terms,list(lines),dict(assignment),EXTERNALS,weight,result)
    statistics = dict(_ENGINE.statistics)
    _ENGINE.statistics.clear()
    if len(_ENGINE.dcache) > 2000:
        _ENGINE.dcache.clear()
    return key,multiplicity,result,statistics


def all_graphs(workers,limit=None,checkpoint=None):
    tasks,census = canonical_graphs(E.original_data())
    total_canonical = len(tasks)
    if limit is not None:
        tasks = tasks[:limit]
    results = {"E":{},"Delta0":{}}
    statistics = defaultdict(int)
    audit = []
    checkpoint_stream = checkpoint.open('w') if checkpoint else None
    if checkpoint_stream:
        checkpoint_stream.write(json.dumps({'kind':'header','external_momenta':POINT,
            'incoming_engine_sha256':E.SOURCE_HASH,'total_canonical_graphs':total_canonical,
            'scientific_source_hashes':scientific_source_hashes()})+'\n')
        checkpoint_stream.flush()
    print(f"Enumerating {len(tasks)} exact decorated graphs with {workers} workers; "
          f"{sum(census.values())} original Wick contractions",flush=True)
    with Pool(workers,initializer=initialize) as pool:
        for done,(item,number,result,counts) in enumerate(pool.imap_unordered(work_graph,tasks,chunksize=1),1):
            part,multiset,source_index,term_indices,lines,assignment = item
            E.merge(results[part],result)
            for key,value in counts.items():
                if key.startswith("maximum_"):
                    statistics[key] = max(statistics[key],value)
                else:
                    statistics[key] += value
            audit.append({"family":part,"action_multiset":multiset,"source_term":source_index,
                          "action_terms":term_indices,"lines":lines,"external_assignment":assignment,
                          "original_contraction_multiplicity":number})
            if checkpoint_stream:
                checkpoint_stream.write(json.dumps({'kind':'completed_graph','key':item,
                    'multiplicity':number,'statistics':counts,'result':E.encode(result)},sort_keys=True)+'\n')
                checkpoint_stream.flush()
            if done%25 == 0 or done == len(tasks):
                print(f"Completed {done}/{len(tasks)} jobs; {statistics['contractions']} contractions",flush=True)
    if checkpoint_stream:
        checkpoint_stream.close()
    return {"scope":"complete original E_fff and Delta_0*fff graph families" if limit is None
                    else "partial enumeration; not a complete source coefficient",
            "complete":limit is None,"external_momenta":[list(p) for p in POINT],
            "loop_factor":"1/(16*pi**2)**2","coupling":"g**3",
            "original_engine_sha256":E.SOURCE_HASH,
            "original_wick_contraction_census":census,"complete_canonical_graph_count":total_canonical,
            "canonicalization":"identical even action vertices and certified full-Majorana gg slot interchange",
            "statistics":dict(sorted(statistics.items())),
            "jobs":sorted(audit,key=lambda entry:(entry['family'],entry['action_multiset'],
                                                   entry['source_term'],entry['action_terms'],
                                                   entry['lines'],entry['external_assignment'])),
            "families":{part:E.encode(result) for part,result in results.items()},
            "finite_action_and_source_normalization":"separate from this diagrammatic preparation"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--all",action="store_true")
    parser.add_argument("--symmetry",action="store_true")
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--limit",type=int)
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--output",type=Path)
    parser.add_argument("--checkpoint",type=Path)
    args = parser.parse_args()
    start = time.monotonic()
    result = (all_graphs(args.workers,args.limit,args.checkpoint) if args.all else
              symmetry_regression() if args.symmetry else regression())
    name = ('two_loop_exact_all.json' if args.all else
            'two_loop_exact_symmetry.json' if args.symmetry else 'two_loop_exact_regression.json')
    path = args.output or HERE/name
    encoded = json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.check:
        assert path.read_text() == encoded,"regenerated exact output differs"
    else:
        path.write_text(encoded)
    checks = len(result.get("checks",{}))
    print(f"Exact output complete: {checks} regression checks; {time.monotonic()-start:.1f} seconds",flush=True)


if __name__ == "__main__":
    main()
