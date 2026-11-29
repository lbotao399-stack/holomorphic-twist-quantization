#!/usr/bin/env python3
"""Independent review of the two-loop off-shell F/bar-F calculation.

The original slot matching is regenerated for all four extra-vertex
pools.  Laurent coefficients use literal one-loop Gamma products, not
the target's nested-integral series implementation.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

import sympy as sp

import auxiliary_two_loop as TARGET
from q3_source_selfenergy import (EPSILON, LOG, gamma_ratio_data,
                                 truncated_exponential)

HERE = Path(__file__).resolve().parent
HAT_RATIO = sp.Symbol("hat_p_squared_over_p_squared")


def matchings(slots):
    if not slots:
        yield []
        return
    first = slots[0]
    for index in range(1,len(slots)):
        second = slots[index]
        if ((first[2],second[2]) not in
            (("phi","barphi"),("barphi","phi"),("F","barF"),
             ("barF","F"),("Majorana","Majorana"))):
            continue
        tail = slots[1:index]+slots[index+1:]
        for remaining in matchings(tail):
            yield [(first,second)]+remaining


def connectivity(edges, vertices="ABCD"):
    vertices = list(vertices)
    index = {v:j for j,v in enumerate(vertices)}
    connected = [[a==b for b in vertices] for a in vertices]
    for a,b,_ in edges:
        connected[index[a]][index[b]] = connected[index[b]][index[a]] = True
    for middle in range(len(vertices)):
        for first,second in product(range(len(vertices)),repeat=2):
            connected[first][second] |= connected[first][middle] and connected[middle][second]
    return all(all(row) for row in connected)


def complete_slot_census():
    result = []
    pool_counts = {}
    for chiral,antichiral in product(("auxiliary","yukawa"),repeat=2):
        kinds = {"A": ["phi","phi"], "B": ["barphi","barphi"],
                 "C": ["F","phi","phi"] if chiral=="auxiliary"
                      else ["phi","Majorana","Majorana"],
                 "D": ["barF","barphi","barphi"] if antichiral=="auxiliary"
                      else ["barphi","Majorana","Majorana"]}
        slots = [(vertex,index,field) for vertex,fields in kinds.items()
                 for index,field in enumerate(fields)]
        rows = list(matchings(slots))
        pool_counts[f"{chiral}/{antichiral}"] = len(rows)
        for pairing in rows:
            edges = [(a[0],b[0], "fermion" if a[2]=="Majorana" else
                      "auxiliary" if a[2] in ("F","barF") else "scalar")
                     for a,b in pairing]
            if not connectivity(edges):
                status = "disconnected"
            elif any(not connectivity(edges[:j]+edges[j+1:]) for j in range(len(edges))):
                status = "one_particle_reducible"
            elif chiral=="auxiliary":
                status = "scaleless_auxiliary_scalar_subloop"
            else:
                status = "nonzero_fermion_subloop"
            result.append({"pool":chiral,"edges":edges,"status":status})
    assert pool_counts=={"auxiliary/auxiliary":24,"auxiliary/yukawa":0,
                         "yukawa/auxiliary":0,"yukawa/yukawa":18}
    actual = Counter((row["pool"],row["status"]) for row in result)
    target = Counter((row["pool"],row["status"]) for row in TARGET.graph_census())
    assert actual==target
    return {"all_four_vertex_pool_counts":pool_counts,
            "status_counts":{f"{a}/{b}":v for (a,b),v in sorted(actual.items())},
            "all_42_original_matchings_regenerated":True}


def one_loop_auxiliary_vertex_census():
    counts=Counter()
    for chiral,antichiral in product(("auxiliary","yukawa"),repeat=2):
        # The external F occupies the auxiliary slot at A; both external
        # scalar fields are still chosen from their original labelled slots.
        kinds={"A":["phi","phi"],
               "B":["F","phi","phi"] if chiral=="auxiliary"
                   else ["phi","Majorana","Majorana"],
               "C":["barF","barphi","barphi"] if antichiral=="auxiliary"
                   else ["barphi","Majorana","Majorana"]}
        slots=[(vertex,index,field) for vertex,fields in kinds.items()
               for index,field in enumerate(fields)]
        for outside in combinations([slot for slot in slots if slot[2]=="phi"],2):
            for paired in matchings([slot for slot in slots if slot not in outside]):
                edges=[(a[0],b[0],a[2]) for a,b in paired]
                counts["all_original_pairings"]+=1
                if connectivity(edges,"ABC") and all(
                    connectivity(edges[:j]+edges[j+1:],"ABC") for j in range(len(edges))):
                    counts["one_particle_irreducible"]+=1
    assert counts["one_particle_irreducible"]==0
    return dict(counts)


def bubble_product(loops,high):
    numerators,denominators=[],[]
    for j in range(1,loops+1):
        numerators.extend([(0,j),(1,-j),(1,-1)])
        denominators.extend([(1,j-1),(2,-j-1)])
    depth=loops+high
    rational,logarithm,euler=gamma_ratio_data(numerators,denominators,depth)
    assert euler==-loops
    regular=sp.cancel(rational*EPSILON**loops)
    regular=sp.series(regular,EPSILON,0,depth+1).removeO()
    exponential=truncated_exponential(logarithm-loops*EPSILON*LOG,depth)
    polynomial=sp.Poly(sp.expand(regular*exponential),EPSILON)
    return sum(polynomial.coeff_monomial(EPSILON**j)*EPSILON**(j-loops)
               for j in range(depth+1))


def extract(expression):
    polynomial=sp.series(expression,EPSILON,0,1).removeO().expand()
    return {j:sp.factor(polynomial.coeff(EPSILON,j)) for j in (-2,-1,0)}


def run():
    checks={}
    def equal(name,left,right):
        checks[name]=sp.simplify(left-right)==0
        assert checks[name],(name,left,right)

    census=complete_slot_census()
    vertex_census=one_loop_auxiliary_vertex_census()
    checks["independent_original_42_slot_matchings"]=True
    checks["one_loop_F_phi_phi_original_1PI_census_empty"]=True
    # Exact tensor ratio from the unreduced rank-two bubble.  The common
    # Gamma factor cancels only after its metric and p_N p_P parts are added.
    r=sp.Symbol("r")
    a=2+r*EPSILON
    dimension=4-2*EPSILON
    metric_normalized=(dimension/2-1)/2
    momentum_normalized=(a-dimension/2)*(dimension/2-a+1)
    scalar_normalized=(a-1)*(dimension-a)
    ratio=sp.factor((-2*EPSILON*metric_normalized
                     +HAT_RATIO*momentum_normalized)/scalar_normalized)
    for value in range(4):
        equal(f"independent_full_tensor_ratio_{value}",ratio.subs(r,value),
              TARGET.tensor_ratio(value).subs(TARGET.epsilon,EPSILON))

    one=bubble_product(1,2)
    two=bubble_product(2,1)
    for loops,expression in ((1,one),(2,two)):
        target=TARGET.bubble(loops,2 if loops==1 else 1).subs(
            {TARGET.epsilon:EPSILON,TARGET.L:LOG})
        equal(f"independent_one_loop_gamma_product_{loops}",expression,target)

    bare_coefficient=(-(3-EPSILON)+(1-EPSILON)*ratio.subs(r,1))/(2*(3-2*EPSILON))
    pole_coefficient=(sp.Rational(1,2)-ratio.subs(r,0)/6)/EPSILON
    restoration_coefficient=(1-ratio.subs(r,0))/6
    terms={"raw":extract(bare_coefficient*two),
           "strict_proper_prepared":extract(bare_coefficient*two+pole_coefficient*one),
           "including_quadratic_restoration":extract(bare_coefficient*two+
               (pole_coefficient+restoration_coefficient)*one)}
    saved=json.loads((HERE/"auxiliary_two_loop.json").read_text())
    for label,coefficients in terms.items():
        for degree,value in coefficients.items():
            target=sp.sympify(saved[label][str(degree)],locals={
                "epsilon":EPSILON,"L":LOG,
                "hat_p_squared_over_p_squared":HAT_RATIO})
            equal(f"independent_{label}_{degree}",value,target)
    equal("restored_double_pole",terms["including_quadratic_restoration"][-2],sp.Rational(1,4))
    equal("restored_simple_pole",terms["including_quadratic_restoration"][-1],-sp.Rational(1,8))
    for degree in (-2,-1):
        equal(f"physical_scale_locality_{degree}",
              sp.diff(terms["including_quadratic_restoration"][degree],LOG),0)
        equal(f"hatted_direction_locality_{degree}",
              sp.diff(terms["including_quadratic_restoration"][degree],HAT_RATIO),0)
    return {"schema":"stage30-independent-offshell-auxiliary-two-loop-review-v1",
            "reviewer":"q3_original_dr agent, separate from calculation author",
            "slot_census":census,
            "one_loop_auxiliary_vertex_census":vertex_census,
            "independent_tensor_ratio":str(ratio),
            "independent_laurent_coefficients":{
                name:{str(k):str(v) for k,v in rows.items()} for name,rows in terms.items()},
            "checks":checks,"check_count":len(checks),"all_pass":all(checks.values()),
            "scope":"The specified original massless pure y^2 bar-y^2 F/barF two-loop family and its declared scalar pole and finite quadratic-restoration insertions. No full multiplet or Q2 identification."}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    result=run()
    text=json.dumps(result,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text()==text,"independent auxiliary review certificate changed"
    else:
        path.write_text(text)
    print(json.dumps({"all_pass":True,"check_count":result["check_count"],
                      "independent_original_matchings":42}))


if __name__=="__main__":
    main()
