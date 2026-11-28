#!/usr/bin/env python3
"""All-dotted and universal-colour checks of the original open breaking.

The colour identity is proved by antisymmetry and literal dummy-index
renaming, before any group is chosen. Complete SU(2) arrays are an
additional independent test. Every barred momentum and output index is
checked. The finite number is an infrared-rearranged massive Taylor
moment, not the physical finite source-recovery coefficient.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
from itertools import permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/"stage25"))
import conventions as CV
import q2_open_breaking_tensor as CALC
from q2_coloured_partner import proper_cycles


def canonical_colour(colour):
    triples, deltas=colour
    fixed={"A","B","E","C","D"}
    # All original external adjoint labels remain distinct and are
    # never dummy-permuted.
    dummies=sorted(({index for triple in triples for index in triple}
                    |{index for pair in deltas for index in pair})-fixed)
    smallest,signs=None,set()
    for renamed in permutations(tuple("x"+str(i) for i in range(len(dummies)))):
        mapping=dict(zip(dummies,renamed))
        sign=1; new=[]
        for triple in triples:
            values=tuple(mapping.get(index,index) for index in triple)
            if len(set(values))<3:
                return None,0
            sign*=(-1)**sum(values[i]>values[j] for i in range(3) for j in range(i+1,3))
            new.append(tuple(sorted(values)))
        ds=tuple(sorted(tuple(sorted(mapping.get(index,index) for index in pair)) for pair in deltas))
        key=(tuple(sorted(new)),ds)
        if smallest is None or key<smallest:
            smallest,signs=key,{sign}
        elif key==smallest:
            signs.add(sign)
    return (None,0) if len(signs)>1 else (smallest,next(iter(signs)))


def original_colour_bracket(dots):
    answer=defaultdict(lambda:sp.zeros(4))
    terms=[]
    for first,second,spectator,graded in ((0,1,2,1),(0,2,1,-1),(1,2,0,1)):
        a,b,e=("ABE"[index] for index in (first,second,spectator))
        dotted=graded*CV.EPS_DOWN[dots[first],dots[second]]
        for triples in (((a,"D","x"),(b,"y","x"),(e,"C","y")),
                        ((a,"y","x"),(b,"D","x"),(e,"C","y"))):
            canonical,sign=canonical_colour((triples,()))
            if sign:
                answer[canonical][1,2+dots[spectator]]+=dotted*sign
            terms.append({"active_original_source_slots":[first,second],"spectator_source_slot":spectator,
                          "graded_source_sign":graded,"original_colour_triples":triples,
                          "canonical_colour":canonical,"antisymmetry_and_dummy_renaming_sign":sign,
                          "source_dotted_factor":str(dotted)})
    return {key:value for key,value in answer.items() if value!=sp.zeros(4)},terms


def aggregate(rows):
    output=defaultdict(lambda:sp.zeros(4))
    for row in rows:
        canonical,sign=canonical_colour(row["colour"])
        if not sign:
            continue
        for coefficient in row["coefficients"]:
            key=(row["part"],canonical,tuple(row["external_degrees"]),
                 coefficient["epsilon_order"],tuple(coefficient["scalar_monomial"]))
            output[key]+=sign*sp.Matrix(coefficient["tensor"])
    return {key:value for key,value in output.items() if value!=sp.zeros(4)}


def tuples(value):
    return tuple(tuples(item) for item in value) if isinstance(value,list) else value


def certificate():
    checks,source_reports,colour_proof={},[],[]
    compressed_digests={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    for name,value in CALC.algebra_checks().items():
        check("open_algebra_"+name,value)
    check("original_dotted_charge_pairing",CV.C4.inv()[2:4,2:4]==CV.EPS_DOWN)
    reference=None
    for dots in product((0,1),repeat=3):
        name="q2_open_breaking_tensor_"+"".join(map(str,dots))+".json.gz"
        encoded=(HERE/name).read_bytes()
        report=json.loads(gzip.decompress(encoded))
        compressed_digests[name]=hashlib.sha256(encoded).hexdigest()
        check(f"{dots}_complete_original_graph_set",report["complete_graph_set"])
        check(f"{dots}_original_census_1440",report["census"]["canonical_original_graphs"]==1440)
        check(f"{dots}_all_23040_original_branches",report["census"]["counts"]["complete_original_propagator_branches"]==23040)
        check(f"{dots}_complete_open_target_graphs_102",len(report["original_graph_records"])==102)
        check(f"{dots}_complete_open_target_branches_168",
              sum(len(row["target_capable_branches"]) for row in report["original_graph_records"])==168)
        check(f"{dots}_all_4_by_4_original_output_entries",
              all(len(coefficient["tensor"])==4 and all(len(row)==4 for row in coefficient["tensor"])
                  for row in report["family_totals"]["Delta0"] for coefficient in row["coefficients"]))
        expected,proof=original_colour_bracket(dots)
        colour_proof.append({"source_dots":dots,"all_original_unreduced_source_terms":proof})
        values=aggregate(report["family_totals"]["Delta0"])
        colours=set(expected)|{key[1] for key in values}
        for mu,nu in product(range(4),repeat=2):
            ex=tuple(int(index==mu)+int(index==4+nu) for index in range(8))
            for colour in sorted(colours,key=repr):
                bracket=expected.get(colour,sp.zeros(4))*int(mu==nu)
                for order,monomial,factor in ((-2,(0,0),0),(-1,(0,0),sp.I/48),
                                               (-1,(0,1),0),(0,(0,0),-13*sp.I/288),
                                               (0,(0,1),-sp.I/24),(0,(0,2),0),(0,(1,0),0)):
                    raw=values.get(("G",colour,ex,order,monomial),sp.zeros(4))
                    check(f"{dots}_raw_full_open_{mu}_{nu}_{colour}_{order}_{monomial}",raw==factor*bracket)
                    for part in ("ct_ab","ct_bc"):
                        prepared=values.get((part,colour,ex,order,monomial),sp.zeros(4))
                        check(f"{dots}_{part}_mixed_coefficient_zero_{mu}_{nu}_{colour}_{order}_{monomial}",
                              prepared==sp.zeros(4))
                # The source counterterm uses the independently corrected
                # original vector sign and the original -i variation row.
                check(f"{dots}_local_open_source_contact_cancels_breaking_pole_{mu}_{nu}_{colour}",
                      values.get(("G",colour,ex,-1,(0,0)),sp.zeros(4))-sp.I*bracket/48==sp.zeros(4))
        cross=[{"part":key[0],"colour":key[1],"external_degrees":key[2],
                "epsilon_order":key[3],"scalar_monomial":key[4],
                "complete_open_barred_tensor":[[str(value[i,j]) for j in range(4)] for i in range(4)]}
               for key,value in sorted(values.items(),key=lambda item:repr(item[0]))
               if sum(key[2][:4])==sum(key[2][4:])==1]
        source_reports.append({"source_dots":dots,"nonzero_mixed_momentum_rows":cross,
                               "full_quadratic_ledger":name})
        if dots==(0,0,1):
            reference=report

    # Independently validate all proper cycles of the newly admitted
    # graphs. The third theta cycle leaves a genuinely scaleless bridge.
    data=CALC.ORIGINAL.original_data("barlambda3",(0,0,1))
    boundary_records=[]; counts=Counter()
    for number,row in enumerate(reference["original_graph_records"]):
        key=tuples(row["original_graph_key"])
        terms=CALC.ORIGINAL.RUN.terms_for_key(data,key)
        lines,assignment=key[-2:]
        raw,loops=CALC.BASE.OLD.route(terms,list(lines),dict(assignment),2)
        momenta,classes,topology=CALC.BASE.OLD.theta_basis(list(lines),raw,2,loops)
        check(f"original_graph_{number}_theta_topology",topology=="theta")
        actual={frozenset(selected) for selected in proper_cycles(lines)}
        expected={frozenset(index for index in range(len(lines)) if classes[index] in pair)
                  for pair in ((0,1),(1,2),(0,2))}
        check(f"original_graph_{number}_all_three_proper_cycles",actual==expected)
        bridge=[index for index in range(len(lines)) if classes[index]==1]
        check(f"original_graph_{number}_omitted_cycle_one_bridge",len(bridge)==1)
        retained_vertices={slot[0] for index in range(len(lines)) if classes[index] in (0,2)
                           for slot in lines[index]}
        check(f"original_graph_{number}_bridge_becomes_tadpole",
              all(slot[0] in retained_vertices for slot in lines[bridge[0]]))
        check(f"original_graph_{number}_bridge_has_no_external_shift",
              not any(momenta[lines[bridge[0]][0]][2]))
        proper=[]
        for name,substitution,inner in CALC.BASE.OLD.scheme_maps(topology):
            if inner is None:
                continue
            selected={index for index in range(len(lines)) if classes[index] in inner}
            inside={slot[0] for index in selected for slot in lines[index]}
            outer_vectors=[]
            for index,(first,second) in enumerate(lines):
                slot=terms[first[0]].slots[first[1]]
                if slot.f=="V" and slot.hat and index not in selected and first[0] in inside and second[0] in inside:
                    outer_vectors.append(index)
                    counts["outer_hatted_vector_between_inner_vertices"]+=1
            branches=[]
            for candidate in row["target_capable_branches"]:
                paths=CALC.BOUNDARY.original_spinor_paths(terms,lines,assignment,set(candidate["hatted_propagators"]))
                roles=tuple(CALC.role(path,dict(assignment)) for path in paths)
                check(f"original_graph_{number}_{name}_{len(branches)}_one_true_closed_two_open_paths",
                      sorted(roles)==["constant","open0","open1"])
                issues=[index for index,path in enumerate(paths)
                        if CALC.BOUNDARY.path_boundary_issue(path,selected,inside)]
                counts["outer_identity_or_word_separates_inner_segments"]+=len(issues)
                branches.append({"hatted_propagators":candidate["hatted_propagators"],
                                 "endpoint_roles":roles,"interrupted_inner_paths":issues})
            proper.append({"scheme":name,"inner_edges":sorted(selected),
                           "outer_hat_vectors_between_inner_vertices":outer_vectors,"branches":branches})
            counts["retained_original_proper_cycles"]+=1
        boundary_records.append({"original_graph_key":key,"all_original_proper_cycles":[sorted(v) for v in sorted(actual,key=lambda x:tuple(sorted(x)))],
                                 "omitted_scaleless_bridge":bridge[0],"retained_open_proper_boundaries":proper})
    check("all_204_retained_original_proper_cycles",counts["retained_original_proper_cycles"]==204)

    # An independent full SU(2) array check supplements, and never
    # replaces, the universal unreduced antisymmetry/dummy proof above.
    expected,_=original_colour_bracket((0,0,1))
    def colour_value(colour,external):
        total=0
        for x0,x1 in product(range(3),repeat=2):
            assigned=dict(external,x0=x0,x1=x1)
            total+=sp.prod(sp.LeviCivita(*(assigned[index] for index in triple)) for triple in colour[0])
        return total
    nonzero=0
    for a,b,e,c,d in product(range(3),repeat=5):
        assignment=dict(A=a,B=b,E=e,C=c,D=d)
        actual=sum((matrix*colour_value(colour,assignment) for colour,matrix in expected.items()),sp.zeros(4))
        original=0
        for x,y in product(range(3),repeat=2):
            F=sp.LeviCivita
            original+=(F(a,d,x)*F(e,y,x)+F(a,y,x)*F(e,d,x))*F(b,c,y)
            original-=(F(b,d,x)*F(e,y,x)+F(b,y,x)*F(e,d,x))*F(a,c,y)
        test=sp.zeros(4);test[1,2]=original
        check(f"independent_complete_SU2_colour_array_{a}_{b}_{e}_{c}_{d}",actual==test)
        nonzero+=int(original!=0)
    check("unrestricted_source_colour_array_is_nonzero",nonzero>0)
    source=json.loads(gzip.decompress((HERE/"q2_outer_source_pole.json.gz").read_bytes()))
    partner=json.loads(gzip.decompress((HERE/"q2_open_partner_recovery.json.gz").read_bytes()))
    check("corrected_original_source_pole_sign",source["pole_formula"].startswith("-g^3"))
    check("corrected_original_source_counterterm_variation_sign",
          partner["negative_source_pole_counterterm_variation_sign"].startswith("-i"))
    return {"scope":"Complete original g^3 quadratic local Taylor coefficient of the specified rank3/open2/open1 tensor; all eight source dotted assignments, all open barred output entries and all barred momentum components. The simple pole is a genuine prepared ultraviolet result; the finite scalar is only the declared massive infrared-rearranged Taylor moment.",
            "universal_colour_method":"Independent antisymmetry of each unreduced F tensor and all permutations of internal x,y labels. No gauge algebra specialization, Jacobi quotient or selected colour state is used for the main proof.",
            "unreduced_colour_proof":colour_proof,
            "mixed_p_dot_r_scalar_with_full_colour_bracket":"i*g^3/(16*pi^2)^2 * [1/(48*epsilon) - 13/288 - log(m^2/mu^2)/24]",
            "proper_forests_mixed_coefficient":"Both retained strict open proper-forest sums vanish separately for every colour, momentum and barred output entry; the third cycle has a scaleless original cograph.",
            "local_recovery_pole_cancellation":"The +i/(48 epsilon) direct original breaking coefficient cancels the corrected -i/(48 epsilon) ordinary source-counterterm variation.",
            "finite_scope":"The residual auxiliary-mass logarithm identifies an infrared-rearranged open Taylor moment. It is not assigned to the finite physical source map or Q2.",
            "all_source_dotted_results":source_reports,
            "complete_original_boundary_counts":dict(counts),
            "complete_original_boundary_records":boundary_records,
            "graph_ledger_compressed_sha256":compressed_digests,
            "checks":checks,"check_count":len(checks),"all_checks_passed":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=certificate()
    encoded=json.dumps(report,sort_keys=True,indent=2)+"\n"
    target=Path(__file__).with_suffix(".json.gz")
    if args.check:
        assert gzip.decompress(target.read_bytes()).decode()==encoded,"Open breaking verification changed"
    else:
        target.write_bytes(gzip.compress(encoded.encode(),mtime=0))
    print(json.dumps({"all_checks_passed":True,"check_count":report["check_count"],
                      "boundaries":report["complete_original_boundary_counts"]}),flush=True)


if __name__=="__main__":
    main()
