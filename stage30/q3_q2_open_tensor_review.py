#!/usr/bin/env python3
"""Independent adversarial review of the open two-loop terminal algebra.

Checks target orientation, intermediate open matrices, and proper-subgraph
boundaries.  Does not certify the complete 102-graph numerical sum.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import permutations,product
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import q2_open_breaking_tensor as SUBJECT
sys.path.insert(0,str(HERE.parent/"stage28"))
import chiral_open_selfenergy as MATRICES


def permutation_parity(values):
    # Independent determinant of the permutation matrix.
    return int(sp.eye(len(values))[list(values),:].det())


def boundary_structure(interrupted=False,vector_outer=False):
    paths=[{"edges":[{"owner":("v",9),"original_word_nodes":(0,1,2)}]},
           {"edges":[{"owner":("v",0),"original_word_nodes":(3,)},
                     {"owner":("l",7 if interrupted else 0),"original_word_nodes":()},
                     {"owner":("v",1),"original_word_nodes":(4,)},
                     {"owner":("v",9),"original_word_nodes":(5,)}]},
           {"edges":[{"owner":("v",9),"original_word_nodes":(6,7)}]}]
    return {"original_open_paths":paths,"endpoint_roles":["constant","open0","open1"],
            "owner":{0:("v",9),1:("v",9),2:("v",9),3:("v",0),4:("v",1),5:("v",9),6:("v",9),7:("v",9)},
            "label_edges":((0,5),(1,6),(2,7),(3,4)),
            "original_label_line_owners":((7,),(7,),(7,),(7 if vector_outer else 0,))}


def relabel(structure):
    labels={0:"zeta",1:"eta",2:"alpha",3:"rho",4:"beta",5:"gamma",6:"mu",7:"delta"}
    return {"original_open_paths":[{"edges":[dict(edge,original_word_nodes=tuple(labels[x] for x in edge["original_word_nodes"])) for edge in path["edges"]]} for path in structure["original_open_paths"]],
            "endpoint_roles":structure["endpoint_roles"],"owner":{labels[k]:v for k,v in structure["owner"].items()},
            "label_edges":tuple((labels[a],labels[b]) for a,b in structure["label_edges"]),
            "original_label_line_owners":structure["original_label_line_owners"]}


def run():
    checks={};records={}
    def equal(name,actual,expected):
        checks[name]=actual==expected
        assert checks[name],(name,actual,expected)
    roles=("constant","open0","open1")
    for constant in permutations((0,1,2)):
        for open_pair in ((1,2),(2,1)):
            expected=permutation_parity(constant)*(1 if open_pair==(1,2) else -1)
            blades=(constant,(0,),open_pair)
            for path_order in permutations(range(3)):
                key="orientation_"+"".join(map(str,constant))+"_"+"".join(map(str,open_pair))+"_"+"".join(map(str,path_order))
                equal(key,SUBJECT.selected_terminal(tuple(blades[i] for i in path_order),tuple(roles[i] for i in path_order),(),3),(0,expected))
            equal("independent_closed_loop_"+str((constant,open_pair)),SUBJECT.selected_terminal(blades,roles,((3,3),),4),(1,expected))
    for collision in ((0,1),(0,2),(1,2)):
        equal("antisymmetric_metric_collision_"+str(collision),SUBJECT.selected_terminal(((0,1,2),(0,),(1,2)),roles,(collision,),3),None)
    base=(((False,(0,1,2)),),((False,(0,)),),((False,(1,2)),))
    def contract(middle,inside=(),edges=(),labels=4):
        return dict(SUBJECT.open_segment_contraction((base[0],middle,base[2]),roles,edges,inside,labels))
    cases={
        "single_inner_closed_pair":(((True,(3,3)),(False,(0,))),(3,),(),4,{(1,0):Fraction(-1)}),
        "outer_identity_interrupts_pair":(((True,(3,)),(False,()),(True,(3,)),(False,(0,))),(3,),(),4,{(0,1):Fraction(-1)}),
        "outer_gamma_interrupts_pair":(((True,(3,)),(False,(0,)),(True,(3,))),(3,),(),4,{(0,1):Fraction(1),(0,0):Fraction(-2)}),
        "two_open_inner_rank_two_segments":(((True,(3,4)),(False,(0,)),(True,(4,3))),(3,4),(),5,{(1,0):Fraction(1),(0,2):Fraction(1),(0,1):Fraction(-5),(0,0):Fraction(4)}),
        "same_rank_two_segments_outer_identity":(((True,(3,4)),(False,()),(True,(4,3)),(False,(0,))),(3,4),(),5,{(1,0):Fraction(1),(0,2):Fraction(1),(0,1):Fraction(-1)}),
        "outer_metric_forbids_inner_dimension":(((True,(3,4)),(False,(0,)),(True,(4,3))),(3,4),((3,3,True),),5,{(0,2):Fraction(1),(0,1):Fraction(-4),(0,0):Fraction(4)})}
    for name,(middle,inside,edges,labels,expected) in cases.items():
        actual=contract(middle,inside,edges,labels)
        equal(name,actual,expected)
        records[name]=[{"internal_power":a,"outer_power":b,"coefficient":str(c)} for (a,b),c in sorted(actual.items())]
    # These predictions are obtained independently from
    # sum_a Gamma_a Gamma_m Gamma_a=(N-2)Gamma_m and its iteration.
    # Splitting Gamma_a Gamma_b=Gamma_[ab]-delta_ab leaves one
    # INTERNAL N from delta_ab delta_ba.  The remaining sewn rank-two
    # term gives N_outer^2-5 N_outer+4, not an inner scalar trace.
    for interrupted,vector_outer in product((False,True),repeat=2):
        structure=boundary_structure(interrupted,vector_outer)
        expected={(0,1):Fraction(-1)} if interrupted or vector_outer else {(1,0):Fraction(-1)}
        equal("original_boundary_"+str((interrupted,vector_outer)),SUBJECT.normalized_contraction(structure,(),{0},{0,1}),expected)
        equal("relabeled_original_boundary_"+str((interrupted,vector_outer)),SUBJECT.normalized_contraction(relabel(structure),(),{0},{0,1}),expected)
    equal("outer_Gaussian_tag_blocks_inner_trace",SUBJECT.normalized_contraction(boundary_structure(),((3,4,True),),{0},{0,1}),{(0,1):Fraction(-1)})

    # Original exact real hatted Clifford matrices: transpose-vanishing
    # scalar bilinears do not imply vanishing open spinor rows.
    gammas=MATRICES.hats(3)
    for state_number,state in enumerate((sp.eye(4)[:,0],sp.Matrix([sp.Rational(3,5),sp.Rational(4,5),0,0]))):
        for first in range(3):
            row=state.T*gammas[first]
            equal(f"constant_rank1_zero_{state_number}_{first}",(row*state)[0],0)
            equal(f"open_rank1_retained_{state_number}_{first}",row!=sp.zeros(1,4),True)
            for second in range(3):
                if first==second:continue
                row=state.T*gammas[first]*gammas[second]
                equal(f"constant_rank2_zero_{state_number}_{first}{second}",(row*state)[0],0)
                equal(f"open_rank2_retained_{state_number}_{first}{second}",row!=sp.zeros(1,4),True)
        constant=(state.T*gammas[0]*gammas[1]*gammas[2]*state)[0]
        equal(f"constant_rank3_retained_{state_number}",constant!=0,True)
    return {"schema":"stage30-independent-open-terminal-and-proper-boundary-review-v1",
            "reviewed_functions":["selected_terminal","open_segment_contraction","normalized_contraction"],
            "check_count":len(checks),"checks":checks,"independent_segment_examples":records,
            "findings":"No defect found in the reviewed target orientation, retention of the open rank-one/two rows, contiguous original inner-segment handling, original outer identity boundaries, or outer vector/Gaussian ownership of metric loops.",
            "scope":"An independent algebra/boundary review only. It does not recompute the complete graph census, full scalar integrations, or the reported coefficient of the 102 original graph sum.",
            "all_pass":all(checks.values())}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"independent open tensor review changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":report["all_pass"],"independent_checks":report["check_count"]}))


if __name__=="__main__":main()
