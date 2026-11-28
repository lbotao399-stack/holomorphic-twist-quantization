#!/usr/bin/env python3
"""Original three-loop source with one gauge and one matter self-energy.

Six ordered placements, twenty-four forests, full continued momenta and
Majorana outputs. Together with the two existing pure-insertion packets,
this completes the stated two-one-loop-self-energy family, not Q3.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import q3_matter_source_selfenergy as MATTER
import q3_source_selfenergy as GAUGE


def census():
    rows=[]
    for left,right in ((2,0),(1,1),(0,2)):
        for matter_position in (0,1):
            original=MATTER.original_graph_census(left,right)
            _,pairs=GAUGE.graph(left,right)
            selected=pairs[1-matter_position]
            edges=original["original_species_edges"]
            for index,kind in zip(selected,("gaugino","vector")):
                a,b,_=edges[index];edges[index]=(a,b,kind)
            matter_side="left" if matter_position<left else "right"
            original["matter_bubble_position_from_left_then_right_source_paths"]=matter_position
            original["matter_bearing_source_line"]=matter_side
            # Re-evaluate every retained subgraph with the modified actual species.
            for record in original["all_one_particle_irreducible_subgraphs"]:
                degree=4*record["loops"]-sum(1 if edges[i][2] in ("gaugino","matter_fermion") else 2 for i in record["edge_indices"])
                assert degree==record["superficial_degree"]
            assert sum(kind=="scalar" for _,_,kind in edges)==1
            assert sum(kind=="matter_fermion" for _,_,kind in edges)==1
            assert sum(kind=="vector" for _,_,kind in edges)==2
            rows.append(original)
    assert len(rows)==6 and sum(len(r["proper_forests"]) for r in rows)==24
    return rows


def coefficients():
    e=MATTER.EPSILON; records={}
    for block,kind in (("bb","metric"),("hh","metric"),("bb","momentum"),
                       ("bh","momentum"),("hb","momentum"),("hh","momentum")):
        raw=[]
        for r in range(3):
            term=2*MATTER.gaussian_forest(1,block,kind,r)
            if block[0]=="b":term-=MATTER.gaussian_forest(0,block,kind,r)
            raw.append(sp.expand(term))
        forests=[raw[0],sp.expand(raw[1]/2),sp.expand((1-e)*raw[1]/2),sp.expand((1-e)*raw[2])]
        total=sp.expand(sum(forests))
        coeff={power:sp.factor(total.coeff(e,power)) for power in range(-3,1)}
        for power in (-3,-2,-1):
            assert not coeff[power].has(MATTER.LOG,MATTER.RATIO)
            if kind=="momentum":assert coeff[power]==0
        if kind=="metric":
            expected=(sp.Rational(1,12),sp.Rational(1,18),-sp.Rational(23,216)) if block=="bb" else (sp.Rational(1,9),sp.Rational(1,27),-sp.Rational(25,162))
            assert tuple(coeff[p] for p in (-3,-2,-1))==expected
        # The two original single-counterterm forests have different
        # evanescent factors. Collapsing them to twice one changes a pole.
        wrong=sp.expand(raw[0]+raw[1]+(1-e)*raw[2])
        if kind=="metric":assert sp.expand(wrong-total).coeff(e,-1)!=0
        records[block+"_"+kind]={"laurent_coefficients":{str(p):str(v) for p,v in coeff.items()},
                                 "four_original_forests":[str(f) for f in forests],
                                 "matter_on_first_line":True,
                                 "matter_on_second_line":"exchange the original N,P momentum indices"}
    return records


def certificate():
    graphs=census();moments=MATTER.gaussian_derivation();integrals=coefficients()
    assert -2*sp.sympify(integrals["hh_metric"]["laurent_coefficients"]["-1"])==sp.Rational(25,81)
    outer=GAUGE.inherited_outer_contractions()
    outer["inner_selfenergy_normalization"]="original gauge self-energy in stage28/chiral_open_selfenergy; original matter self-energy in stage30/q3_matter_source_selfenergy"
    return {"schema":"stage30-original-three-loop-mixed-selfenergy-source-v1",
        "source":"barlambda^A_dot_a barlambda^B_dot_b",
        "outputs":"Lambda^C_c(p),Lambda^D_d(-p),full continued p and open Majorana outputs",
        "source_total_momentum":0,"coupling_loop_unit":"g^6/(16*pi^2)^3",
        "original_ordered_graphs":graphs,"nonempty_edge_subsets_examined":sum(r["nonempty_edge_subsets_examined"] for r in graphs),
        "proper_forests":sum(len(r["proper_forests"]) for r in graphs),
        "independent_gaussian_replay":moments,
        "complete_forest_scalar_multiplier":"(1-epsilon)*B^2-(2-epsilon)*B/epsilon+1/epsilon^2, B=the full original massless bubble",
        "sewing_identity":"P Sigma_g P equals its original positive scalar gauge bubble times P. Thus either serial order with one matter insertion has precisely the original one-matter sewn numerator, with ordered colour factors retained.",
        "all_finite_and_pole_coefficients":integrals,
        "direct_ordered_colours":{
          "left_gauge_then_matter":"sum_UVxabij F_Aab*F_Uab*rhoU_i_j*rhoV_j_i*F_VCx*F_BDx",
          "left_matter_then_gauge":"sum_UVxabij rhoA_i_j*rhoU_j_i*F_Uab*F_Vab*F_VCx*F_BDx",
          "split_matter_then_gauge":"sum_UVxabij rhoA_i_j*rhoU_j_i*F_Bab*F_Vab*F_UCx*F_VDx",
          "split_gauge_then_matter":"sum_UVxabij F_Aab*F_Uab*rhoB_i_j*rhoV_j_i*F_UCx*F_VDx",
          "right_gauge_then_matter":"sum_UVxabij F_Bab*F_Uab*rhoU_i_j*rhoV_j_i*F_ACx*F_VDx",
          "right_matter_then_gauge":"sum_UVxabij rhoB_i_j*rhoU_j_i*F_Uab*F_Vab*F_ACx*F_VDx"},
        "original_outer_attachments":outer,
        "finite_identity_from_hatted_metric_dimension_only":"25/81",
        "wrong_equal_single_counterterm_forest_negative_control":True,
        "scope":"The six mixed assignments complete the stated family together with the pure-gauge and two-matter packets. Other graphs and restoring/source/current terms remain. No full Q3 is claimed.",
        "all_checks_pass":True}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--check",action="store_true")
    args=p.parse_args();data=certificate();encoded=json.dumps(data,indent=2,sort_keys=True)+"\n"
    target=Path(__file__).with_suffix(".json")
    if args.check:assert target.read_text()==encoded,"mixed source certificate changed"
    else:target.write_text(encoded)
    print(json.dumps({"all_checks_pass":True,"ordered_placements":6,"proper_forests":24,
                      "edge_subsets":data["nonempty_edge_subsets_examined"],"complete_tensor_blocks":6},sort_keys=True))


if __name__=="__main__":main()
