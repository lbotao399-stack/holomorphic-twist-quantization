#!/usr/bin/env python3
"""Original g^3 gauge-breaking box and triangle for the matter source.

All Majorana matchings and external ghost signs are literal.  The sign
is independently calibrated against the already computed ghost/gaugino
source channel.  This is ordinary breaking data before finite bulk
BRST/source normalization is fixed.
"""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import q1_gauge_matter_source as PREV
OPEN,CV=PREV.OPEN,PREV.CV


def momentum_routing(edges):
    first=min(slot for edge in edges for slot in edge if slot[0]==0)
    current=first;answer={};visited=set()
    while True:
        answer[current]=-1
        edge=next(edge for edge in edges if current in edge and edge not in visited)
        visited.add(edge);other=edge[1] if edge[0]==current else edge[0]
        answer[other]=1
        following=next(slot for edge in edges for slot in edge if slot[0]==other[0] and slot!=other)
        if following==first:break
        current=following
    return answer


def wick_sign(vertices,row):
    fields={(v,j):field for v,vertex in enumerate(vertices) for j,field in enumerate(vertex)}
    odd=[slot for slot in fields if fields[slot] in ("M","L","c","cb")]
    position={slot:j for j,slot in enumerate(odd)}
    order=[position[slot] for pair in row["internal_pairs"] for slot in pair if fields[slot] in ("M","L","c","cb")]
    # The displayed output is c^A barphi_j Psi^l, with the ghost first.
    external=[slot for slot in row["external_slots"] if fields[slot] in ("M","L","c","cb")]
    external.sort(key=lambda slot:(fields[slot]!="c",slot))
    order +=[position[slot] for slot in external]
    return (-1)**sum(a>b for j,a in enumerate(order) for b in order[j+1:]),order


def follow_path(initial,matrices,start,finish):
    at=start;value=initial;used=set()
    while at!=finish:
        edge=next(edge for edge in matrices if at in edge and edge not in used)
        used.add(edge)
        value=value*(matrices[edge] if edge[0]==at else matrices[edge].T)
        at=edge[1] if edge[0]==at else edge[0]
    return value


def original_local_census():
    original={"gaugino_vector":("L","V","L"),"three_vector":("V","V","V"),
              "ghost_vector":("cb","V","c"),"matter_vector":("M","V","M"),
              "scalar_vector":("Pb","V","P"),"holomorphic_gauge_yukawa":("M","L","Pb"),
              "antiholomorphic_gauge_yukawa":("M","L","P"),"D_scalar":("Pb","D","P")}
    source=("Pb","M");linear=("c","M","M");nonlinear=("c","V","M","M")
    boxes={a+"/"+b:list(PREV.cycles((source,linear,original[a],original[b]),("c","Pb","M")))
           for a,b in product(original,repeat=2)}
    triangles={a:list(PREV.cycles((source,nonlinear,vertex),("c","Pb","M")))
               for a,vertex in original.items()}
    quartics={"four_vector":("V","V","V","V"),
              "scalar_two_vector":("Pb","V","V","P")}
    quartic_rows={a:list(PREV.cycles((source,linear,vertex),("c","Pb","M")))
                  for a,vertex in quartics.items()}
    assert len(boxes["scalar_vector/matter_vector"])==4
    assert len(boxes["scalar_vector/ghost_vector"])==2
    assert len(triangles["scalar_vector"])==2
    assert all(not rows for a,rows in triangles.items() if a!="scalar_vector")
    assert all(not rows for rows in quartic_rows.values())
    return {"all_64_ordered_linear_breaking_boxes":boxes,"all_8_nonlinear_breaking_triangles":triangles,
            "all_2_linear_breaking_quartic_pools":quartic_rows,
            "original_relevant_box_matchings":4,"original_relevant_triangle_matchings":2,
            "original_ghost_box_matchings":2,
            "Yukawa_boundary":"The holomorphic/antiholomorphic gauge-Yukawa boxes found by the species census have a right-chiral external matter slot. They give no local psi_+ source coefficient; that original chiral vertex statement is made before any momentum averaging."}


def literal_replay(hats):
    hat=OPEN.hats(hats);hsize=hat[0].rows
    charge=sp.kronecker_product(CV.C4,sp.eye(hsize))
    gamma=[sp.kronecker_product(g,sp.eye(hsize)) for g in CV.GAMMA]
    gamma +=[sp.kronecker_product(CV.G5,g) for g in hat]
    g5=sp.kronecker_product(CV.G5,sp.eye(hsize))
    source=sp.kronecker_product(sp.eye(4)[0,:],sp.eye(hsize)[0,:])
    # General noncommuting flavour entries are retained symbolically.
    rhoa=sp.Matrix(2,2,sp.symbols("a00 a01 a10 a11"))
    rhob=sp.Matrix(2,2,sp.symbols("b00 b01 b10 b11"))
    axiala=(rhoa+rhoa.T)/2;axialb=(rhob+rhob.T)/2;vectorb=(rhob-rhob.T)/2
    momenta=list(range(1,len(gamma)+1))
    barred=sum((momenta[j]*gamma[j] for j in range(4)),sp.zeros(charge.rows))
    hatted=sum((momenta[j]*gamma[j] for j in range(4,len(gamma))),sp.zeros(charge.rows))
    slash=barred+hatted
    propagator=sp.kronecker_product(-sp.I*slash*charge.inv(),sp.eye(2))
    gauge=sp.kronecker_product(charge*slash,vectorb)+sp.kronecker_product(charge*barred*g5,axialb)
    linear=sp.kronecker_product(charge*hatted*g5,axiala)
    first=axialb*axiala-axiala*axialb
    second=axiala*vectorb+vectorb*axiala
    nonlinear=sp.kronecker_product(charge*hatted,first)-sp.kronecker_product(charge*hatted*g5,second)
    box_vertices=(("Pb","M"),("c","M","M"),("Pb","V","P"),("M","V","M"))
    triangle_vertices=(("Pb","M"),("c","V","M","M"),("Pb","V","P"))
    ghost_vertices=(("Pb","M"),("c","M","M"),("Pb","V","P"),("cb","V","c"))
    box_rows=list(PREV.cycles(box_vertices,("c","Pb","M")))
    triangle_rows=list(PREV.cycles(triangle_vertices,("c","Pb","M")))
    ghost_rows=list(PREV.cycles(ghost_vertices,("c","Pb","M")))
    assert len(box_rows)==4 and len(triangle_rows)==2 and len(ghost_rows)==2
    records=[];entry_count=0
    for name,vertices,rows in (("linear_box",box_vertices,box_rows),("nonlinear_triangle",triangle_vertices,triangle_rows),("ghost_box",ghost_vertices,ghost_rows)):
        fields={(v,j):field for v,vertex in enumerate(vertices) for j,field in enumerate(vertex)}
        for outside in range(2):
            total=sp.zeros(1,propagator.rows)
            for row in rows:
                moment=momentum_routing(row["internal_pairs"])
                wick,permutation=wick_sign(vertices,row)
                matrices={}
                for a,b in row["internal_pairs"]:
                    if fields[a]=="M":matrices[(a,b)]=moment[a]*propagator
                if name=="linear_box":
                    matrices[((1,1),(1,2))]=-sp.I*moment[(1,2)]*linear
                    matrices[((3,0),(3,2))]=gauge/2
                elif name=="nonlinear_triangle":
                    matrices[((1,2),(1,3))]=nonlinear/2
                else:
                    # If the differentiated matter end is external its
                    # zeroth Taylor coefficient is zero.  The other
                    # attachment retains the full original internal
                    # ghost propagator and antighost-derivative vertex.
                    matrices[((1,1),(1,2))]=-sp.I*moment.get((1,2),0)*linear
                finish=next(slot for slot in row["external_slots"] if fields[slot]=="M")
                for inside in range(2):
                    initial=sp.kronecker_product(source,sp.eye(2)[inside,:])
                    scalar=sp.I*moment[(2,2)]*rhob[outside,inside]
                    if name=="ghost_box":
                        scalar*=(-sp.I*moment[(3,0)])*sum(k*k for k in momenta)
                        ghost_edge=next((a,b) for a,b in row["internal_pairs"] if {fields[a],fields[b]}=={"c","cb"})
                        scalar*=1 if fields[ghost_edge[0]]=="c" else -1
                    total-=wick*scalar*follow_path(initial,matrices,(0,1),finish)
                if outside==0:
                    records.append({"family":name,"original_pairs":row["internal_pairs"],
                                    "external_slots":row["external_slots"],"fermion_permutation":permutation,
                                    "Wick_sign":wick,"source_first_Ward_sign":-1,
                                    "original_vertex_half_factor":"1/2" if name!="ghost_box" else "none",
                                    "internal_ghost_colour":"rho_C^axial replaces rho_A^axial, multiplied by f_CBA" if name=="ghost_box" else "external ghost A"})
            expected=sp.zeros(1,propagator.rows)
            for inside in range(2):
                initial=sp.kronecker_product(source,sp.eye(2)[inside,:])
                if name=="linear_box":
                    word=sp.kronecker_product(slash,sp.eye(2))*sp.kronecker_product(hatted*g5,axiala)*sp.kronecker_product(slash,sp.eye(2))
                    word*=sp.kronecker_product(slash,vectorb)+sp.kronecker_product(barred*g5,axialb)
                    expected+=-2*rhob[outside,inside]*initial*word
                elif name=="nonlinear_triangle":
                    expected+=rhob[outside,inside]*initial*sp.kronecker_product(slash,sp.eye(2))*(sp.kronecker_product(hatted,first)-sp.kronecker_product(hatted*g5,second))
                else:
                    expected+=rhob[outside,inside]*initial*sp.kronecker_product(slash*hatted*g5,axiala)*sum(k*k for k in momenta)
            assert (total-expected).applyfunc(sp.expand)==sp.zeros(1,propagator.rows)
            entry_count+=propagator.rows

    # Independent original rank-four angular contractions.  The full
    # output spinor matrix is kept; no external polarization is used.
    angular_vector=sp.zeros(charge.rows);angular_axial=sp.zeros(charge.rows);angular_ghost=sp.zeros(charge.rows)
    for m,n in product(range(4,len(gamma)),range(len(gamma))):
        first_word=gamma[m]*gamma[m]*g5*gamma[n]*gamma[n]
        second_word=gamma[n]*gamma[m]*g5*gamma[n]*gamma[m]
        third_word=gamma[n]*gamma[m]*g5*gamma[m]*gamma[n]
        angular_vector+=first_word+second_word+third_word
        if n<4:angular_axial+=(first_word+third_word)*g5
        angular_ghost+=gamma[m]*gamma[m]*g5
        if n==m:angular_ghost+=2*gamma[m]*gamma[m]*g5
    assert angular_vector==hats*(hats+6)*g5
    assert angular_axial==sp.zeros(charge.rows)
    assert angular_ghost==-hats*(hats+6)*g5
    # Calibrate the first-Taylor sign with the previously computed
    # c/barlambda source.  Its numerator term gives +i row slash(p)R;
    # its denominator term vanishes before any epsilon expansion.
    right=sp.kronecker_product((sp.eye(4)-CV.G5)/2,sp.eye(hsize))
    calibration=[]
    for mu in range(4):
        denominator=sp.zeros(charge.rows)
        for m in range(4,len(gamma)):
            denominator+=gamma[m]*gamma[m]*g5*gamma[mu]+gamma[mu]*gamma[m]*g5*gamma[m]
        assert denominator==sp.zeros(charge.rows)
        raw=sp.I*source*gamma[mu]*right
        target=sp.zeros(1,charge.rows)
        for da,db in product(range(2),repeat=2):
            target[(2+db)*hsize]+=CV.SIG[mu][0,da]*CV.EPS_UP[da,db]
        assert raw==target
        calibration.append([str(x) for x in raw])
    return {"hat_directions":hats,"literal_original_graph_records":records,
            "all_original_open_output_entries_checked":entry_count,
            "complete_rank_four_vector_matrix":"n*(n+6)*gamma5",
            "complete_rank_four_axial_matrix":0,
            "complete_ghost_box_rank_four_matrix":"-n*(n+6)*gamma5",
            "known_ghost_gaugino_sign_calibration":calibration}


def representation_identity():
    original=[sp.Matrix([[0,0,0],[0,0,-1],[0,1,0]]),
              sp.Matrix([[0,0,1],[0,0,0],[-1,0,0]]),
              sp.Matrix([[0,-1,0],[1,0,0],[0,0,0]])]
    change=sp.diag(1,sp.I,1)
    rho=[change*r*change.inv() for r in original]
    transpose_sum=sum((r*r.T for r in rho),sp.zeros(3))
    casimir=sum((r*r for r in rho),sp.zeros(3))
    rows=[]
    for a in rho:
        axial=(a+a.T)/2
        two_families=sum((b*(b.T*axial-axial*b.T)/2 for b in rho),sp.zeros(3))
        commutator=-(a*transpose_sum-transpose_sum*a)/4
        assert two_families==commutator
        ghost=sum((b*((b*a-a*b)+(b*a-a*b).T)/4 for b in rho),sp.zeros(3))
        direct=two_families+ghost
        combined=sum((b*(((b+b.T)/2)*a-a*((b+b.T)/2))/2 for b in rho),sp.zeros(3))
        assert direct==combined
        assert a*casimir-casimir*a==sp.zeros(3)
        rows.append({"ordered_three_family_sum":[str(x) for x in direct],
                     "two_family_negative_quarter_commutator":[str(x) for x in commutator],
                     "ghost_box":[str(x) for x in ghost],
                     "complete_simplified_colour":[str(x) for x in combined]})
    assert any(any(x!="0" for x in row["ordered_three_family_sum"]) for row in rows)
    return {"basis_change":"diag(1,i,1) of the original real adjoint so(3) generators",
            "transposed_quadratic_matrix":[str(x) for x in transpose_sum],
            "ordinary_quadratic_matrix":[str(x) for x in casimir],
            "all_external_generator_identities":rows}


def run():
    replay=[literal_replay(hats) for hats in (1,3)]
    epsilon=sp.Symbol("epsilon");n=-2*epsilon
    box=sp.limit(-2*n*(n+6)*sp.gamma(epsilon)/24,epsilon,0)
    triangle=sp.limit(-n*sp.gamma(epsilon)/4,epsilon,0)
    ghost=sp.limit(-n*(n+6)*sp.gamma(epsilon)/24,epsilon,0)
    assert box==1 and triangle==ghost==sp.Rational(1,2)
    return {"schema":"stage30-original-gauge-matter-brst-source-v1",
            "source":"barphi_i*(psi_+^i+i sqrt(2)barF_antifield^i)",
            "requested_output":"c^A barphi_j psi_+^l, one loop g^3, no superpotential, no source derivatives",
            "complete_species_census":original_local_census(),"literal_open_replays":replay,
            "rank_four_scalar_radial_factor":"Gamma(epsilon)/(24*16*pi^2)",
            "rank_two_scalar_radial_factor":"Gamma(epsilon)/(4*16*pi^2)",
            "box_finite_coefficient_in_units_g3_over_16pi2":"sum_B rho_B*rho_A^axial*rho_B^vector",
            "triangle_finite_coefficient_in_units_g3_over_16pi2":"sum_B rho_B*([rho_B^axial,rho_A^axial]-{rho_A^axial,rho_B^vector})/2",
            "ghost_box_finite_coefficient_in_units_g3_over_16pi2":"sum_BC f_CBA*rho_B*rho_C^axial/2 =sum_B rho_B*([rho_B,rho_A]+[rho_B,rho_A]^T)/4",
            "combined_ordered_finite_coefficient_in_units_g3_over_16pi2":"sum_B rho_B*[rho_B^axial,rho_A]/2",
            "complete_raw_density":"+g^3/(32*pi^2) c^A barphi_j sum_B (rho_B*[(rho_B+rho_B^T)/2,rho_A])^j_l psi_+^l",
            "nontrivial_changed_basis_check":representation_identity(),
            "two_family_source_counterterm_control":"Without the required ghost box, the first two families alone would be cancelled by +g^2/(64*pi^2) barphi_j sum_B(rho_B*rho_B+rho_B*rho_B^T)^j_l psi_+^l. That is not the complete three-family gauge breaking and is not assigned as the final source counterterm.",
            "comparison_with_F_source":"Finite bulk BRST and supersymmetry transformation brackets cannot be bypassed. The ghost box changes the g^3 normalization condition and is retained before any source polynomial is fixed.",
            "normalization_boundary":"All ordinary bare breaking graph families for this local output are evaluated. Finite bulk gauge-BRST antifield/source brackets must still be combined in the declared joint normalization. No final matter-source restoring polynomial is assigned from incomplete bulk data.",
            "all_pass":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"gauge-matter BRST certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"original_box_matchings":4,"original_triangle_matchings":2,"original_ghost_box_matchings":2,
                      "full_open_replays":len(report["literal_open_replays"])}))


if __name__=="__main__":main()
