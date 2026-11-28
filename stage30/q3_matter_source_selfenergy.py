#!/usr/bin/env python3
"""Original three-loop two-gaugino source with two matter self-energies.

All three placements and all proper forests are retained. The full barred
and hatted external momenta and the two original Majorana outputs are open.
This is an ordinary-source family, not the complete quantum supercharge.
"""
from __future__ import annotations
import argparse
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sys
import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import q3_source_selfenergy as GAUGE
import q1_gauge_matter_source as ORIGINAL

EPSILON,LOG=GAUGE.EPSILON,GAUGE.LOG
RATIO=sp.Symbol("bar_p_squared_over_p_squared")
GAUSSIAN={
 (0,"bb","metric"):[1],(0,"hh","metric"):[1],
 (0,"bb","momentum"):[1],(0,"bh","momentum"):[1],(0,"hb","momentum"):[1],(0,"hh","momentum"):[1],
 (1,"bb","metric"):[6,1],(1,"hh","metric"):[4,1],
 (1,"bb","momentum"):[8,1],(1,"bh","momentum"):[6,1],(1,"hb","momentum"):[6,1],(1,"hh","momentum"):[4,1],
 (2,"bb","metric"):[48,16,1],(2,"hh","metric"):[24,12,1],
 (2,"bb","momentum"):[80,20,1],(2,"bh","momentum"):[48,16,1],(2,"hb","momentum"):[48,16,1],(2,"hh","momentum"):[24,12,1]}


def original_matter_selfenergy_and_sewing():
    records=[]
    for count in (1,3):
        hats=ORIGINAL.OPEN.hats(count)
        hs=hats[0].rows
        C=sp.kronecker_product(ORIGINAL.CV.C4,sp.eye(hs)); inverse=C.inv(); size=C.rows
        gamma=[sp.kronecker_product(g,sp.eye(hs)) for g in ORIGINAL.CV.GAMMA]
        gamma += [sp.kronecker_product(ORIGINAL.CV.G5,g) for g in hats]
        left=sp.kronecker_product((sp.eye(4)+ORIGINAL.CV.G5)/2,sp.eye(hs))
        right=sp.eye(size)-left
        for mu,g in enumerate(gamma):
            # The two literal holomorphic/antiholomorphic Majorana
            # attachments each carry the original Wick sign and bubble
            # first moment 1/2. Their flavour sum is explicitly tr(rho_A rho_B).
            first=sp.I*(C*left).T*g*right
            original=first+first.T
            target=-sp.I*C*g if mu<4 else sp.zeros(size)
            assert (original-target).applyfunc(sp.expand)==sp.zeros(size)
        momenta=sp.symbols(f"p0:{len(gamma)}")
        slash=sum((p*g for p,g in zip(momenta,gamma)),sp.zeros(size))
        barred=sum((p*g for p,g in zip(momenta[:4],gamma[:4])),sp.zeros(size))
        hatted=slash-barred
        p2=sum(p*p for p in momenta); bp2=sum(p*p for p in momenta[:4])
        propagator=-sp.I*slash*inverse
        selfenergy=-sp.I*C*barred
        one=(propagator*selfenergy*propagator).applyfunc(sp.expand)
        one_target=-sp.I*((2*bp2-p2)*barred+2*bp2*hatted)*inverse
        assert (one-one_target).applyfunc(sp.expand)==sp.zeros(size)
        two=(one*selfenergy*propagator).applyfunc(sp.expand)
        two_target=-sp.I*((4*bp2**2-3*bp2*p2)*barred+(4*bp2**2-bp2*p2)*hatted)*inverse
        assert (two-two_target).applyfunc(sp.expand)==sp.zeros(size)
        assert (one-(-sp.I*p2*slash*inverse)).applyfunc(sp.expand)!=sp.zeros(size)
        records.append({"hatted_directions":count,"open_spinor_dimension":size,
            "independent_momentum_components":len(gamma),
            "all_selfenergy_direction_entries":len(gamma)*size**2,
            "two_sewn_polynomial_matrix_arrays":2*size**2,
            "replacing_barred_selfenergy_by_full_slash_fails":True})
        print(f"PASS original matter self-energy and sewing with {count} hatted directions",flush=True)
    a=sp.Matrix(2,2,sp.symbols("rhoA0:4")); b=sp.Matrix(2,2,sp.symbols("rhoB0:4"))
    literal=sum(a[i,j]*b[j,i] for i,j in product(range(2),repeat=2))
    assert sp.expand(literal-sp.trace(a*b))==0
    assert sp.expand(literal-sp.trace(b*a))==0
    return {"open_spinor_replays":records,
        "original_flavour_sum":"sum_{i,j} (rho_A)^i_j (rho_B)^j_i",
        "two_original_orientations_have_equal_flavour_sum_by_dummy_index_exchange":True,
        "full_matter_selfenergy":"-i*g^2/(16*pi^2)*sum_ij rhoA_i_j*rhoB_j_i*C_d*bar_slash(p)*exp(gamma_E*epsilon)*(mu^2/p^2)^epsilon*Gamma(epsilon)*Gamma(1-epsilon)^2/Gamma(2-2epsilon)",
        "strict_selfenergy_counterterm":"+i*g^2/(16*pi^2*epsilon)*sum_ij rhoA_i_j*rhoB_j_i*C_d*bar_slash(p)"}


def original_graph_census(left,right):
    edges,bubbles=GAUGE.graph(left,right)
    fermion_edges={pair[0] for pair in bubbles}; scalar_edges={pair[1] for pair in bubbles}
    edges=[(a,b,"matter_fermion" if i in fermion_edges else "scalar" if i in scalar_edges else
            "gaugino" if kind=="fermion" else "vector") for i,(a,b,kind) in enumerate(edges)]
    records=[]
    for mask in range(1,1<<len(edges)):
        labels=tuple(i for i in range(len(edges)) if mask&(1<<i)); selected=[edges[i] for i in labels]
        vertices={v for a,b,_ in selected for v in (a,b)}; loops=len(selected)-len(vertices)+1
        if loops<1 or not GAUGE.connected(selected,vertices):continue
        if any(not GAUGE.connected(selected[:i]+selected[i+1:],vertices) for i in range(len(selected))):continue
        degree=4*loops-sum(1 if kind in ("matter_fermion","gaugino") else 2 for _,_,kind in selected)
        records.append({"edge_indices":list(labels),"loops":loops,"superficial_degree":degree,
                        "proper":len(selected)!=len(edges),"source_included":"source" in vertices})
    divergent=[r for r in records if r["proper"] and r["superficial_degree"]>=0]
    assert {tuple(r["edge_indices"]) for r in divergent}==set(bubbles)
    assert all(r["loops"]==1 for r in divergent)
    full=[r for r in records if not r["proper"]]
    assert len(full)==1 and full[0]["loops"]==3 and full[0]["superficial_degree"]==0
    forests=[list(c) for n in range(3) for c in combinations(range(2),n)]
    return {"placement":[left,right],"original_species_edges":edges,
            "nonempty_edge_subsets_examined":(1<<len(edges))-1,
            "all_one_particle_irreducible_subgraphs":records,
            "proper_ultraviolet_subgraphs":divergent,"proper_forests":forests}


def gaussian_derivation():
    a,B,h=sp.symbols("gaussian_variance barred_mean_squared generating_parameter")
    generating=(1-2*a*h)**(-2)*sp.exp(B*h/(1-2*a*h))
    factors={"bb_metric":a/(1-2*a*h),"hh_metric":a,
             "bb_momentum":(1-2*a*h)**(-2),"bh_momentum":(1-2*a*h)**(-1),
             "hb_momentum":(1-2*a*h)**(-1),"hh_momentum":sp.Integer(1)}
    checked=0
    for (m,block,kind),coeffs in GAUSSIAN.items():
        derivative=sp.expand(sp.diff(generating*factors[block+"_"+kind],h,m).subs(h,0))
        target=sum(c*a**(m+1-j if kind=="metric" else m-j)*B**j for j,c in enumerate(coeffs))
        assert sp.expand(derivative-target)==0
        checked+=1
    return {"independent_generating_function":"(1-2*a*h)^(-2)*exp(bar_mean_squared*h/(1-2*a*h))",
            "all_tensor_moments_checked":checked,
            "full_coefficients":{f"m{m}_{block}_{kind}":v for (m,block,kind),v in GAUSSIAN.items()}}


@lru_cache(None)
def scalar_forest(m,l,kind,r):
    nums=[(0,1),(1,-1),(1,-1)]*r
    dens=[(2,-2)]*r+[(m+2,r),(m+3,-r-2)]
    if kind=="metric":nums += [(l,r+1),(m-l+2,-1),(l+1,-r-1)]
    else:nums += [(l+1,r+1),(m-l+1,-1),(l+2,-r-1)]
    rational,logarithm,euler=GAUGE.gamma_ratio_data(nums,dens,3)
    assert euler==-r-1
    rational*=sp.binomial(2,r)*(-1)**(2-r)/EPSILON**(2-r)
    regular=sp.series(sp.cancel(rational*EPSILON**3),EPSILON,0,4).removeO()
    product=sp.Poly(sp.expand(regular*GAUGE.truncated_exponential(logarithm-(r+1)*EPSILON*LOG,3)),EPSILON)
    answer=sp.expand(sum(product.coeff_monomial(EPSILON**j)*EPSILON**(j-3) for j in range(4)))
    return answer


@lru_cache(None)
def gaussian_forest(m,block,kind,r):
    return sp.expand(sum(c*RATIO**l/sp.Integer(2)**(m+1-l if kind=="metric" else m-l)
                        *scalar_forest(m,l,kind,r) for l,c in enumerate(GAUSSIAN[m,block,kind])))


def placement_forest(left,right,block,kind,r):
    get=lambda m:gaussian_forest(m,block,kind,r)
    if left==2:return sp.expand(4*get(2)-(3 if block[0]=="b" else 1)*get(1))
    if right==2:return sp.expand(4*get(2)-(3 if block[1]=="b" else 1)*get(1))
    return sp.expand(4*get(2)-2*block.count("b")*get(1)+(get(0) if block=="bb" else 0))


def exact_integrals():
    records={};checks=0
    expected={
      "20_bb_metric":(sp.Rational(1,12),sp.Rational(5,72),-sp.Rational(11,108)),
      "20_hh_metric":(sp.Rational(1,9),sp.Rational(5,216),-sp.Rational(367,2592)),
      "11_bb_metric":(sp.Rational(1,12),sp.Rational(1,24),-sp.Rational(7,72)),
      "11_hh_metric":(sp.Rational(1,6),sp.Rational(1,72),-sp.Rational(185,864))}
    for left,right in ((2,0),(1,1),(0,2)):
        for block,kind in (("bb","metric"),("hh","metric"),("bb","momentum"),("bh","momentum"),("hb","momentum"),("hh","momentum")):
            terms=[placement_forest(left,right,block,kind,r) for r in range(3)]
            total=sp.expand(sum(terms));coeff={power:sp.factor(total.coeff(EPSILON,power)) for power in range(-3,1)}
            for power in range(-3,0):
                assert not coeff[power].has(LOG,RATIO)
                if kind=="momentum":assert coeff[power]==0
                checks+=1
            key=f"{left}{right}_{block}_{kind}"
            if key in expected:
                assert tuple(coeff[p] for p in (-3,-2,-1))==expected[key]
            records[key]={"laurent_coefficients":{str(p):str(v) for p,v in coeff.items()},
                          "complete_forest_sum":str(total),"three_forest_groups":[str(v) for v in terms]}
            if left==0:
                previous=records[f"20_{block[::-1]}_{kind}"]["complete_forest_sum"]
                assert sp.expand(total-sp.sympify(previous))==0
                checks+=1
    return records,checks


def certificate():
    original=original_matter_selfenergy_and_sewing()
    census=[original_graph_census(l,2-l) for l in range(3)]
    gaussian=gaussian_derivation()
    print("PASS complete graph census and independent Gaussian moments",flush=True)
    integrals,checks=exact_integrals()
    outer=GAUGE.inherited_outer_contractions()
    outer["inner_selfenergy_normalization"]="the two original gauge-Yukawa Majorana attachments in this certificate"
    finite20=-2*sp.sympify(integrals["20_hh_metric"]["laurent_coefficients"]["-1"])
    finite11=-2*sp.sympify(integrals["11_hh_metric"]["laurent_coefficients"]["-1"])
    assert finite20==sp.Rational(367,1296) and finite11==sp.Rational(185,432)
    return {"schema":"stage30-original-three-loop-matter-source-selfenergy-v1",
       "source":"barlambda^A_dot_a barlambda^B_dot_b",
       "outputs":"Lambda^C_c(p), Lambda^D_d(-p), full original spinors and full continued p",
       "source_total_momentum":0,"p_squared":"positive","coupling_loop_unit":"g^6/(16*pi^2)^3",
       "original_matter_selfenergy":original,"graph_census":census,
       "nonempty_edge_subsets_examined":sum(c["nonempty_edge_subsets_examined"] for c in census),
       "proper_forests":sum(len(c["proper_forests"]) for c in census),
       "original_outer_contractions":outer,"gaussian_derivation":gaussian,
       "full_forest_integrals":integrals,"pole_locality_and_exchange_checks":checks,
       "direct_ordered_colour_factors":{
         "20":"sum_UVxijkl rhoA_i_j*rhoU_j_i*rhoU_k_l*rhoV_l_k*F_VCx*F_BDx",
         "11":"sum_UVxijkl rhoA_i_j*rhoU_j_i*rhoB_k_l*rhoV_l_k*F_UCx*F_VDx",
         "02":"sum_UVxijkl rhoB_i_j*rhoU_j_i*rhoU_k_l*rhoV_l_k*F_ACx*F_VDx"},
       "crossed_order":"minus the direct order with C,c exchanged with D,d",
       "finite_identity_from_closed_hatted_metric_only":{"20_and_02":str(finite20),"11":str(finite11)},
       "scope":"Complete stated three-loop ordinary-source family with two original matter self-energies and strict proper pole subtractions. No assertion that all double matter-trace graphs, restoring insertions, source partners, action-breaking graphs, or physical Q3 have been computed.",
       "all_checks_pass":True}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--check",action="store_true")
    args=parser.parse_args();data=certificate();encoded=json.dumps(data,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==encoded,"matter source self-energy certificate changed"
    else:path.write_text(encoded)
    print(json.dumps({"all_checks_pass":True,"three_original_placements":3,
                      "proper_forests":data["proper_forests"],"edge_subsets":data["nonempty_edge_subsets_examined"],
                      "full_gaussian_moments":data["gaussian_derivation"]["all_tensor_moments_checked"],
                      "pole_locality_and_exchange_checks":data["pole_locality_and_exchange_checks"]},sort_keys=True))


if __name__=="__main__":main()
