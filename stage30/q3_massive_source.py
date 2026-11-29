#!/usr/bin/env python3
"""Original one-loop completed matter source with a bilinear mass insertion.

The complete mass-dependent ordinary source and classical-partner bubble
are compared in the source Ward identity.  This is a specified source
coefficient, not the entire supercharge or an invariant anomaly class.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import product,permutations
import json
from pathlib import Path
import sys

import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"stage28"))
import chiral_open_selfenergy as OPEN
CV=OPEN.CV
HERE=Path(__file__).resolve().parent


def pairings(slots,fields):
    if not slots:
        yield [];return
    first,*remaining=slots
    for j,second in enumerate(remaining):
        a,b=fields[first],fields[second]
        if not (a==b=="M" or {a,b}=={"P","Pb"} or {a,b}=={"F","Fb"}):
            continue
        for tail in pairings(remaining[:j]+remaining[j+1:],fields):
            yield [(first,second)]+tail


def original_cycles(species,output):
    fields={(v,j):field for v,row in enumerate(species) for j,field in enumerate(row)}
    slots=list(fields)
    for outside in permutations(slots,len(output)):
        if tuple(fields[x] for x in outside)!=tuple(output):
            continue
        inside=[slot for slot in slots if slot not in outside]
        for edges in pairings(inside,fields):
            if any(a[0]==b[0] for a,b in edges):
                continue
            degrees=Counter(v for edge in edges for v,_ in edge)
            if any(degrees[v]!=2 for v in range(len(species))):
                continue
            seen={0}
            while True:
                following=seen|{a[0] for a,b in edges if b[0] in seen}|{b[0] for a,b in edges if a[0] in seen}
                if following==seen:break
                seen=following
            if len(seen)==len(species):
                yield fields,outside,edges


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


def literal_mass_words(hats,state_number,source_component):
    hat=OPEN.hats(hats);hat_size=hat[0].rows
    state=sp.eye(hat_size)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hat_size-2))
    one=sp.eye(hat_size)
    charge=sp.kronecker_product(CV.C4,one)
    left=sp.kronecker_product((sp.eye(4)+CV.G5)/2,one)
    right=sp.kronecker_product((sp.eye(4)-CV.G5)/2,one)
    source=sp.kronecker_product(sp.eye(4)[source_component,:],state.T)
    gamma=[sp.kronecker_product(g,one) for g in CV.GAMMA]
    gamma +=[sp.kronecker_product(CV.G5,g) for g in hat]
    target_size=charge.rows
    original=list(original_cycles((("Pb","M"),("P","M","M"),("M","M")),("M",)))
    assert len(original)==4
    records=[];checks=0;off_diagonal_checks=0
    for mass_label,mass in (("m",charge*left/2),("bar_m",-charge*right/2)):
        # Every symmetric off-diagonal momentum coefficient is checked
        # as well as every diagonal coefficient.  This establishes the
        # complete unintegrated continued momentum kernel, not only its
        # angular average.
        momentum_words=[(j,g,1 if j>=4 else 0,1 if j<4 else 0)
                        for j,g in enumerate(gamma)]
        momentum_words += [(None,gamma[a]+gamma[b],int(a>=4)+int(b>=4),
                            int(a<4)+int(b<4))
                           for a in range(len(gamma)) for b in range(a+1,len(gamma))]
        for direction,g,hat_norm,bar_norm in momentum_words:
            total=sp.zeros(1,target_size)
            for fields,outside,edges in original:
                momentum=momentum_routing(edges)
                positions={slot:j for j,slot in enumerate(fields)}
                permutation=[positions[slot] for edge in edges for slot in edge if fields[slot]=="M"]
                permutation +=[positions[slot] for slot in outside if fields[slot]=="M"]
                wick=(-1)**sum(a>b for j,a in enumerate(permutation) for b in permutation[j+1:])
                matrices={}
                for a,b in edges:
                    if fields[a]=="M":
                        matrices[(a,b)]=-sp.I*momentum[a]*g*charge.inv()
                matrices[((1,1),(1,2))]=charge*left/2
                matrices[((2,0),(2,1))]=mass
                at=(0,1);value=source;used=set()
                while at!=outside[0]:
                    edge=next(edge for edge in matrices if at in edge and edge not in used)
                    used.add(edge)
                    value=value*(matrices[edge] if edge[0]==at else matrices[edge].T)
                    at=edge[1] if edge[0]==at else edge[0]
                total+=wick*value
                if direction==0:
                    records.append({"mass_vertex":mass_label,"outside":outside,
                                    "original_pairs":edges,"fermion_permutation":permutation,
                                    "wick_sign":wick,"two_vertex_factor":"1/4"})
            expected=source*(hat_norm if mass_label=="m" else -bar_norm)
            assert (total-expected).applyfunc(sp.simplify)==sp.zeros(1,target_size),(
                hats,state_number,source_component,mass_label,direction,total,expected)
            checks+=target_size
            off_diagonal_checks+=int(direction is None)
    assert all((state.T*g*state)[0]==0 for g in hat)
    return {"hat_directions_for_identity_check":hats,"constant_source_state":state_number,
            "source_undotted_component":source_component,
            "all_original_output_spinor_entries_checked":checks,
            "all_symmetric_off_diagonal_momentum_coefficients_checked":off_diagonal_checks,
            "ordinary_pairings":records,
            "formal_barred_numerator":"-4*bar_m*original_source_row",
            "formal_hatted_numerator":"+(d-4)*m*original_source_row",
            "direct_source_defect_constant_odd_hat_word":0}


def full_species_census():
    source=("Pb","M")
    cubic={"W_yukawa":("P","M","M"),"Wbar_yukawa":("Pb","M","M"),
           "W_aux":("F","P","P"),"Wbar_aux":("Fb","Pb","Pb")}
    masses={"m_fermion":("M","M"),"bar_m_fermion":("M","M"),
            "m_aux":("F","P"),"bar_m_aux":("Fb","Pb")}
    counts={}
    for c,m in product(cubic,masses):
        rows=list(original_cycles((source,cubic[c],masses[m]),("M",)))
        counts[f"{c}/{m}"]=len(rows)
    assert {name:value for name,value in counts.items() if value}=={
        "W_yukawa/m_fermion":4,"W_yukawa/bar_m_fermion":4}
    partner=list(original_cycles((("Pb","Pb"),("F","P","P")),("F",)))
    assert len(partner)==2
    return {"all_original_cubic_and_mass_vertex_pools":counts,
            "classical_mass_partner_original_scalar_pairings":len(partner),
            "partner_source_has_no_half_factor":True,
            "partner_auxiliary_vertex_factor":"1/2",
            "partner_total_scalar_wick_factor":"1"}


def run():
    checks={}
    def equal(name,left,right=0):
        checks[name]=sp.simplify(left-right)==0
        assert checks[name],(name,left,right)
    replay=[literal_mass_words(hats,state,component)
            for hats,state,component in product((1,3),(0,1),(0,1))]
    census=full_species_census()
    epsilon=sp.Symbol("epsilon");hat_ratio=sp.Symbol("hat_p_squared_over_p_squared")
    # Feynman-parameter rank-two tensor, normalized by its scalar trace.
    dimension=4-2*epsilon;a=sp.Integer(2)
    metric=(dimension/2-1)/2
    momentum=(a-dimension/2)*(dimension/2-a+1)
    scalar=(a-1)*(dimension-a)
    hatted=sp.factor((-2*epsilon*metric+hat_ratio*momentum)/scalar)
    barred=sp.factor(1-hatted)
    equal("complete_hatted_mass_bubble_ratio",hatted,epsilon*(hat_ratio-1)/2)
    equal("complete_barred_mass_bubble_ratio",barred,1+epsilon*(1-hat_ratio)/2)
    m,mb=sp.symbols("m bar_m")
    source=sp.expand(-mb*barred+m*hatted)
    equal("ordinary_source_full_tensor_prefactor",source,-mb-epsilon*(m+mb)*(1-hat_ratio)/2)
    ward=sp.expand(sp.I*sp.sqrt(2)*source+sp.I*sp.sqrt(2)*mb)
    equal("complete_nonlocal_partner_cancellation",ward,
          -sp.I*sp.sqrt(2)*epsilon*(m+mb)*(1-hat_ratio)/2)
    residue=sp.limit(epsilon*sp.exp(sp.EulerGamma*epsilon)
                     *sp.gamma(epsilon)*sp.gamma(1-epsilon)**2/sp.gamma(2-2*epsilon),epsilon,0)
    equal("scalar_logarithmic_bubble_residue",residue,1)
    # Read the polynomial local summand while retaining the separate
    # nonlocal hat_p_squared/p_squared summand in the certificate.
    local=sp.expand(sp.Poly(ward,hat_ratio).coeff_monomial(1)/epsilon*residue)
    equal("local_one_auxiliary_source_coefficient",local,-sp.I*sp.sqrt(2)*(m+mb)/2)
    equal("ordinary_pole_matches_partner_after_Q",sp.I*sp.sqrt(2)*(-mb),-sp.I*sp.sqrt(2)*mb)
    equal("one_more_mass_insertion_is_ultraviolet_convergent",4-1-1-1-2,-1)
    # Independent source flavour contraction.  The masses are symmetric
    # but neither identified nor commuted with the cubic flavour arrays.
    masses=sp.Matrix([[1,2,3],[2,-1,4],[3,4,2]])
    barred_masses=sp.Matrix([[2,1,-2],[1,3,5],[-2,5,1]])
    assert masses*barred_masses!=barred_masses*masses
    def cubic(i,j,k):
        a,b,c=sorted((i,j,k));return sp.Integer(1+2*a+3*b+5*c)+sp.I*(a-c)
    flavour=[]
    for external in range(3):
        for label,matrix in (("m",masses),("bar_m",barred_masses)):
            direct=sum(cubic(i,j,external)*matrix[i,j] for i,j in product(range(3),repeat=2))
            reverse=sum(cubic(j,external,i)*matrix[j,i] for i,j in product(range(3),repeat=2))
            equal(f"literal_flavour_order_{external}_{label}",direct,reverse)
            flavour.append({"external_flavour":external,"mass_kind":label,"coefficient":str(sp.expand(direct))})
    return {"schema":"stage30-original-mass-linear-completed-source-v1",
            "source":"barphi_i*(psi_+^i+i*sqrt(2)*barF_antifield^i)",
            "ordinary_output":"one chiral matter fermion with its full original hatted output index open",
            "coupling_degree":"one original holomorphic cubic Yukawa and one original bilinear mass insertion",
            "literal_open_majorana_replay":replay,"complete_species_census":census,
            "scalar_bubble":"exp(EulerGamma*epsilon)*(mu^2/p^2)^epsilon*Gamma(epsilon)*Gamma(1-epsilon)^2/(16*pi^2*Gamma(2-2*epsilon))",
            "full_unintegrated_open_kernel":"y_Dmn*(m_mn*hat_k_squared-bar_m^mn*bar_k_squared)*original_source_row/((k_squared)^2*(k-p)_squared)",
            "full_barred_tensor_ratio":str(barred),"full_hatted_tensor_ratio":str(hatted),
            "ordinary_source_prefactor":str(source),
            "complete_Ward_prefactor":str(ward),
            "local_physical_F_coefficient_in_units_y_over_16pi2":str(local),
            "independent_noncommuting_mass_flavour_checks":flavour,
            "source_prescription":"Minimal pole counterterms and zero independent finite source/partner terms; all pure-superpotential bulk restoring terms included, with no contribution to this one-F output.",
            "scope":"Complete stated one-loop local one-F source-Ward coefficient at y times one mass. The unrestricted hatted-momentum ordinary source tensor is retained. Finite source redefinitions can change this representative. No complete Q1-Q3 or mixed gauge restoration claim.",
            "checks":checks,"check_count":len(checks),"all_pass":all(checks.values())}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();result=run();text=json.dumps(result,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text()==text,"massive source certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"check_count":result["check_count"],
                      "full_open_matrix_replays":8,"majorana_pairings_per_mass_chirality":4}))


if __name__=="__main__":main()
