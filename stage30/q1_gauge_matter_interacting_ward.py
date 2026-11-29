#!/usr/bin/env python3
"""Original one-loop interacting F/Psi/vector supersymmetry Ward channel.

Enumerates the complete original field and auxiliary-antifield triangles,
checks their local Majorana cancellation before integration, and evaluates
both surviving original action-breaking triangles with full open tensors.
No covariantization of a two-point result is used to obtain a coefficient.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import q1_gauge_matter_source as ORIGINAL
OPEN,CV=ORIGINAL.OPEN,ORIGINAL.CV


def sign(order):
    return (-1)**sum(a>b for j,a in enumerate(order) for b in order[j+1:])


def graph_key(row,mapping=None):
    mapping=mapping or {}
    transform=lambda slot:mapping.get(slot,slot)
    return (tuple(sorted(transform(x) for x in row["external_slots"])),
            tuple(sorted(tuple(sorted((transform(a),transform(b)))) for a,b in row["internal_pairs"])))


def census():
    cubic={"LV":("L","V","L"),"VVV":("V","V","V"),
           "ghost":("cb","V","c"),"MV":("M","V","M"),
           "SV":("Pb","V","P"),"Y":("M","L","Pb"),
           "Ybar":("M","L","P"),"DS":("Pb","D","P")}
    quartic={"VVVV":("V","V","V","V"),"PVVP":("Pb","V","V","P")}
    af={"derivative":("M","V","FbA"),"nonlinear":("L","Pb","FbA"),
        "gauge":("c","Fb","FbA")}
    ordinary={"/".join(names):list(ORIGINAL.cycles(tuple(cubic[n] for n in names),("M","M","V")))
              for names in combinations_with_replacement(cubic,3)}
    nonzero={name:len(rows) for name,rows in ordinary.items() if rows}
    assert nonzero=={"LV/Y/Ybar":2,"VVV/MV/MV":24,"MV/MV/MV":24,"SV/Y/Ybar":1},nonzero
    auxiliary={name+"/"+"/".join(names):list(ORIGINAL.cycles((vertex,)+tuple(cubic[n] for n in names),("FbA","M","V")))
               for name,vertex in af.items() for names in combinations_with_replacement(cubic,2)}
    auxiliary_nonzero={name:len(rows) for name,rows in auxiliary.items() if rows}
    assert auxiliary_nonzero=={"derivative/VVV/MV":12,"derivative/MV/MV":8,
                               "nonlinear/LV/Ybar":2,"nonlinear/SV/Ybar":1},auxiliary_nonzero
    ordinary_quartic={a+"/"+b:list(ORIGINAL.cycles((av,bv),("M","M","V")))
                      for a,av in cubic.items() for b,bv in quartic.items()}
    auxiliary_quartic={a+"/"+b:list(ORIGINAL.cycles((av,bv),("FbA","M","V")))
                       for a,av in af.items() for b,bv in quartic.items()}
    mixing={"/".join(names):list(ORIGINAL.cycles((af["gauge"],)+tuple(cubic[n] for n in names)+(("cb","L"),),("FbA","M","V")))
            for names in combinations_with_replacement(cubic,2)}
    mixing_quartic={name:list(ORIGINAL.cycles((af["gauge"],vertex,("cb","L")),("FbA","M","V")))
                    for name,vertex in quartic.items()}
    assert not any(ordinary_quartic.values())
    assert not any(auxiliary_quartic.values())
    assert not any(mixing.values())
    assert not any(mixing_quartic.values())
    defect=("F","V","M")
    breaking={"/".join(names):list(ORIGINAL.cycles((defect,)+tuple(cubic[n] for n in names),("F","M","V")))
              for names in combinations_with_replacement(cubic,2)}
    assert {name:len(rows) for name,rows in breaking.items() if rows}=={"VVV/MV":12,"MV/MV":8}
    breaking_quartic={name:list(ORIGINAL.cycles((defect,vertex),("F","M","V")))
                      for name,vertex in quartic.items()}
    assert not any(breaking_quartic.values())
    return {"all_120_unordered_original_field_cubic_pools":ordinary,
            "all_108_original_auxiliary_antifield_cubic_pools":auxiliary,
            "all_16_original_field_quartic_pools":ordinary_quartic,
            "all_6_original_auxiliary_antifield_quartic_pools":auxiliary_quartic,
            "all_36_original_gauge_antifield_rigid_mixing_pools":mixing,
            "all_2_original_gauge_antifield_quartic_rigid_mixing_pools":mixing_quartic,
            "all_36_original_breaking_cubic_pools":breaking,
            "all_2_original_breaking_quartic_pools":breaking_quartic,
            "nonzero_field_triangle_counts":nonzero,"nonzero_antifield_triangle_counts":auxiliary_nonzero}


def marked_graph_map():
    records=[]
    for vertices,expected_multiplicity in (
        ((("M","V","M"),)*3,6),
        ((("M","V","M"),("M","V","M"),("V","V","V")),4)):
        original=list(ORIGINAL.cycles(vertices,("M","M","V")))
        target_vertices=(("F","V","M"),("M","V","M"),vertices[2])
        if len(set(vertices))==1:target_vertices=(("F","V","M"),("M","V","M"),("M","V","M"))
        target=list(ORIGINAL.cycles(target_vertices,("F","M","V")))
        obtained=Counter()
        for row in original:
            for external in row["external_slots"]:
                if vertices[external[0]][external[1]]!="M":continue
                marked=external[0]
                others=[v for v in range(3) if v!=marked]
                others.sort(key=lambda v:vertices[v]!=("M","V","M"))
                mapping={external:(0,0),(marked,1):(0,1),(marked,2-external[1]):(0,2)}
                for new,old in enumerate(others,1):
                    mapping.update({(old,j):(new,j) for j in range(3)})
                obtained[graph_key(row,mapping)]+=1
        assert obtained==Counter({graph_key(row):expected_multiplicity for row in target})
        records.append({"ordinary_vertices":vertices,"ordinary_triangles":len(original),
                        "marked_original_fermion_legs":sum(obtained.values()),
                        "surviving_defect_triangles":len(target),
                        "original_marked_graph_multiplicity":expected_multiplicity,
                        "full_pairing_map_checked":True})
    for remaining in (("L","V","L"),("Pb","V","P")):
        original_vertices=(remaining,("M","L","Pb"),("M","L","P"))
        ordinary=list(ORIGINAL.cycles(original_vertices,("M","M","V")))
        antifield_vertices=(("L","Pb","FbA"),remaining,("M","L","P"))
        auxiliary=list(ORIGINAL.cycles(antifield_vertices,("FbA","M","V")))
        original_map={(1,j):(0,j) for j in range(3)}
        original_map.update({(0,j):(1,j) for j in range(3)})
        auxiliary_map={(0,0):(0,1),(0,1):(0,2),(0,2):(0,0)}
        assert Counter(graph_key(row,original_map) for row in ordinary)==Counter(graph_key(row,auxiliary_map) for row in auxiliary)
        records.append({"ordinary_vertices":original_vertices,
                        "ordinary_holomorphic_F_marked_triangles":len(ordinary),
                        "original_nonlinear_antifield_partners":len(auxiliary),
                        "full_pairing_map_checked":True,
                        "anti_Yukawa_external_F_variation":"identically zero by the original open Xi and chiral matrix"})
    return records


def literal_defect_attachments():
    result={}
    vertices=(("F","V","M"),("M","V","M"),("M","V","M"))
    rows=list(ORIGINAL.cycles(vertices,("F","M","V")))
    records=[];coefficient=0
    odd=[(v,j) for v,row in enumerate(vertices) for j,f in enumerate(row) if f=="M"]
    positions={slot:j for j,slot in enumerate(odd)}
    for row in rows:
        neighbours={a:b for pair in row["internal_pairs"] for a,b in (pair,pair[::-1])}
        first=neighbours[(0,2)];first_exit=(first[0],2-first[1]);second=neighbours[first_exit]
        outside=(second[0],2-second[1])
        order=[positions[x] for x in ((0,2),first,first_exit,second,outside)]
        wick=sign(order)
        transposes=int(first[1]==2)+int(second[1]==2)
        factor=sp.Rational(1,8)*wick*(-1)**transposes
        coefficient+=factor
        records.append({"original_pairs":row["internal_pairs"],"external_slots":row["external_slots"],
                        "ordered_original_fermion_contractions":order,"Wick_sign":wick,
                        "antisymmetric_Majorana_vertex_transposes":transposes,
                        "expansion_factorial":"1/2!","two_original_Majorana_factors":"(1/2)^2",
                        "coefficient_before_original_propagator_phases":str(factor)})
    assert coefficient==1
    result["two_matter_vector_vertices"]=records

    vertices=(("F","V","M"),("M","V","M"),("V","V","V"))
    rows=list(ORIGINAL.cycles(vertices,("F","M","V")))
    records=[];sums=Counter()
    for row in rows:
        neighbours={a:b for pair in row["internal_pairs"] for a,b in (pair,pair[::-1])}
        entry=neighbours[(0,2)];external=(1,2-entry[1])
        odd=[(0,2),(1,0),(1,2)];positions={slot:j for j,slot in enumerate(odd)}
        order=[positions[(0,2)],positions[entry],positions[external]]
        wick=sign(order);transpose=int(entry[1]==2)
        Bslot=neighbours[(0,1)][1];Cslot=neighbours[(1,1)][1]
        Aslot=next(slot[1] for slot in row["external_slots"] if slot[0]==2)
        roles=[None]*3
        roles[Bslot]="B";roles[Cslot]="C";roles[Aslot]="A"
        factor=sp.Rational(1,2)*wick*(-1)**transpose
        sums[tuple(roles)]+=factor
        records.append({"original_pairs":row["internal_pairs"],"external_slots":row["external_slots"],
                        "ordered_original_fermion_contractions":order,"Wick_sign":wick,
                        "antisymmetric_Majorana_vertex_transposes":transpose,
                        "three_vector_original_slot_roles":roles,
                        "original_Majorana_factor":"1/2",
                        "coefficient_before_original_propagator_and_action_phases":str(factor)})
    assert len(sums)==6 and all(value==1 for value in sums.values())
    result["matter_vector_and_three_vector"]=records
    return result


def three_vector_literal_tensor():
    # Original ordered action is -i F_xyz delta_(slot0,slot2)
    # p(slot0)_(slot1). Internal B momentum k-q, C momentum -k,
    # external A momentum q. Keep the canonical colour F_BCA.
    moment={"B":{"k":1,"q":-1},"C":{"k":-1},"A":{"q":1}}
    actual=Counter();records=[]
    for roles in permutations(("B","C","A")):
        parity=sign([("B","C","A").index(x) for x in roles])
        for momentum,value in moment[roles[0]].items():
            actual[(tuple(sorted((roles[0],roles[2]))),roles[1],momentum)]+=parity*value
        records.append({"original_slots":roles,"original_colour_sign_relative_to_F_BCA":parity,
                        "derivative_momentum":moment[roles[0]],
                        "metric_slots":[roles[0],roles[2]],"derivative_index_slot":roles[1]})
    expected={(("A","B"),"C","k"):1,(("A","B"),"C","q"):-2,
              (("B","C"),"A","k"):-2,(("B","C"),"A","q"):1,
              (("A","C"),"B","k"):1,(("A","C"),"B","q"):1}
    assert dict(actual)==expected
    return records


def original_vertex_polynomials():
    """Exact original angular sums for each independent flavour word.

    The external vector is barred in this finite-counterterm calculation.
    Both internal Lorentz indices still range over the continued space.
    The full hatted-vector coefficients are separately retained below.
    """
    n=sp.Symbol("number_of_hat_directions")
    matter={"ordinary":{},"auxiliary_antifield":{}}
    three={"ordinary":{},"auxiliary_antifield":{}}
    for mode in matter:
        for x,y,z in product((0,1),repeat=3):
            value=sp.Integer(0)
            for m_hat,mu_hat in product((False,True),repeat=2):
                if z and m_hat:continue
                if mode=="ordinary" and x and m_hat:continue
                eta_m=1 if m_hat else -1
                eta_mu=1 if mu_hat else -1
                angular=(n if m_hat else 2)*(n if mu_hat else 2)
                value+=angular*eta_m**x*(-eta_m*eta_mu)**y*(-1)**z
            matter[mode][(x,y,z)]=sp.expand(value)
        for x,y in product((0,1),repeat=2):
            value=sp.Integer(0)
            # Original three-vector term delta_(m,alpha)*k_beta:
            # m=alpha is barred, while beta still runs in all directions.
            for beta_hat in (False,True):
                if y and beta_hat:continue
                value+=-(n if beta_hat else 4)*(-1)**(x+y)
            # Original term delta_(beta,alpha)*k_m, beta=alpha barred.
            for m_hat in (False,True):
                if mode=="ordinary" and x and m_hat:continue
                value+=-(n if m_hat else 4)*(1 if m_hat else -1)**x*(-1)**y
            # Original term -2 delta_(m,beta)*k_alpha.
            for m_hat in (False,True):
                if y and m_hat:continue
                if mode=="ordinary" and x and m_hat:continue
                value+=-2*(n if m_hat else 2)*(1 if m_hat else -1)**x*(-1)**y
            three[mode][(x,y)]=sp.expand(value)
    return n,matter,three


def replay(hats,state_number):
    hat=OPEN.hats(hats);hs=hat[0].rows
    state=sp.eye(hs)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hs-2))
    charge=sp.kronecker_product(CV.C4,sp.eye(hs))
    gamma=[sp.kronecker_product(g,sp.eye(hs)) for g in CV.GAMMA]+[sp.kronecker_product(CV.G5,g) for g in hat]
    g5=sp.kronecker_product(CV.G5,sp.eye(hs));xi=sp.kronecker_product(CV.XI4,state)
    row=xi.T*charge;size=charge.rows
    left=(sp.eye(size)+g5)/2;right=(sp.eye(size)-g5)/2
    rho=sp.Matrix(2,2,sp.symbols("r00 r01 r10 r11"));v,a=(rho-rho.T)/2,(rho+rho.T)/2
    identity=sp.eye(2);fullcharge=sp.kronecker_product(charge,identity)
    fullG=sp.kronecker_product(sp.eye(size),v)+sp.kronecker_product(g5,a)
    qpsi=sp.kronecker_product(-sp.I*sp.sqrt(2)*xi.T,identity)
    entries=0;rows=[]
    n,original_matter,original_three=original_vertex_polynomials()
    for alpha,g in enumerate(gamma):
        actualG=fullG if alpha<4 else sp.kronecker_product(sp.eye(size),v)
        original_action_vertex=sp.kronecker_product(charge*g,identity)*actualG
        assert (original_action_vertex+original_action_vertex.T).applyfunc(sp.expand)==sp.zeros(size*2)
        original_auxiliary_vertex=sp.I*sp.sqrt(2)*sp.kronecker_product(row*g,identity)*fullG
        direct=(qpsi*original_action_vertex+original_auxiliary_vertex).applyfunc(sp.expand)
        target=sp.zeros(2,size*2) if alpha<4 else sp.I*sp.sqrt(2)*sp.kronecker_product(row*g,a)
        assert (direct-target).applyfunc(sp.expand)==sp.zeros(2,size*2)
        entries+=size*size*4+size*8
    for scalar in range(2):
        hol=-sp.sqrt(2)*sp.kronecker_product(charge*left,rho[scalar,:].T)
        anti=-sp.sqrt(2)*sp.kronecker_product(charge*right,rho[:,scalar])
        nonlinear=-2*sp.I*rho[scalar,:].T*row
        assert (qpsi*hol+nonlinear).applyfunc(sp.expand)==sp.zeros(2,size)
        assert (qpsi*anti).applyfunc(sp.expand)==sp.zeros(2,size)
        entries+=4*size

    # Each independent noncommuting colour word is checked separately;
    # no relation between different flavour orderings is assumed.
    for alpha,g in enumerate(gamma):
        matter_vector=sp.zeros(1,size);matter_axial=sp.zeros(1,size)
        for m in range(4,len(gamma)):
            for mu in range(len(gamma)):
                matter_vector+=row*gamma[m]*gamma[mu]*g*gamma[mu]*gamma[m]
                if alpha<4:matter_axial+=row*gamma[m]*gamma[mu]*g*g5*gamma[mu]*gamma[m]
        expected_vector=(hats*(hats+2) if alpha<4 else hats*hats-4)*row*g
        expected_axial=-hats*(hats-2)*row*g if alpha<4 else sp.zeros(1,size)
        assert matter_vector==expected_vector
        assert matter_axial==expected_axial

        vector_three=sp.zeros(1,size);axial_three=sp.zeros(1,size)
        for m,beta,mu in product(range(4,len(gamma)),range(len(gamma)),range(len(gamma))):
            # The actual sum of the six original three-vector entries,
            # already checked with nonzero k and q above, at its UV degree.
            tensor=int(m==alpha)*int(mu==beta)-2*int(m==beta)*int(mu==alpha)+int(beta==alpha)*int(mu==m)
            if not tensor:continue
            vector_three+=tensor*row*gamma[m]*gamma[mu]*gamma[beta]
            if beta<4:axial_three+=tensor*row*gamma[m]*gamma[mu]*gamma[beta]*g5
        assert vector_three==(-3*hats if alpha<4 else -4*hats)*row*g
        assert axial_three==(hats if alpha<4 else -4)*row*g
        # The full Clifford contractions establish these polynomials
        # directly; values at one and three hats are not used for fitting.
        sandwich=sum((gmu*g*gmu for gmu in gamma),sp.zeros(size))
        assert sandwich==(hats+2)*g
        hatsandwich=sum((gmu*g*gmu for gmu in gamma[4:]),sp.zeros(size))
        assert hatsandwich==(hats if alpha<4 else hats-2)*g
        if alpha<4:
            axial_sandwich=sum((gmu*g*g5*gmu for gmu in gamma),sp.zeros(size))
            assert axial_sandwich==(hats-2)*g*g5
            # Calculate both original vertices separately. Their finite
            # remainders are not deduced from the desired Ward sum.
            for mode in ("ordinary","auxiliary_antifield"):
                for x,y,z in product((0,1),repeat=3):
                    direct=sp.zeros(1,size)
                    for m,mu in product(range(len(gamma)),repeat=2):
                        if z and m>=4:continue
                        if mode=="ordinary" and x and m>=4:continue
                        direct+=row*gamma[m]*(g5 if x else sp.eye(size))*gamma[mu]*g*(g5 if y else sp.eye(size))*gamma[mu]*gamma[m]*(g5 if z else sp.eye(size))
                    expected=original_matter[mode][(x,y,z)].subs(n,hats)*row*g
                    assert direct==expected
                    entries+=size
                for x,y in product((0,1),repeat=2):
                    direct=sp.zeros(1,size)
                    for m,beta,mu in product(range(len(gamma)),repeat=3):
                        if mode=="ordinary" and x and m>=4:continue
                        if y and beta>=4:continue
                        tensor=int(m==alpha)*int(mu==beta)-2*int(m==beta)*int(mu==alpha)+int(beta==alpha)*int(mu==m)
                        if tensor:
                            direct+=tensor*row*gamma[m]*(g5 if x else sp.eye(size))*gamma[mu]*gamma[beta]*(g5 if y else sp.eye(size))
                    expected=original_three[mode][(x,y)].subs(n,hats)*row*g
                    assert direct==expected
                    entries+=size
        entries+=4*size+3*size*size
        rows.append({"external_vector_direction":alpha,"external_vector_type":"barred" if alpha<4 else "hatted",
                     "matter_colour_axialB_vectorA_vectorB":[str(x) for x in matter_vector],
                     "matter_colour_axialB_axialA_vectorB":[str(x) for x in matter_axial],
                     "three_vector_colour_axialB_vectorC":[str(x) for x in vector_three],
                     "three_vector_colour_axialB_axialC":[str(x) for x in axial_three]})
    return {"hat_directions":hats,"original_constant_spinor_state":state_number,
            "all_open_matrix_entries_checked":entries,"full_open_word_coefficients":rows}


def interacting_normalization():
    n,matter,three=original_vertex_polynomials()
    result={};ordinary_field_coefficients={}
    for family,polynomials in (("two_matter_vector_vertices",matter),("three_vector_vertex",three)):
        records=[];ordinary_field_coefficients[family]={}
        for word in polynomials["ordinary"]:
            # These are local normalization polynomials, not amplitudes
            # computed in a second regulator. They extend the explicitly
            # declared (2+n) common two-point normalization.
            common=((n+2)**2 if len(word)==3 else -4*(n+3))*(-1)**sum(word)
            ordinary=polynomials["ordinary"][word]
            auxiliary=polynomials["auxiliary_antifield"][word]
            assert ordinary.subs(n,0)==common.subs(n,0)
            assert auxiliary.subs(n,0)==common.subs(n,0)
            ordinary_difference=sp.diff(ordinary-common,n).subs(n,0)
            auxiliary_difference=sp.diff(auxiliary-common,n).subs(n,0)
            raw=(sp.diff(auxiliary-ordinary,n).subs(n,0))/2
            field_counterterm=ordinary_difference/2
            auxiliary_counterterm=-auxiliary_difference/2
            assert raw+field_counterterm+auxiliary_counterterm==0
            ordinary_field_coefficients[family][word]=ordinary_difference*(-1)**sum(word)
            records.append({"ordered_flavour_types":["axial" if bit else "vector" for bit in word],
                            "original_ordinary_polynomial":str(ordinary),
                            "original_auxiliary_antifield_polynomial":str(auxiliary),
                            "prescribed_common_local_normalization_polynomial":str(common),
                            "ordinary_difference_linear_in_n":str(ordinary_difference),
                            "auxiliary_difference_linear_in_n":str(auxiliary_difference),
                            "raw_Ward_finite_in_units_i_sqrt2_g3_over_16pi2":str(raw),
                            "ordinary_finite_counterterm_Ward_in_same_units":str(field_counterterm),
                            "auxiliary_finite_counterterm_Ward_in_same_units":str(auxiliary_counterterm),
                            "complete_local_Ward_sum":"0"})
        result[family]=records

    # Verify that the full ordinary restoring vertex is a legitimate
    # original Majorana bilinear, rather than only a selected QPsi row.
    a=sp.Matrix(2,2,sp.symbols("a00 a01 a10 a11"))
    b=sp.Matrix(2,2,sp.symbols("b00 b01 b10 b11"))
    c=sp.Matrix(2,2,sp.symbols("c00 c01 c10 c11"))
    a_types=((a-a.T)/2,(a+a.T)/2)
    b_types=((b-b.T)/2,(b+b.T)/2)
    c_types=((c-c.T)/2,(c+c.T)/2)
    parity_matrices=[]
    for parity in (0,1):
        line=sp.zeros(2);three_part=sp.zeros(2)
        for word,coefficient in ordinary_field_coefficients["two_matter_vector_vertices"].items():
            if sum(word)%2==parity:
                line+=coefficient*b_types[word[0]]*a_types[word[1]]*b_types[word[2]]
        for word,coefficient in ordinary_field_coefficients["three_vector_vertex"].items():
            if sum(word)%2==parity:
                # The original F_BCA is antisymmetric in B,C.
                three_part+=coefficient*(b_types[word[0]]*c_types[word[1]]
                                         -c_types[word[0]]*b_types[word[1]])/2
        for matrix in (line,three_part):
            assert (matrix.T-(-1 if parity==0 else 1)*matrix).applyfunc(sp.expand)==sp.zeros(2)
        parity_matrices.append({"number_of_original_gamma5_factors_mod_two":parity,
                                "required_flavour_transpose_sign":-1 if parity==0 else 1,
                                "both_full_noncommuting_Majorana_bilinears_checked":True})
    return {"explicit_original_vertex_coefficients":result,
            "full_Majorana_action_checks":parity_matrices,
            "ordinary_action_counterterm":"-g^3/[4(16pi^2)] V_A^baralpha Psi^T C_d gamma_baralpha sum_words [(-1)^(number of axial factors) * (ordinary_difference_linear_in_n) * gamma5^(number of axial factors) * ordered_flavour_word] Psi; add the original F_BCA to the two-letter three-vector family",
            "auxiliary_antifield_counterterm":"-i sqrt(2)g^3/[2(16pi^2)] V_A^baralpha Xi^T C_d gamma_baralpha sum_words [(auxiliary_difference_linear_in_n)*ordered_flavour_word] Psi barF-antifield, with the original flavour indices in the displayed row order; add F_BCA to the two-letter family",
            "explicit_scope":"This is an explicitly specified local extension of the previously tested two-point normalization. The two original finite vertex remainders are separately calculated, and the full ordinary counterterm satisfies original Majorana antisymmetry. Their barred local F/Psi/vector Ward sum is checked word by word. The ordinary gauge-BRST three-point conditions have not yet been checked for this extension, and the retained hatted-output kernels are not asserted to vanish."}


def finite_coefficients():
    e,n=sp.symbols("epsilon number_of_hat_directions")
    polynomials={"matter_barred_vectorA":n*(n+2),"matter_barred_axialA":-n*(n-2),
                 "matter_hatted_vectorA":n*n-4,"three_vector_barred_vectorC":-3*n,
                 "three_vector_barred_axialC":n,"three_vector_hatted_vectorC":-4*n,
                 "three_vector_hatted_axialC":-4}
    result={}
    for name,p in polynomials.items():
        # Every displayed chain has original phase -i sqrt(2).  The
        # logarithmic rank-two triangle supplies Gamma(epsilon)/4.
        p=sp.sympify(p)
        pole=-p.subs(n,0)/4
        finite=sp.simplify(sp.limit(-(p.subs(n,-2*e)-p.subs(n,0))*sp.gamma(e)/4,e,0))
        result[name]={"full_original_angular_polynomial":str(p),
                      "pole_in_units_i_sqrt2_g3_over_16pi2":str(pole),
                      "finite_evanescent_remainder_in_same_units":str(finite)}
    assert [result[name]["finite_evanescent_remainder_in_same_units"] for name in polynomials]==[
        "1","1","0","-3/2","1/2","-2","0"]
    return result


def noncommuting_control():
    rho=[-sp.I*g/2 for g in CV.SIG[1:]]
    v=[(r-r.T)/2 for r in rho];a=[(r+r.T)/2 for r in rho]
    values=[]
    for A in range(3):
        line=sum((a[B]*rho[A]*v[B] for B in range(3)),sp.zeros(2))
        three=sum((sp.LeviCivita(B,C,A)*a[B]*(a[C]-3*v[C])/2
                   for B,C in product(range(3),repeat=2)),sp.zeros(2))
        expected=(-sp.Rational(3,4) if A in (0,2) else sp.Rational(1,2))*rho[A]
        assert (line+three-expected).applyfunc(sp.simplify)==sp.zeros(2)
        values.append({"external_generator":A,"complete_barred_local_matrix":[str(x) for x in line+three],
                       "ratio_to_original_generator":str(-sp.Rational(3,4) if A in (0,2) else sp.Rational(1,2))})
    return values


def run():
    original_census=census()
    replays=[replay(hats,state) for hats,state in product((1,3),(0,1))]
    return {
        "schema":"stage30-original-interacting-F-Psi-vector-Ward-v1",
        "coupling_scope":"one loop g^3, W=0, complete original F(-p-q), Psi(p), vector V_A^alpha(q) Ward channel",
        "original_vector_propagator":"+delta_MN/k^2 throughout",
        "original_census":original_census,"marked_original_field_graph_map":marked_graph_map(),
        "literal_surviving_action_breaking_attachments":literal_defect_attachments(),
        "literal_original_three_vector_terms":three_vector_literal_tensor(),
        "full_open_replays":replays,"exact_angular_and_finite_coefficients":finite_coefficients(),
        "original_local_vertex_cancellation":"QPsi|F acting on the original Majorana matter/vector vertex plus the original barF-antifield/vector/matter vertex equals +i sqrt(2)g F V_hat_B^m Xi^T C_d gamma_hat_m rho_B^axial Psi. The two original holomorphic gauge-Yukawa and nonlinear barF-antifield vertices cancel on every open entry; the antiholomorphic gauge-Yukawa F variation is exactly zero.",
        "full_original_two_matter_vector_kernel":"-i sqrt(2)g^3 sum_B,m_hat F(-p-q)V_A^alpha(q) Xi^T C_d gamma_hat_m rho_B^axial slash(k+p+q) gamma_alpha G_A,alpha slash(k+p) gamma_hat_m rho_B^vector Psi(p)/[k^2(k+p)^2(k+p+q)^2]",
        "full_original_three_vector_kernel":"-i sqrt(2)g^3 sum_BC,m_hat,beta F_BCA F(-p-q)V_A^alpha(q) Xi^T C_d gamma_hat_m rho_B^axial slash(k+p) gamma_beta G_C,beta Psi(p)*[delta_m,alpha(k-2q)_beta+delta_m,beta(q-2k)_alpha+delta_beta,alpha(k+q)_m]/[k^2(k-q)^2(k+p)^2]",
        "finite_barred_vector_Ward_matrix":"+i sqrt(2)g^3/(16pi^2) Xi^T C_d gamma_bar_alpha [sum_B rho_B^axial rho_A rho_B^vector + (1/2)sum_BC F_BCA rho_B^axial(rho_C^axial-3rho_C^vector)]",
        "retained_hatted_vector_pole_matrix":"+i sqrt(2)g^3/(16pi^2 epsilon) Xi^T C_d gamma_hat_alpha [sum_B rho_B^axial rho_A^vector rho_B^vector + sum_BC F_BCA rho_B^axial rho_C^axial]",
        "additional_hatted_vector_evanescent_finite_matrix":"-2i sqrt(2)g^3/(16pi^2) Xi^T C_d gamma_hat_alpha sum_BC F_BCA rho_B^axial rho_C^vector; the full hatted nonlocal remainder of the pole-bearing kernel is retained in the displayed original momentum integrals",
        "noncommuting_SU2_control":noncommuting_control(),
        "particular_interacting_normalization":interacting_normalization(),
        "normalization_consequence":"The previously fixed two-point kinetic and derivative-antifield coefficients, with Psi-antifield F=barF F=0, do not alone specify the two interacting counterterms. The displayed explicit local normalization extension supplies both from their separately calculated original finite remainders and cancels this barred local Ward coefficient word by word. Ordinary gauge-BRST compatibility of these interacting coefficients remains a separate calculation.",
        "scope":"Complete original species and orientation census, exact open momentum kernels after the original Yukawa/antifield cancellation, evaluated logarithmic local breaking, and an explicit tested local normalization for this one-loop interacting bulk Ward channel. The finite fermion/vector and auxiliary-antifield/vector restoring vertices must still be tested jointly with their gauge-BRST conditions before claiming globally compatible matter Q1 restoration. This is not full Q1/Q2/Q3.",
        "all_pass":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"interacting original Ward certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"full_open_replays":4,
                      "surviving_original_breaking_triangles":20,
                      "full_open_matrix_entries":sum(row["all_open_matrix_entries_checked"] for row in report["full_open_replays"])}))


if __name__=="__main__":main()
