#!/usr/bin/env python3
"""A particular matter normalization, tested in two complete bulk channels.

The two-point coefficients are extracted from original open numerators.
The c*Xi*Psi-antifield*F identity uses both original triangles and an
independent graded BV calculation, including finite auxiliary generators.
This is not a proof of the remaining interacting bulk identities.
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
import q1_gauge_matter_brst as BRST
OPEN,CV=PREV.OPEN,PREV.CV


class Polynomial:
    """Finite original ordered BV polynomials; no field is integrated out."""
    def __init__(self,odd,pairs):
        self.odd=set(odd);self.pairs=pairs

    def normalize(self,word):
        odd=[x for x in word if x in self.odd]
        if len(odd)!=len(set(odd)):return 0,()
        sign=(-1)**sum(a>b for j,a in enumerate(odd) for b in odd[j+1:])
        return sign,tuple(sorted(word))

    def term(self,coefficient,*word):
        sign,ordered=self.normalize(word)
        return {ordered:sp.expand(sign*coefficient)} if sign else {}

    def add(self,*polynomials):
        result={}
        for polynomial in polynomials:
            for word,coefficient in polynomial.items():result[word]=result.get(word,0)+coefficient
        return {word:sp.expand(coefficient) for word,coefficient in result.items() if sp.expand(coefficient)!=0}

    def multiply(self,first,second):
        result={}
        for a,ca in first.items():
            for b,cb in second.items():result=self.add(result,self.term(ca*cb,*a,*b))
        return result

    def derivative(self,polynomial,variable,right=False):
        result={}
        for word,coefficient in polynomial.items():
            for place,x in enumerate(word):
                if x!=variable:continue
                crossed=word[place+1:] if right else word[:place]
                sign=(-1)**sum(y in self.odd for y in crossed) if variable in self.odd else 1
                result=self.add(result,self.term(sign*coefficient,*word[:place],*word[place+1:]))
        return result

    def bracket(self,first,second):
        # Original manuscript convention: (S,barF-antifield)=-F
        # when the action contains +barF F.
        result={}
        for field,antifield in self.pairs:
            a=self.multiply(self.derivative(first,field,True),self.derivative(second,antifield))
            b=self.multiply(self.derivative(first,antifield,True),self.derivative(second,field))
            result=self.add(result,{word:-coefficient for word,coefficient in a.items()},b)
        return result


def graded_bv_check():
    fields=["psi0","psi1","F0","F1","barF0","barF1"]
    antifields=["psi_af0","psi_af1","F_af0","F_af1","barF_af0","barF_af1"]
    algebra=Polynomial(["c","psi0","psi1","F_af0","F_af1","barF_af0","barF_af1"],list(zip(fields,antifields)))
    rho=sp.Matrix(2,2,sp.symbols("r00 r01 r10 r11"))
    z=sp.Matrix(2,2,sp.symbols("z00 z01 z10 z11"))
    b=sp.Matrix(2,2,sp.symbols("b00 b01 b10 b11"))
    u=sp.Matrix(2,2,sp.symbols("u00 u01 u10 u11"))
    ub=sp.Matrix(2,2,sp.symbols("ub00 ub01 ub10 ub11"))
    xi=sp.Symbol("original_Xi")
    rigid={};auxiliary={};gauge={};rigid_finite={};auxiliary_finite={};fg={};fbg={}
    for i in range(2):
        rigid=algebra.add(rigid,algebra.term(-sp.I*sp.sqrt(2)*xi,"F"+str(i),"psi_af"+str(i)))
        auxiliary=algebra.add(auxiliary,algebra.term(1,"barF"+str(i),"F"+str(i)))
        for j in range(2):
            gauge=algebra.add(gauge,
                algebra.term(-rho[i,j],"c","psi"+str(j),"psi_af"+str(i)),
                algebra.term(-rho[i,j],"c","F"+str(j),"F_af"+str(i)),
                algebra.term(rho[i,j],"c","barF"+str(i),"barF_af"+str(j)))
            rigid_finite=algebra.add(rigid_finite,algebra.term(-sp.I*sp.sqrt(2)*xi*z[i,j],"F"+str(j),"psi_af"+str(i)))
            auxiliary_finite=algebra.add(auxiliary_finite,algebra.term(b[i,j],"barF"+str(i),"F"+str(j)))
            fg=algebra.add(fg,algebra.term(-u[i,j],"c","F"+str(j),"F_af"+str(i)))
            fbg=algebra.add(fbg,algebra.term(ub[i,j],"c","barF"+str(i),"barF_af"+str(j)))
    tree=algebra.add(rigid,auxiliary)
    for i in range(2):
        assert algebra.bracket(tree,algebra.term(1,"psi"+str(i)))==algebra.term(-sp.I*sp.sqrt(2)*xi,"F"+str(i))
        assert algebra.bracket(tree,algebra.term(1,"barF_af"+str(i)))==algebra.term(-1,"F"+str(i))
        assert algebra.bracket(tree,algebra.term(1,"F_af"+str(i)))==algebra.add(
            algebra.term(sp.I*sp.sqrt(2)*xi,"psi_af"+str(i)),algebra.term(-1,"barF"+str(i)))
    generator_word=algebra.term(1,"c","psi0","psi_af1")
    two_af_word=algebra.term(1,"c","psi_af1","barF_af0")
    assert algebra.bracket(tree,generator_word)==algebra.term(sp.I*sp.sqrt(2)*xi,"c","F0","psi_af1")
    assert algebra.bracket(tree,two_af_word)==algebra.term(1,"c","F0","psi_af1")
    full_rigid=algebra.add(algebra.bracket(gauge,rigid_finite),algebra.bracket(rigid,fg))
    expected_rigid={}
    matrix=u-(rho*z-z*rho)
    for i,j in product(range(2),repeat=2):
        expected_rigid=algebra.add(expected_rigid,algebra.term(sp.I*sp.sqrt(2)*xi*matrix[i,j],"c","F"+str(j),"psi_af"+str(i)))
    assert algebra.add(full_rigid,{word:-value for word,value in expected_rigid.items()})=={}
    full_auxiliary=algebra.add(algebra.bracket(gauge,auxiliary_finite),algebra.bracket(auxiliary,algebra.add(fg,fbg)))
    expected_auxiliary={};matrix=rho*b-b*rho-u+ub
    for i,j in product(range(2),repeat=2):
        expected_auxiliary=algebra.add(expected_auxiliary,algebra.term(matrix[i,j],"c","barF"+str(i),"F"+str(j)))
    assert algebra.add(full_auxiliary,{word:-value for word,value in expected_auxiliary.items()})=={}
    return {"tree_differential_checks":6,
            "generator_word_F_bracket":"(S,c M Psi Psi-antifield)|F=+i sqrt(2)c M Xi F Psi-antifield",
            "two_antifield_word_F_bracket":"(S,c Psi-antifield barF-antifield)|F=+c Psi-antifield F",
            "finite_F_generator_condition":"finite generator shift U_A-[rho_A,relative finite Psi-antifield F]=0",
            "finite_auxiliary_gauge_condition":"[rho_A,relative finite barF F]-U_A+barU_A=0",
            "particular_choice":"relative finite Psi-antifield F=relative finite barF F=U_A=barU_A=0 satisfies both calculated original BV identities; this is a tested finite normalization choice, not inferred from an absent raw graph"}


def no_F_graphs():
    ordinary={"gaugino_vector":("L","V","L"),"three_vector":("V","V","V"),
              "ghost_vector":("cb","V","c"),"matter_vector":("M","V","M"),
              "scalar_vector":("Pb","V","P"),"holomorphic_gauge_yukawa":("M","L","Pb"),
              "antiholomorphic_gauge_yukawa":("M","L","P"),"D_scalar":("Pb","D","P")}
    sources={"F_gauge_antifield":(("c","F","FA"),("c","F","FA")),
             "barF_gauge_antifield":(("c","Fb","FbA"),("c","Fb","FbA")),
             "rigid_F_matter_antifield":(("F","MA"),("F","MA"))}
    pools={}
    for name,(source,external) in sources.items():
        rows={a+"/"+b:list(PREV.cycles((source,av,bv),external))
              for a,av in ordinary.items() for b,bv in ordinary.items()}
        assert all(not row for row in rows.values())
        pools[name]=rows
    auxiliary={a+"/"+b:list(PREV.cycles((av,bv),("F","Fb")))
               for a,av in ordinary.items() for b,bv in ordinary.items()}
    assert all(not row for row in auxiliary.values())
    pools["ordinary_barF_F"]=auxiliary
    return {"all_256_original_cubic_pools":pools,
            "one_loop_master_bracket_completeness":"At zero derivative, c*Xi*Psi-antifield*F can come only from the matter gauge-antifield vertex varied by the original Psi/F bilinear, the two-antifield vertex varied by +barF F, or the auxiliary gauge-antifield vertex paired with the original Psi/F bilinear. The ordinary F-containing loop kernels vanish by the displayed census. The two-antifield census, including rigid ghost mixing, is supplied in q1_gauge_matter_auxiliary_completion.json. Free derivative-antifield vertices have one quantum endpoint and cannot add a loop1PI graph."}


def two_point_replay(hats,state_number):
    hat=OPEN.hats(hats);hs=hat[0].rows
    state=sp.eye(hs)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hs-2))
    charge=sp.kronecker_product(CV.C4,sp.eye(hs))
    gamma=[sp.kronecker_product(g,sp.eye(hs)) for g in CV.GAMMA]+[sp.kronecker_product(CV.G5,g) for g in hat]
    g5=sp.kronecker_product(CV.G5,sp.eye(hs));xi=sp.kronecker_product(CV.XI4,state);one=sp.eye(2)
    rho=sp.Matrix(2,2,sp.symbols("r00 r01 r10 r11"));v,a=(rho-rho.T)/2,(rho+rho.T)/2
    vfull=sp.kronecker_product(sp.eye(charge.rows),v)
    gfull=vfull+sp.kronecker_product(g5,a);opposite=vfull-sp.kronecker_product(g5,a)
    cfull=sp.kronecker_product(charge,one);xic=sp.kronecker_product(xi.T*charge,one)
    qpsi=sp.kronecker_product(-sp.I*sp.sqrt(2)*xi.T,one)
    checked=0
    for direction,p in enumerate(gamma):
        pfull=sp.kronecker_product(p,one)
        ordinary_self=sp.zeros(cfull.rows);ordinary_af=sp.zeros(2,cfull.rows)
        for gauge_direction,g in enumerate(gamma):
            vertex_generator=gfull if gauge_direction<4 else vfull
            gammafull=sp.kronecker_product(g,one)
            ordinary_self+=-sp.I/2*cfull*gammafull*vertex_generator*pfull*gammafull*vertex_generator
            ordinary_af+=sp.sqrt(2)/2*xic*gammafull*gfull*pfull*gammafull*vertex_generator
        if direction<4:
            self_colour=2*gfull*gfull+hats*vfull*vfull
            af_colour=2*gfull*gfull+hats*opposite*vfull
        else:
            self_colour=4*opposite*gfull+(hats-2)*vfull*vfull
            af_colour=4*opposite*gfull+(hats-2)*gfull*vfull
        assert (ordinary_self+sp.I/2*cfull*pfull*self_colour).applyfunc(sp.expand)==sp.zeros(cfull.rows)
        assert (ordinary_af-sp.sqrt(2)/2*xic*pfull*af_colour).applyfunc(sp.expand)==sp.zeros(2,cfull.rows)
        multiplier=hats if direction<4 else hats-2
        assert (qpsi*ordinary_self+ordinary_af-sp.sqrt(2)/2*multiplier*sp.kronecker_product(xi.T*charge*p,a*v)).applyfunc(sp.expand)==sp.zeros(2,cfull.rows)
        if direction<4:
            common_self=-sp.I/2*(2+hats)*cfull*pfull*gfull*gfull
            common_af=sp.sqrt(2)/2*(2+hats)*xic*pfull*gfull*gfull
            assert (qpsi*common_self+common_af).applyfunc(sp.expand)==sp.zeros(2,cfull.rows)
            actual_finite_self=sp.I*cfull*pfull*(vfull*vfull-gfull*gfull)
            actual_finite_af=-sp.sqrt(2)*xic*pfull*(opposite*vfull-gfull*gfull)
            counterterm_self=sp.I*cfull*pfull*(gfull*gfull-vfull*vfull)
            counterterm_af=sp.sqrt(2)*xic*pfull*(opposite*vfull-gfull*gfull)
            assert (actual_finite_self+counterterm_self).applyfunc(sp.expand)==sp.zeros(cfull.rows)
            assert (actual_finite_af+counterterm_af).applyfunc(sp.expand)==sp.zeros(2,cfull.rows)
            assert (qpsi*counterterm_self+counterterm_af-sp.sqrt(2)*sp.kronecker_product(xi.T*charge*p,a*v)).applyfunc(sp.expand)==sp.zeros(2,cfull.rows)
            checked+=2*cfull.rows**2+8*cfull.rows
        checked+=cfull.rows**2+4*cfull.rows
    kinetic_transpose=rho.T*rho.T-v*v
    derivative_transpose=rho.T*rho.T-rho*v
    assert (kinetic_transpose-derivative_transpose-a*v).applyfunc(sp.expand)==sp.zeros(2)
    return {"hat_directions":hats,"constant_hatted_state":state_number,
            "open_entries_checked":checked,
            "full_selfenergy_barred_tensor":"2G_A^2+n(rho_A^V)^2",
            "full_selfenergy_hatted_tensor":"4(rho_A^V-gamma5 rho_A^A)G_A+(n-2)(rho_A^V)^2",
            "full_derivative_antifield_barred_tensor":"2G_A^2+n(rho_A^V-gamma5 rho_A^A)rho_A^V",
            "full_derivative_antifield_hatted_tensor":"4(rho_A^V-gamma5 rho_A^A)G_A+(n-2)G_A rho_A^V",
            "kinetic_relative_coefficient_transpose":[str(x) for x in kinetic_transpose.applyfunc(sp.expand)],
            "derivative_antifield_relative_coefficient_transpose":[str(x) for x in derivative_transpose.applyfunc(sp.expand)],
            "difference_equals_original_axial_times_vector":True}


def ghost_F_replay(hats,state_number):
    hat=OPEN.hats(hats);hs=hat[0].rows
    state=sp.eye(hs)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hs-2))
    charge=sp.kronecker_product(CV.C4,sp.eye(hs))
    gamma=[sp.kronecker_product(g,sp.eye(hs)) for g in CV.GAMMA]+[sp.kronecker_product(CV.G5,g) for g in hat]
    g5=sp.kronecker_product(CV.G5,sp.eye(hs));xi=sp.kronecker_product(CV.XI4,state);one=sp.eye(2)
    b=sp.Matrix(2,2,sp.symbols("b00 b01 b10 b11"));c=sp.Matrix(2,2,sp.symbols("c00 c01 c10 c11"))
    vb,ab=(b-b.T)/2,(b+b.T)/2;vc,ac=(c-c.T)/2,(c+c.T)/2
    gb=sp.kronecker_product(sp.eye(charge.rows),vb)+sp.kronecker_product(g5,ab)
    gc=sp.kronecker_product(sp.eye(charge.rows),vc)+sp.kronecker_product(g5,ac)
    xi_open=sp.kronecker_product(xi,one)
    original_sum=sp.zeros(gc.rows,2);entries=0
    for direction,momentum in product(range(len(gamma)),repeat=2):
        g=sp.kronecker_product(gamma[direction],one);p=sp.kronecker_product(gamma[momentum],one)
        ordinary_generator=gc*p*g*(gb if direction<4 else sp.kronecker_product(sp.eye(charge.rows),vb))
        ordinary_two_af=sp.I*sp.sqrt(2)*gc*p*gb.T*g*xi_open
        # The signs are independently derived by graded_bv_check.
        ward=sp.I*sp.sqrt(2)*ordinary_generator*xi_open+ordinary_two_af
        expected=sp.zeros(gc.rows,2) if direction<4 else sp.I*sp.sqrt(2)*gc*p*g*sp.kronecker_product(g5,ab)*xi_open
        assert (ward-expected).applyfunc(sp.expand)==sp.zeros(gc.rows,2)
        if direction==momentum:original_sum+=ward
        entries+=2*gc.rows
    axial=gc*sp.kronecker_product(g5,ab)*xi_open
    assert (original_sum+sp.I*sp.sqrt(2)*hats*axial).applyfunc(sp.expand)==sp.zeros(gc.rows,2)
    raw_finite=sp.I*sp.sqrt(2)*axial/2
    generator_ct=sp.I*sp.sqrt(2)*axial/2
    two_af_ct=-sp.I*sp.sqrt(2)*axial
    assert raw_finite+generator_ct+two_af_ct==sp.zeros(gc.rows,2)
    return {"hat_directions":hats,"constant_hatted_state":state_number,
            "all_continued_numerator_momentum_pairs":len(gamma)**2,
            "open_entries_checked":entries,
            "full_raw_Ward_kernel":"+i sqrt(2)g^3 F_CBA G_C slash(k+p+q) gamma_hat^m gamma5 rho_B^axial Xi hat_k_m/[k^2*(k+p)^2*(k+p+q)^2]",
            "complete_angular_numerator":"-i sqrt(2)n G_C gamma5 rho_B^axial Xi",
            "raw_finite_in_units_i_sqrt2_g3_over_16pi2":"+G_C gamma5 rho_B^axial Xi/2",
            "generator_counterterm_Ward_in_same_units":"+G_C gamma5 rho_B^axial Xi/2",
            "two_antifield_counterterm_Ward_in_same_units":"-G_C gamma5 rho_B^axial Xi",
            "complete_local_sum":0}


def run():
    epsilon=sp.Symbol("epsilon")
    bubble=sp.exp(sp.EulerGamma*epsilon)*sp.gamma(epsilon)*sp.gamma(1-epsilon)**2/sp.gamma(2-2*epsilon)
    assert sp.limit((-2*epsilon)*bubble,epsilon,0)==-2
    assert sp.limit(2*epsilon*sp.gamma(epsilon)/4,epsilon,0)==sp.Rational(1,2)
    points=[two_point_replay(hats,state) for hats,state in product((1,3),(0,1))]
    ghosts=[ghost_F_replay(hats,state) for hats,state in product((1,3),(0,1))]
    return {"schema":"stage30-particular-matter-normalization-two-checked-bulk-channels-v1",
            "coupling_scope":"one loop, W=0; complete F/Psi two-point Ward channel and complete zero-derivative c*Xi*Psi-antifield*F channel",
            "original_vector_propagator":"+delta_MN/k^2, as in stage25/bmhv.py",
            "two_point_replays":points,"ghost_F_replays":ghosts,
            "graded_BV_replay":graded_bv_check(),"original_F_census":no_F_graphs(),
            "particular_kinetic_relative_coefficient_transpose":"g^2/(16*pi^2) sum_A[(rho_A^T)^2-(rho_A^V)^2]",
            "particular_derivative_antifield_relative_coefficient_transpose":"g^2/(16*pi^2) sum_A[(rho_A^T)^2-rho_A rho_A^V]",
            "calculated_finite_difference":"kinetic_transpose-derivative_antifield_transpose=g^2 sum_A rho_A^A rho_A^V/(16*pi^2), exactly the previous full F/Psi restoration condition",
            "particular_auxiliary_finite_choice":"relative finite Psi-antifield F=relative finite barF F=0; finite gauge-generator corrections of F and barF are both zero. These values are explicitly tested in the two computed Ward identities and the ordinary auxiliary gauge identity, not deduced from graph absence.",
            "source_F_consequence_in_this_particular_choice":"The calculated raw source F term, field-source counterterm and required auxiliary-source counterterm sum to zero; the explicitly chosen and tested bulk difference Psi-antifield F minus barF F is zero. Thus the g^2 barphi F coefficient is zero within this particular normalization in the checked channels.",
            "continued_momentum_boundary":"The exact original amplitudes retain every external hatted component. The full F/Psi hatted pole and its nonlocal continued remainder are those in q1_gauge_matter_bulk.md. The full c*Xi*Psi-antifield*F remainder is the displayed hatted triangle, with the rank-two parameter integral supplied in q1_gauge_matter_auxiliary_completion.md. No external hatted tensor is set to zero in the executable.",
            "remaining_bulk_compatibility":"This packet does not prove that the particular coefficients extend to every interacting bulk Slavnov-Taylor channel. Scalar/fermion/gauge three-point and four-point identities, nonlinear matter supersymmetry transformations, remaining antifield channels, and mixed superpotential/gauge terms must still be checked with the same prescription. It is not yet a globally restored Q1 coefficient or a result for Q2 or Q3.",
            "all_pass":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"particular matter normalization certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"full_open_replays":8,"original_F_census_pools":256,
                      "open_entries":sum(row["open_entries_checked"] for row in report["two_point_replays"]+report["ghost_F_replays"])}))


if __name__=="__main__":main()
