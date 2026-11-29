#!/usr/bin/env python3
"""Original bulk F/Psi Ward identity and its finite normalization freedom.

The original gauge self-energy, two original barF-antifield bubbles,
and the gauge-Yukawa self-energy are evaluated with every external
continued spinor/momentum entry retained.  F is never assigned a
superfield wavefunction and is never eliminated.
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


def permutation_sign(order):
    return (-1)**sum(a>b for j,a in enumerate(order) for b in order[j+1:])


def census():
    rows={"matter_vector_selfenergy":list(PREV.cycles((("M","V","M"),("M","V","M")),("M","M"))),
          "covariant_barF_antifield":list(PREV.cycles((("M","V","FbA"),("M","V","M")),("FbA","M"))),
          "gauge_Yukawa_selfenergy":list(PREV.cycles((("M","L","Pb"),("M","L","P")),("M","M"))),
          "nonlinear_barF_antifield":list(PREV.cycles((("L","Pb","FbA"),("M","L","P")),("FbA","M")))}
    assert {key:len(value) for key,value in rows.items()}=={
        "matter_vector_selfenergy":4,"covariant_barF_antifield":2,
        "gauge_Yukawa_selfenergy":1,"nonlinear_barF_antifield":1}
    return rows


def replay(hats,state_number):
    hat=OPEN.hats(hats);hs=hat[0].rows
    state=sp.eye(hs)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hs-2))
    charge=sp.kronecker_product(CV.C4,sp.eye(hs))
    gamma=[sp.kronecker_product(g,sp.eye(hs)) for g in CV.GAMMA]
    gamma +=[sp.kronecker_product(CV.G5,g) for g in hat]
    g5=sp.kronecker_product(CV.G5,sp.eye(hs))
    left=(sp.eye(charge.rows)+g5)/2;right=(sp.eye(charge.rows)-g5)/2
    xi=sp.kronecker_product(CV.XI4,state)
    rho=sp.Matrix(2,2,sp.symbols("rho00 rho01 rho10 rho11"))
    vector=(rho-rho.T)/2;axial=(rho+rho.T)/2
    one=sp.eye(2);fullcharge=sp.kronecker_product(charge,one)
    all_chiral=sp.kronecker_product(sp.eye(charge.rows),vector)+sp.kronecker_product(g5,axial)
    qpsi=sp.kronecker_product(-sp.I*sp.sqrt(2)*xi.T,one)
    xi_charge=sp.kronecker_product(xi.T*charge,one)
    records=[];entries=0
    for direction,p_slash in enumerate(gamma):
        propagator=sp.kronecker_product(-sp.I*p_slash*charge.inv(),one)
        gauge_self=sp.zeros(fullcharge.rows);gauge_af=sp.zeros(2,fullcharge.rows)
        independent_self=sp.zeros(fullcharge.rows);independent_af=sp.zeros(2,fullcharge.rows)
        for mu,g in enumerate(gamma):
            actual_generator=all_chiral if mu<4 else sp.kronecker_product(sp.eye(charge.rows),vector)
            action_vertex=sp.kronecker_product(charge*g,one)*actual_generator
            # QbarF retains the complete original covariant derivative.
            auxiliary_vertex=sp.I*sp.sqrt(2)*sp.kronecker_product(xi.T*charge*g,one)*all_chiral
            assert (action_vertex+action_vertex.T).applyfunc(sp.expand)==sp.zeros(action_vertex.rows)
            # Four literal choices of external matter end.  The 1/2!
            # and the two Majorana halves are explicit.  The factor two
            # from the quadratic action derivative cancels the exact
            # bubble moment 1/2, leaving the sum below.
            for external0,external1 in product((0,1),repeat=2):
                internal0=1-external0;internal1=1-external1
                odd_order=[internal0,2+internal1,external0,2+external1]
                wick=permutation_sign(odd_order)
                first=action_vertex/2 if external0==0 else action_vertex.T/2
                second=action_vertex/2 if external1==0 else action_vertex.T/2
                gauge_self+=sp.Rational(1,2)*wick*first*propagator*second.T
            # The original AF is on the right of QbarF.  The exterior
            # order after contraction is external Psi, then external AF.
            for external1 in (0,1):
                internal1=1-external1
                wick=permutation_sign([0,2+internal1,2+external1,1])
                second=action_vertex/2 if external1==0 else action_vertex.T/2
                gauge_af+=sp.Rational(1,2)*wick*auxiliary_vertex*propagator*second.T
            full_gamma=sp.kronecker_product(g,one)
            momentum=sp.kronecker_product(p_slash,one)
            independent_self+=-sp.I/2*fullcharge*full_gamma*actual_generator*momentum*full_gamma*actual_generator
            independent_af+=sp.sqrt(2)/2*xi_charge*full_gamma*all_chiral*momentum*full_gamma*actual_generator
        assert (gauge_self-independent_self).applyfunc(sp.expand)==sp.zeros(fullcharge.rows)
        assert (gauge_af-independent_af).applyfunc(sp.expand)==sp.zeros(2,fullcharge.rows)

        # Distinct original holomorphic and antiholomorphic gauge
        # Yukawas: their two orders cancel the expansion factorial.
        # The scalar slot is summed without commuting any rho entries.
        yukawa_cross=sp.zeros(fullcharge.rows)
        nonlinear_af=sp.zeros(2,fullcharge.rows)
        gaugino_prop=-sp.I*p_slash*charge.inv()
        for scalar in range(2):
            holomorphic=-sp.sqrt(2)*sp.kronecker_product(charge*left,rho[scalar,:].T)
            antiholomorphic=-sp.sqrt(2)*sp.kronecker_product(charge*right,rho[:,scalar])
            nonlinear=-2*sp.I*rho[scalar,:].T*(xi.T*charge)
            # Both original exterior orders have Wick sign minus.
            yukawa_cross-=sp.Rational(1,2)*holomorphic*gaugino_prop*antiholomorphic.T
            nonlinear_af-=sp.Rational(1,2)*nonlinear*gaugino_prop*antiholomorphic.T
        yukawa_self=yukawa_cross+yukawa_cross.T
        expected_yukawa=-sp.I*(sp.kronecker_product(charge*left*p_slash*right,(rho*rho).T)
                              +sp.kronecker_product(charge*right*p_slash*left,rho*rho))
        expected_nonlinear=sp.sqrt(2)*sp.kronecker_product(xi.T*charge*p_slash*right,(rho*rho).T)
        assert (yukawa_self-expected_yukawa).applyfunc(sp.expand)==sp.zeros(fullcharge.rows)
        assert (nonlinear_af-expected_nonlinear).applyfunc(sp.expand)==sp.zeros(2,fullcharge.rows)
        assert (qpsi*yukawa_self+nonlinear_af).applyfunc(sp.expand)==sp.zeros(2,fullcharge.rows)

        ward=(qpsi*(gauge_self+yukawa_self)+gauge_af+nonlinear_af).applyfunc(sp.expand)
        multiplier=hats if direction<4 else hats-2
        expected=sp.sqrt(2)/2*multiplier*sp.kronecker_product(xi.T*charge*p_slash,axial*vector)
        assert (ward-expected).applyfunc(sp.expand)==sp.zeros(2,fullcharge.rows)
        entries+=3*fullcharge.rows**2+8*fullcharge.rows
        records.append({"external_momentum_direction":direction,
                        "type":"barred" if direction<4 else "hatted",
                        "full_uncontracted_Ward_rows":[[str(x) for x in ward[row,:]] for row in range(2)],
                        "formal_dimension_multiplier":"d-4" if direction<4 else "d-6"})
    return {"hat_directions":hats,"constant_hatted_state":state_number,
            "all_original_matrix_entries_checked":entries,"full_momentum_rows":records}


def run():
    replays=[replay(hats,state) for hats,state in product((1,3),(0,1))]
    epsilon=sp.Symbol("epsilon")
    bubble=sp.exp(sp.EulerGamma*epsilon)*sp.gamma(epsilon)*sp.gamma(1-epsilon)**2/sp.gamma(2-2*epsilon)
    assert sp.limit(-epsilon*bubble,epsilon,0)==-1
    assert sp.limit(epsilon*(-1-epsilon)*bubble,epsilon,0)==-1
    # Relative coefficients multiply the displayed original tree terms.
    # A finite canonical rescaling of barF and its antifield supplies
    # a genuine free direction of the entire BV normalization.
    parameter=sp.Symbol("canonical_parameter")
    fermion_kinetic=0;psi_antifield_F=0;barF_F=parameter;barF_antifield_derivative=-parameter
    assert fermion_kinetic+psi_antifield_F-barF_F-barF_antifield_derivative==0
    bulk_source=psi_antifield_F-barF_F
    ordinary_source_field=0;ordinary_source_antifield=-parameter
    assert bulk_source+ordinary_source_field-ordinary_source_antifield==0
    rho=sp.Matrix(2,2,sp.symbols("rho00 rho01 rho10 rho11"))
    finite=sp.Matrix(2,2,sp.symbols("f00 f01 f10 f11"))
    # The same canonical change necessarily changes the gauge-BRST
    # antifield vertex by its matrix commutator, not just the kinetic term.
    transformed=(sp.eye(2)+parameter*finite)*rho*(sp.eye(2)-parameter*finite)
    assert (transformed.diff(parameter).subs(parameter,0)-(finite*rho-rho*finite)).applyfunc(sp.expand)==sp.zeros(2)
    return {"schema":"stage30-original-bulk-F-matter-Ward-v1",
            "coupling_scope":"one loop g^2, y=m=w=0, external F(-p) and complete original Psi(p)",
            "original_species_census":census(),"literal_open_replays":replays,
            "scalar_bubble":"exp(EulerGamma*epsilon)*(mu^2/p^2)^epsilon*Gamma(epsilon)*Gamma(1-epsilon)^2/(16*pi^2*Gamma(2-2*epsilon))",
            "ordinary_gauge_fermion_selfenergy":"-i g^2 C_d/2 sum_AM gamma^M G_AM slash(p) gamma_M G_AM times scalar bubble, with p on the second external original fermion; G_Abar=rho_A^V+gamma5*rho_A^A, G_Ahat=rho_A^V",
            "ordinary_derivative_barF_antifield":"+sqrt(2) g^2/2 Xi^T C_d sum_AM gamma^M (rho_A^V+gamma5*rho_A^A) slash(p) gamma_M G_AM times scalar bubble",
            "ordinary_gauge_Yukawa_cancellation":"The full gauge-Yukawa fermion self-energy contribution to F/Psi equals minus the original lambda/barphi/barF-antifield bubble, before the scalar bubble is expanded. Every hatted output is retained; these two kernels have only the original barred slash.",
            "complete_meromorphic_Ward_kernel":"sqrt(2) g^2/2 sum_A F^i(-p) Xi^T C_d [(-2epsilon)*bar_slash(p)-(2+2epsilon)*hat_slash(p)] (rho_A^A*rho_A^V)_i^j Psi_j(p) times scalar bubble",
            "physical_barred_finite_breaking":"-sqrt(2) g^2/(16*pi^2) sum_A F^i(-p) Xi^T C_d bar_slash(p) (rho_A^A*rho_A^V)_i^j Psi_j(p)",
            "retained_open_hat_pole":"-sqrt(2) g^2/(16*pi^2*epsilon) sum_A F^i(-p) Xi^T C_d hat_slash(p) (rho_A^A*rho_A^V)_i^j Psi_j(p)",
            "finite_bulk_condition":"[relative fermion kinetic + relative psi-antifield F - relative barF F - relative barF-antifield barred derivative]^T = g^2 sum_A rho_A^A rho_A^V/(16*pi^2), when every relative coefficient has the usual barred/antifield index first and unbarred field index second. Equivalently the untransposed right side is -g^2 sum_A rho_A^V rho_A^A/(16*pi^2).",
            "source_combination_still_needed":"The direct finite bulk barphi F bracket depends on relative psi-antifield F - relative barF F. The ordinary local source contributes +i sqrt(2) g^2 barphi sum_A rho_A rho_A^A F/(32*pi^2), plus the actual field and auxiliary-antifield source finite terms. The bulk identity alone fixes only the displayed four-term combination.",
            "finite_canonical_change":{"fields":"barF -> barF*(1+parameter*finite_matrix), barF-antifield -> (1-parameter*finite_matrix)*barF-antifield",
                                       "relative_coefficient_shifts":{"fermion_kinetic":"0","psi_antifield_F":"0","barF_F":"+parameter*finite_matrix","barF_antifield_derivative":"-parameter*finite_matrix"},
                                       "gauge_BRST_antifield_shift":"parameter*[finite_matrix,rho_A] in the original dual barF transformation",
                                       "source_antifield_shift":"-i sqrt(2)*parameter*barphi*finite_matrix*barF-antifield",
                                       "joint_source_Ward_shift":"The bulk -i sqrt(2)*parameter*barphi*finite_matrix*F and the transformed-source +i sqrt(2)*parameter*barphi*finite_matrix*F cancel exactly."},
            "scope":"Complete ordinary F/Psi bulk one-loop g^2 Ward kernel and the exact finite normalization condition. It does not fix an independent matter canonical/source normalization or replace full gauge/SUSY restoration by the absence of raw auxiliary graphs.",
            "all_pass":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"bulk F-matter Ward certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"full_open_replays":len(report["literal_open_replays"]),
                      "original_bulk_graphs":8,"matrix_entries":sum(x["all_original_matrix_entries_checked"] for x in report["literal_open_replays"])}))


if __name__=="__main__":main()
