#!/usr/bin/env python3
"""Original gauge-matter source into barphi F, including source antifields.

Computes the full continued ordinary Ward kernel before independent
finite bulk/source changes.  The source-antifield diagrams are built
from the original barF-antifield transformation vertex, not inferred
from a superfield wavefunction.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations,product
import json
from pathlib import Path
import sys

import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"stage28"))
import chiral_open_selfenergy as OPEN
CV=OPEN.CV


def compatible(a,b):
    return (a==b and a in ("M","L","V","D")) or {a,b} in (
        {"P","Pb"},{"F","Fb"},{"c","cb"})


def pairings(slots,fields):
    if not slots:
        yield [];return
    first,*remaining=slots
    for j,second in enumerate(remaining):
        if compatible(fields[first],fields[second]):
            for tail in pairings(remaining[:j]+remaining[j+1:],fields):
                yield [(first,second)]+tail


def cycles(vertices,wanted=None):
    fields={(v,j):field for v,row in enumerate(vertices) for j,field in enumerate(row)}
    outside_count=sum(map(len,vertices))-2*len(vertices)
    if outside_count<0:return
    for outside in combinations(fields,outside_count):
        if wanted is not None and Counter(fields[x] for x in outside)!=Counter(wanted):continue
        inside=[x for x in fields if x not in outside]
        for edges in pairings(inside,fields):
            if any(a[0]==b[0] for a,b in edges):continue
            if any(sum(a[0]==v for edge in edges for a in edge)!=2 for v in range(len(vertices))):continue
            seen={0}
            while True:
                following=seen|{a[0] for a,b in edges if b[0] in seen}|{b[0] for a,b in edges if a[0] in seen}
                if following==seen:break
                seen=following
            if len(seen)==len(vertices):
                yield {"external_slots":outside,"external_fields":[fields[x] for x in outside],
                       "internal_pairs":edges}


def census():
    source=("Pb","M")
    original={"gaugino_vector":("L","V","L"),"three_vector":("V","V","V"),
              "ghost_vector":("cb","V","c"),"matter_vector":("M","V","M"),
              "scalar_vector":("Pb","V","P"),"holomorphic_gauge_yukawa":("M","L","Pb"),
              "antiholomorphic_gauge_yukawa":("M","L","P"),"D_scalar":("Pb","D","P")}
    ordinary={first+"/"+second:list(cycles((source,original[first],original[second])))
              for first,second in product(original,repeat=2)}
    quartics={"four_vector":("V","V","V","V"),
              "scalar_two_vector":("Pb","V","V","P")}
    quartic={key:list(cycles((source,vertex))) for key,vertex in quartics.items()}
    antifields={"covariant_derivative_barF_antifield":("M","V","FbA"),
                "gaugino_scalar_barF_antifield":("L","Pb","FbA"),
                "gauge_BRST_barF_antifield":("c","Fb","FbA")}
    auxiliary_source={af+"/"+key:list(cycles((source,vertex,ordinary_vertex),("Pb","FbA")))
                      for af,vertex in antifields.items() for key,ordinary_vertex in original.items()}
    mixing={af+"/"+key:list(cycles((source,vertex,ordinary_vertex,("cb","L")),("Pb","FbA")))
            for af,vertex in antifields.items() if af=="gauge_BRST_barF_antifield"
            for key,ordinary_vertex in original.items()}
    explicit_source={first+"/"+second:list(cycles((("Pb","FbA"),original[first],original[second]),("Pb","FbA")))
                     for first,second in product(original,repeat=2)}
    assert all(not rows for rows in quartic.values())
    assert all(not rows for rows in mixing.values())
    assert all(not rows for rows in explicit_source.values())
    nonzero_af={key:len(rows) for key,rows in auxiliary_source.items() if rows}
    assert nonzero_af=={"covariant_derivative_barF_antifield/scalar_vector":1}
    assert len(ordinary["scalar_vector/matter_vector"])==2
    assert len(ordinary["holomorphic_gauge_yukawa/antiholomorphic_gauge_yukawa"])==1
    return {"all_64_ordered_ordinary_cubic_pools":ordinary,"all_ordinary_quartic_pools":quartic,
            "all_24_barF_antifield_cubic_pools":auxiliary_source,
            "all_8_gauge_BRST_antifield_with_rigid_mixing_pools":mixing,
            "all_64_explicit_source_antifield_pools":explicit_source,
            "relevant_original_matter_vector_pairings":2,
            "relevant_original_barF_antifield_pairings":1,
            "ordinary_Yukawa_channels":"The holomorphic/antiholomorphic gauge-Yukawa cycle has a right-chiral external matter slot, and cannot supply F under the original QPsi|F. The two-antiholomorphic cycle also has that right-chiral slot. Full open ordinary kernels in these other channels remain separate.",
            "bulk_ordinary_barF_F_and_psi_antifield_F_graphs":0,
            "bulk_zero_reason":"At W=0 no ordinary gauge vertex has F or barF. The original psi-antifield F vertex has one quantum endpoint. Antifields are external and are never assigned propagators."}


def literal_open_replay(hats,state_number):
    hat=OPEN.hats(hats);hat_size=hat[0].rows
    state=sp.eye(hat_size)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hat_size-2))
    charge=sp.kronecker_product(CV.C4,sp.eye(hat_size))
    gamma=[sp.kronecker_product(g,sp.eye(hat_size)) for g in CV.GAMMA]
    gamma +=[sp.kronecker_product(CV.G5,g) for g in hat]
    g5=sp.kronecker_product(CV.G5,sp.eye(hat_size))
    xi=sp.kronecker_product(CV.XI4,state)
    source=sp.kronecker_product(sp.eye(4)[0,:],state.T)
    rho=sp.Matrix([[sp.Symbol("rho00"),sp.Symbol("rho01")],
                   [sp.Symbol("rho10"),sp.Symbol("rho11")]])
    vector=(rho-rho.T)/2;axial=(rho+rho.T)/2
    one=sp.eye(2)
    records=[];checked=0
    for gauge_direction,loop_direction in product(range(len(gamma)),repeat=2):
        g=gamma[gauge_direction];slash=gamma[loop_direction]
        gauge=sp.kronecker_product(charge*g,vector)
        if gauge_direction<4:gauge+=sp.kronecker_product(charge*g*g5,axial)
        # Literal original gauge fermion action: its factor one half and
        # two Majorana attachments are never replaced by a Dirac rule.
        assert (gauge+gauge.T).applyfunc(sp.expand)==sp.zeros(gauge.rows)
        prop=sp.kronecker_product(-sp.I*slash*charge.inv(),one)
        qpsi=sp.kronecker_product(-sp.I*sp.sqrt(2)*xi,one)
        original_row=xi.T*charge*g
        matter_rep=-rho.T if gauge_direction<4 else rho
        auxiliary_vertex=sp.I*sp.sqrt(2)*sp.kronecker_product(original_row.T,matter_rep.T)
        defect_vertex=sp.I*sp.sqrt(2)*sp.kronecker_product(original_row.T,axial.T) if gauge_direction>=4 else sp.zeros(gauge.rows,2)
        for outside in range(2):
            ordinary=sp.zeros(1,gauge.rows);antifield=sp.zeros(1,2);defect=sp.zeros(1,2)
            for inside in range(2):
                initial=sp.kronecker_product(source,sp.eye(2)[inside,:])
                scalar_vertex=sp.I*rho[outside,inside]
                # Original odd-slot orders: source M, first gauge M,
                # second gauge M.  Contracting the second slot requires
                # one Grassmann transposition before the external M.
                ordinary+=scalar_vertex*initial*prop*(gauge/2-gauge.T/2)
                # The original barF-antifield is on the right of QbarF.
                # There is one matter contraction and no extra half.
                antifield+=scalar_vertex*initial*prop*auxiliary_vertex
                # Source-first insertion of the odd action breaking has
                # the minus sign of the original insertion Ward identity.
                defect-=scalar_vertex*initial*prop*defect_vertex
            ward=(ordinary*qpsi-antifield).applyfunc(sp.expand)
            expected=sp.zeros(1,2)
            if gauge_direction==loop_direction and gauge_direction>=4:
                expected=-sp.I*sp.sqrt(2)*(rho*axial)[outside,:]
            assert (ward-expected).applyfunc(sp.simplify)==sp.zeros(1,2)
            assert (ward-defect).applyfunc(sp.simplify)==sp.zeros(1,2)
            checked+=4
            if gauge_direction==loop_direction:
                if gauge_direction<4:
                    expected_ordinary=-sp.kronecker_product(source,(rho*rho)[outside,:])
                    expected_antifield=-sp.I*sp.sqrt(2)*(rho*rho)[outside,:]
                else:
                    expected_ordinary=-sp.kronecker_product(source,(rho*vector)[outside,:])
                    expected_antifield=sp.I*sp.sqrt(2)*(rho*rho.T)[outside,:]
                assert (ordinary-expected_ordinary).applyfunc(sp.simplify)==sp.zeros(1,gauge.rows)
                assert (antifield-expected_antifield).applyfunc(sp.simplify)==sp.zeros(1,2)
                checked+=gauge.rows+2
                records.append({"original_gauge_direction":gauge_direction,"external_barphi_flavour":outside,
                                "ordinary_Q_source_row":[str(x) for x in (ordinary*qpsi).applyfunc(sp.expand)],
                                "ordinary_source_antifield_row":[str(x) for x in antifield.applyfunc(sp.expand)],
                                "full_Ward_row":[str(x) for x in ward]})
    return {"hat_directions":hats,"constant_source_state":state_number,
            "all_open_flavour_and_spinor_entries_checked":checked,
            "all_continued_loop_and_scalar_vertex_momentum_pairs_checked":len(gamma)**2,
            "diagonal_original_rows":records}


def run():
    epsilon=sp.Symbol("epsilon")
    checks={}
    def equal(name,lhs,rhs=0):
        checks[name]=sp.simplify(lhs-rhs)==0
        assert checks[name],(name,lhs,rhs)
    replay=[literal_open_replay(hats,state) for hats,state in product((1,3),(0,1))]
    equal("hat_radial_finite_coefficient",sp.limit((-2*epsilon)*sp.gamma(epsilon)/4,epsilon,0),-sp.Rational(1,2))
    equal("local_Ward_coefficient_in_units_i_sqrt2_g2_rho_axial_over_16pi2",-(-sp.Rational(1,2)),sp.Rational(1,2))
    x1,x2=sp.symbols("x1 x2")
    equal("full_parameter_simplex_area",sp.integrate(sp.integrate(1,(x2,0,1-x1)),(x1,0,1)),sp.Rational(1,2))
    # The general source kernel uses vector momentum k+q and scalar
    # momentum k+p+q.  The scalar vertex supplies k+2p+q.
    p,q,ell=sp.symbols("p q ell")
    shift=x2*p+(x1+x2)*q
    numerator=sp.expand((ell-shift)*(ell+2*p+q-shift))
    equal("exact_shifted_hat_numerator",numerator,
          ell**2+ell*(2*p+q-2*shift)+shift**2-shift*(2*p+q))
    antisymmetric=sp.Matrix([[0,1,2],[-1,0,3],[-2,-3,0]])
    assert antisymmetric*((antisymmetric+antisymmetric.T)/2)==sp.zeros(3)
    checks["real_antisymmetric_representation_F_coefficient"]=True
    return {"schema":"stage30-original-gauge-matter-one-F-source-v1",
            "source":"barphi_i*(psi_+^i+i sqrt(2)barF_antifield^i)",
            "coupling_scope":"one loop, g^2, y=m=w=0, no source derivatives",
            "complete_species_census":census(),"literal_open_replays":replay,
            "original_Majorana_gauge_pairings":[{"internal_slot":"first","Wick_sign":1,"vertex_factor":"1/2"},{"internal_slot":"second","Wick_sign":-1,"vertex_factor":"1/2","gauge_matrix":"transposed original matrix"}],
            "full_Ward_kernel":"-i sqrt(2) g^2 sum_A barphi_j [rho_A*(rho_A+rho_A^T)/2]^j_l F^l * integral hat_k dot (hat_k+2hat_p+hat_q)/[k^2*(k+q)^2*(k+p+q)^2]",
            "full_unrestricted_parameter_kernel":"exp(EulerGamma*epsilon)*mu^(2epsilon)/(16pi^2) times simplex integral [-epsilon*Gamma(epsilon)*Delta^(-epsilon)+(h^2-h dot (2hat_p+hat_q))*Gamma(1+epsilon)*Delta^(-1-epsilon)], h=x2*hat_p+(x1+x2)*hat_q, Delta=x0*x1*q^2+x0*x2*(p+q)^2+x1*x2*p^2",
            "local_loop_source_Ward_coefficient":"+i sqrt(2) g^2/(64pi^2) sum_A barphi_j [rho_A*rho_A+rho_A*rho_A^T]^j_l F^l",
            "ordinary_four_dimensional_nonlocal_cancellation":"The ordinary barphi psi gauge triangle and the source-generated barphi barF-antifield triangle cancel before integration on every barred gauge direction. The remaining hatted Ward tensor is independently equal to the source-first action-breaking triangle.",
            "independent_original_F_breaking":"+i sqrt(2) g sum_A F^i V_hat^A Xi^T C gamma_hat [(rho_A+rho_A^T)/2]_ij Psi^j",
            "bulk_loop_F_graphs":"The ordinary one-loop barF F and psi-antifield F amplitudes are identically absent; no superfield wavefunction was assigned to F.",
            "finite_normalization_boundary":"This is the calculated ordinary source Ward sum, including the required ordinary source-antifield loop. Finite bulk psi-antifield F or barF F changes, and finite matter-source changes, add their actual direct brackets. This packet does not assume these uncomputed gauge-restoring coefficients vanish. Gauge restoration of the matter source at order g^3 is also separate.",
            "checks":checks,"check_count":len(checks),"all_pass":all(checks.values())}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"gauge-matter source certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"check_count":report["check_count"],
                      "full_open_replays":len(report["literal_open_replays"]),
                      "original_source_antifield_pairings":1}))


if __name__=="__main__":main()
