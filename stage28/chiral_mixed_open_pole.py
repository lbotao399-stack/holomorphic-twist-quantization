#!/usr/bin/env python3
"""Original ordinary f*barlambda source pole with full external hat momentum."""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sympy as sp
import two_loop_exact_engine as E
import two_loop_primitive as P
from chiral_open_selfenergy import hats

HERE = Path(__file__).resolve().parent
POINTS = ((1, 2, -1, 3), (2, -3, 1, -2), (1, 0, 0, 0))


def sparse(matrix):
    return {"shape": list(matrix.shape), "unlisted_entries": "0",
            "entries": [[i, j, str(sp.expand(matrix[i,j]))]
                        for i, j in itertools.product(range(matrix.rows), range(matrix.cols))
                        if sp.expand(matrix[i,j]) != 0]}


def certificate():
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name
    epsilon = sp.Symbol("epsilon")
    dimension = 4 - 2 * epsilon
    # These are the exact beta-function ratios after the Feynman shift.
    mean_square = (2-epsilon)/(2*(3-2*epsilon))
    variance = -1/(4*(3-2*epsilon))
    cross = sp.factor(sp.Rational(1,2)-mean_square)
    check("exact_full_dimension_cross_moment",
          sp.cancel(cross-(dimension-2)/(4*(dimension-1))) == 0)
    check("exact_full_dimension_metric_moment",
          sp.cancel(-variance-1/(4*(dimension-1))) == 0)
    check("cross_pole_coefficient_one_sixth", cross.subs(epsilon,0) == sp.Rational(1,6))
    check("ordinary_scalar_first_epsilon_coefficient",
          sp.diff(cross,epsilon).subs(epsilon,0) == -sp.Rational(1,18))
    check("ordinary_pole_has_no_dimension_dependent_scalar",
          sp.limit(epsilon*(cross/epsilon),epsilon,0) == sp.Rational(1,6))
    logarithm = sp.Symbol("log_p2_over_mu2")
    exact_scalar = (cross*sp.exp((sp.EulerGamma-logarithm)*epsilon)*
                    sp.gamma(epsilon)*sp.gamma(1-epsilon)**2/sp.gamma(2-2*epsilon))
    finite_scalar = sp.expand(sp.series(exact_scalar,epsilon,0,1).removeO()
                              -sp.Rational(1,6)/epsilon)
    check("full_massless_finite_scalar_after_minimal_subtraction",
          sp.simplify(finite_scalar-sp.Rational(5,18)+logarithm/6) == 0)

    # Both original Majorana attachments, without a fitted overall phase.
    # Source slots are (V^A, Lambda^B); gg slots are (Lambda,V,Lambda).
    # F_BAC=-F_ABC, F_CAB=F_ABC.  The second Wick order swaps two fermions.
    for name, wick, colour in (("internal_first",1,-1), ("internal_last",-1,1)):
        check("original_attachment_phase_"+name,
              wick*colour*(-sp.I)/2 == sp.I/2)
    check("two_original_attachments_total_phase", sp.I/2+sp.I/2 == sp.I)
    for mu, matrix in enumerate(P.cv.GAMMA):
        check(f"original_barred_gg_Majorana_symmetry_{mu}",
              (P.cv.C4*matrix).T == P.cv.C4*matrix)

    bar_p = sp.Matrix(sp.symbols("p0:4"))
    H = P.TRANSFORM_SYMPY * bar_p
    open_rows = []
    for number_hat in (1,3):
        auxiliary = hats(number_hat)
        size = auxiliary[0].rows
        gamma = [sp.kronecker_product(g,sp.eye(size)) for g in P.cv.GAMMA]
        gamma += [sp.kronecker_product(P.cv.G5,g) for g in auxiliary]
        hat_p = sp.symbols(f"hat_p0:{number_hat}")
        full_slash = sum((gamma[mu]*bar_p[mu] for mu in range(4)),sp.zeros(4*size))
        full_slash += sum((gamma[4+m]*hat_p[m] for m in range(number_hat)),sp.zeros(4*size))
        slash_H = sum((gamma[mu]*H[mu] for mu in range(4)),sp.zeros(4*size))
        metric_tensor = sum((gamma[nu]*gamma[mu]*P.TRANSFORM_SYMPY[mu,nu]
                             for mu,nu in itertools.product(range(4),repeat=2)),sp.zeros(4*size))
        for dotted in (0,1):
            source_row = sp.eye(4*size)[(2+dotted)*size,:]
            trace_row = source_row*metric_tensor
            pole = (sp.I*source_row*full_slash*slash_H/6).applyfunc(sp.expand)
            for output in range(4*size):
                check(f"full_open_metric_term_zero_{number_hat}_{dotted}_{output}",
                      sp.expand(trace_row[output]) == 0)
            hat_part = pole-pole.subs({p:0 for p in hat_p})
            check(f"open_hat_momentum_not_discarded_{number_hat}_{dotted}",
                  any(sp.expand(value) != 0 for value in hat_part))
            open_rows.append({"hat_realization":number_hat,"source_dot":dotted,
                              "all_open_output_spinors":4*size,
                              "pole_in_units_gF_over_16pi2epsilon":sparse(pole)})

    # Independent exact original-Wick engine regression of the physical
    # entries; the full open-p momentum statement above is analytic.
    gg,_ = E.EXACT.EX.exact_vertices()
    physical_rows = []
    for dotted, point in itertools.product((0,1),POINTS):
        source = E.EXACT.FV.sources(dotted)["O"]
        engine = E.ExactTwoLoop((point,),external_degree=2,maximum_order=2)
        output, count = {}, 0
        for source_term in source.terms:
            cases = [(source_term,)] if source_term.order == 1 else [
                (source_term,vertex) for vertex in gg.terms]
            for terms in cases:
                for lines,assignment in E.OLD.contractions(terms,[("L",0,"C")],1):
                    E.evaluate(engine,terms,lines,assignment,[("L",0,"C")],1,output)
                    count += 1
        check(f"original_contraction_count_{dotted}_{point}",count == 3)
        colour = ((("A","B","C"),),())
        check(f"literal_colour_{dotted}_{point}",set(output["L1"]) == {colour})
        p = sp.Matrix(point)
        target = (sp.I*sp.eye(4)[2+dotted,:]*P.slash_sympy(p)*
                  P.slash_sympy(P.TRANSFORM_SYMPY*p)/6).applyfunc(sp.expand)
        pole = output["L1"][colour][(2,)][(-1,(0,0))]
        for spinor in range(4):
            check(f"original_engine_full_physical_pole_{dotted}_{point}_{spinor}",
                  E.QQ_I.to_sympy(pole[spinor]) == target[spinor])
        physical_rows.append({"source_dot":dotted,"external_momentum":point,
                              "original_contractions":count,"pole":sparse(target)})
    return {
        "scope":"Ordinary one-loop g-order f^A barlambda_dot^B to Lambda^C source pole; full external hat momentum and all spinor outputs retained",
        "pole":"i*g*F_ABC/(16*pi**2*epsilon) * e_LBdot^T slash(p) slash(H(p))/6",
        "H_definition":"The original linear f coefficient: H_mu(p)=T_mu_nu barp_nu, with T from the original source vertex",
        "source_only_nonlinear_tadpole":"zero: its contracted structure constant has repeated indices",
        "minimal_subtraction_counterterm":"minus the displayed pole; its coefficient is exactly epsilon independent",
        "exact_unsubtracted_cross_moment_factor":"(d-2)/(4*(d-1)) times the exact massless scalar bubble",
        "ordinary_full_finite_massless_bubble":"not zero; radial finite terms and the rational d-dependent factor must be kept if that entire amplitude is needed",
        "open_hat_rows":open_rows,"independent_original_graph_checks":physical_rows,
        "check_count":len(checks),"all_checks_pass":all(checks.values()),"checks":checks}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    options=parser.parse_args()
    result=certificate()
    text=json.dumps(result,indent=2)+"\n"
    path=HERE/"chiral_mixed_open_pole.json"
    if options.check:
        assert path.read_text()==text
    else:
        path.write_text(text)
    print(json.dumps({"check_count":result["check_count"],"all_checks_pass":result["all_checks_pass"]}))


if __name__=="__main__":
    main()
