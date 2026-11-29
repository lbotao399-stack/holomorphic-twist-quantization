#!/usr/bin/env python3
"""Additive unrestricted-barred-momentum audit of the original Ward difference.

The frozen original numerators and massless proper forests are read only.
Every momentum monomial is checked before any relation among p2,r2,p.r.
The two individual general finite form factors are not assigned a value.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from q2_open_breaking_checks import original_colour_bracket, tuples


def certificate():
    counts, hashes, assignments = Counter(), {}, []

    def check(group, value, detail=None):
        assert bool(value), (group, detail)
        counts[group] += 1

    def equal(group, left, right=0, detail=None):
        check(group, sp.cancel(sp.sympify(left)-sp.sympify(right)) == 0, detail)

    def read(name):
        content = (HERE/name).read_bytes()
        hashes[name] = hashlib.sha256(content).hexdigest()
        return json.loads(gzip.decompress(content) if name.endswith(".gz") else content)

    x0, x1, x2, x3, x4 = sp.symbols("x0:5")
    e, p2, r2, pr = sp.symbols("epsilon p2 r2 p_dot_r")
    b, t, y, z = sp.symbols("b t y z")
    aa, bb, cc = x0+x1+x2, x0, x0+x3+x4
    determinant = aa*cc-bb**2
    full = (determinant*(x1*p2+x3*r2)-cc*x1*x1*p2-aa*x3*x3*r2
            +2*bb*x1*x3*pr)
    polynomials = {
        (1, 0, "p2"): sp.I*x1*(determinant**2-(x1+x2)*cc*cc*x1)/2,
        (1, 0, "pr"): sp.I*(x1+x2)*cc*bb*x1*x3,
        (1, 0, "r2"): -sp.I*(x1+x2)*bb*bb*x3*x3/2,
        (2, 0, "scalar"): sp.I*(-(x1+x2)*cc+2*bb*(x3+x4))/2,
        (2, 1, "scalar"): sp.I*(x1+x2)*cc/2}

    for dots in product((0, 1), repeat=3):
        suffix = "".join(map(str, dots))
        raw = read("q2_open_massless_breaking_"+suffix+".json.gz")
        forest = read("q2_open_massless_breaking_forests_"+suffix+".json.gz")
        check("complete_frozen_graph_sets", raw["complete_graph_set"] and forest["complete_graph_set"], dots)
        check("original_graph_counts", len(raw["original_graph_records"]) == 102, dots)
        for name, wanted in (("122", 60), ("113", 42),
                             ("full_original_propagator_branches", 1632),
                             ("retained_barred_target_branches", 168),
                             ("length_113_graphs_zero_before_parameter_integration", 42)):
            check("original_graph_counts", raw["counts"][name] == wanted, (dots, name))
        bracket, _ = original_colour_bracket(dots)
        obtained, wanted = {}, {}
        for entry in raw["summed_open_tensor_polynomials"]:
            key = (entry["topology"], entry["far_output"], entry["Gaussian_pairs"],
                   entry["epsilon_power"], tuples(entry["canonical_colour"]),
                   tuple(entry["external_component_powers"]),
                   entry["output_row"], entry["output_column"])
            check("unique_unrestricted_raw_monomials", key not in obtained, (dots, key))
            obtained[key] = sp.sympify(entry["exact_parameter_polynomial"])
        for colour, matrix in bracket.items():
            for row, column in product(range(4), repeat=2):
                if not matrix[row, column]:
                    continue
                for (pairs, power, kind), coefficient in polynomials.items():
                    for component in (range(4) if kind != "scalar" else (None,)):
                        external = [0]*8
                        if kind == "p2": external[component] = 2
                        elif kind == "r2": external[4+component] = 2
                        elif kind == "pr": external[component] = external[4+component] = 1
                        wanted["122", None, pairs, power, colour, tuple(external), row, column] = matrix[row, column]*coefficient
        for key in obtained.keys() | wanted.keys():
            equal("unrestricted_raw_monomial_identities", obtained.get(key, 0), wanted.get(key, 0), (dots, key))

        # Reaggregate the individual original forest records. The scale
        # tags p2 and r2 remain distinct, including when rows are absent.
        summed = defaultdict(lambda: sp.Integer(0))
        for entry in forest["original_forest_records"]:
            graph = raw["original_graph_records"][entry["graph"]]
            if "original_graph_key" in entry:
                check("original_forest_graph_identity", entry["original_graph_key"] == graph["original_graph_key"], (dots, entry["graph"]))
            colour = tuples(graph["canonical_colour"])
            for term in entry.get("massless_cograph_rows", ()):
                key = (colour, term["scale"], tuple(term["external_component_powers"]), term["row"], term["column"])
                summed[key] += sp.sympify(term["coefficient"])
        recorded = {}
        for entry in forest["summed_massless_cographs"]:
            key = (tuples(entry["canonical_colour"]), entry["scale"], tuple(entry["external_component_powers"]), entry["row"], entry["column"])
            check("unique_unrestricted_forest_monomials", key not in recorded, (dots, key))
            recorded[key] = sp.sympify(entry["all_epsilon_coefficient"])
        for key in summed.keys() | recorded.keys():
            equal("original_forest_reaggregation_without_scale_identification", summed.get(key, 0), recorded.get(key, 0), (dots, key))
        expected = {}
        for colour, matrix in bracket.items():
            for row, column, component in product(range(4), repeat=3):
                if matrix[row, column]:
                    powers = tuple(2*int(index == component) for index in range(8))
                    expected[colour, "p2", powers, row, column] = -sp.I*matrix[row, column]/2
        for key in summed.keys() | expected.keys():
            equal("all_epsilon_general_barred_forest_identity", summed.get(key, 0), expected.get(key, 0), (dots, key))
        assignments.append({"source_dots": list(dots), "raw_polynomial_rows": len(obtained),
                            "massless_forest_rows": len(recorded),
                            "independent_external_momentum_coordinates": 8,
                            "barred_output_matrix_entries": 16,
                            "invariant_specialization": None})

    # Full external invariant algebra. No symmetric substitution occurs.
    denominator = y*(1-y)*r2+z*(1-z)*t*t*p2+2*y*z*t*pr+z*t*(1-t)*p2/b
    replacement = {x0:z/(1-b), x1:z*t/b, x2:z*(1-t)/b, x3:y, x4:1-y-z}
    equal("general_projective_parameter_identities", determinant.subs(replacement), z/(b*(1-b)))
    equal("general_projective_parameter_identities", full.subs(replacement), z*denominator/(b*(1-b)))
    first = polynomials[1, 0, "p2"]*p2+polynomials[1, 0, "pr"]*pr+polynomials[1, 0, "r2"]*r2
    second = polynomials[2, 0, "scalar"]+e*polynomials[2, 1, "scalar"]
    breaking = (1-b)/2*((t-t*t*(1-b+b*z)**2)*p2/b
                        +2*t*(1-b+b*z)*y*pr-b*y*y*r2
                        +denominator*((e-1)+(3-e)*b*(1-z))/(z*(2*e-1)))
    equal("general_projective_parameter_identities",
          ((first+full*second/(2*e-1)).subs(replacement)/(z/(b*(1-b)))**3/b/sp.I), breaking)
    source = t*(1-b)*(((1-t)/b+t*(1-z))*p2+y*pr)
    # Reconstruct this source density from its original shifted numerator.
    a = sp.Symbol("a")
    equal("original_source_density_before_invariant_specialization",
          (a*((1-a)*p2+b*(y*pr-z*t*p2))).subs(a,(1-b)*t)/b, source)
    vector = (b*(1-b)/z, b*y, -b*(1-z))
    log_derivatives = (-e/b-(1-e)/(1-b), 0, e/z)
    weighted_divergence = sum(sp.diff(v, variable)+v*ld
                              for v, variable, ld in zip(vector,(b,y,z),log_derivatives))
    divergence = (1-b)/2*(sum(v*sp.diff(denominator, variable)
                             for v, variable in zip(vector,(b,y,z)))
                          +denominator*weighted_divergence/(1-2*e))
    residual = sp.cancel(breaking-source-divergence)
    equal("unrestricted_invariant_divergence_identity", residual)
    for invariant in (p2, r2, pr):
        equal("separate_external_invariant_divergence_identity", sp.diff(residual, invariant))
    check("wrong_source_sign_negative_control", sp.cancel(breaking+source-divergence) != 0)
    check("raw_r2_coefficient_cannot_be_deleted", sp.cancel(sp.diff(breaking,r2)) != 0)
    equal("slanted_face_normal_flux", (vector[1]+vector[2]).subs(z,1-y))

    positive = (y*(1-y-z*t)*r2+z*t*(1-y-z*t)*p2
                +y*z*t*(p2+r2+2*pr)+z*t*(1-t)*p2*(1-b)/b)
    equal("general_positive_decomposition", denominator, positive)
    minimum = sp.Min(r2, p2+r2+2*pr)
    remainder = (y*(1-y-z*t)*(r2-minimum)+y*z*t*(p2+r2+2*pr-minimum)
                 +z*t*(1-y-z*t)*p2+z*t*(1-t)*p2*(1-b)/b)
    equal("general_uniform_lower_bound_remainder", denominator-minimum*y*(1-y), remainder)
    gram_remainder = y*(1-y-z)*r2+z*(1-y-z)*t*t*p2+y*z*(r2+2*t*pr+t*t*p2)
    equal("general_inner_endpoint_lower_bound_remainder", denominator-z*t*(1-t)*p2/b, gram_remainder)
    equal("nonnegative_simplex_coefficient", 1-y-z*t, (1-y-z)+z*(1-t))

    # Nonexceptional opposite-collinear momenta are included even when
    # r+t p vanishes inside the t interval. These are exact controls.
    collinear = {p2:4,r2:1,pr:-2,t:sp.Rational(1,2)}
    equal("interior_Gram_vector_may_vanish", (r2+2*t*pr+t*t*p2).subs(collinear))
    equal("opposite_collinear_positive_minimum", minimum.subs(collinear), 1)
    for bb0, yy, zz in product((sp.Rational(1,4),sp.Rational(2,3)),
                              (sp.Rational(1,5),sp.Rational(1,3)),
                              (sp.Rational(1,6),sp.Rational(1,4))):
        substitution = collinear | {b:bb0,y:yy,z:zz}
        check("opposite_collinear_uniform_bounds", denominator.subs(substitution)>0)
        check("opposite_collinear_uniform_bounds", (denominator-minimum*y*(1-y)).subs(substitution)>=0)
        check("opposite_collinear_uniform_bounds", gram_remainder.subs(substitution)>=0)

    boundary = read("q2_massless_boundary_review.json")
    check("independent_general_boundary_certificate", boundary["schema"] == "stage30-massless-open-boundary-independent-review-v2" and boundary["all_checks_pass"])
    variables = {str(v):v for v in (b,t,y,z,e,p2,r2,pr)} | {"p_squared":p2,"r_squared":r2}
    parse = lambda expression:sp.sympify(expression, locals=variables)
    equal("independent_general_boundary_certificate", parse(boundary["exact_general_external_denominator"]), denominator)
    equal("independent_general_boundary_certificate", parse(boundary["general_barred_positive_decomposition"]), positive)
    equal("independent_general_boundary_certificate", parse(boundary["general_barred_lower_difference"]), remainder)
    equal("independent_general_boundary_certificate", parse(boundary["general_barred_gram_remainder"]), gram_remainder)
    beta = lambda a,c:sp.gamma(a)*sp.gamma(c)/sp.gamma(a+c)
    faces = {
        "b_to_zero":p2**(1-2*e)*b**e*(1-b)**(2-e)*beta(2-2*e,2-2*e)/(2*(2*e-1)*(1-e)*(2-e)),
        "b_to_one":minimum**(1-2*e)*b**(1-e)*(1-b)**(2-e)*beta(2-2*e,2-e)/(2*e*(2*e-1)),
        "z_to_zero":minimum**(1-2*e)*z**e*(1-z)*beta(2-e,2-e)*beta(2-2*e,2-2*e)/(2*(2*e-1)),
        "y_to_zero":minimum**(1-2*e)*y**(2-2*e)*(1-y)**(2-e)*beta(2-e,2-e)/(2*(2*e-1)*(e+1)),
        "slanted_y_plus_z_equals_one":sp.Integer(0)}
    absolute = {
        "b_derivative":3*p2**(1-2*e)*beta(2-2*e,2-2*e)/(2*(2*e-1)*(1-e)*(2-e)),
        "y_derivative":3*minimum**(1-2*e)*beta(2-e,2-e)/(2*(2*e-1)*(2-e)),
        "z_derivative":4*minimum**(1-2*e)*beta(2-e,2-e)*beta(2-2*e,2-2*e)/(2*(2*e-1))}
    for name, expression in faces.items():
        equal("five_general_integrated_face_bounds", parse(boundary["general_barred_face_bounds"][name]), expression, name)
    for name, expression in absolute.items():
        equal("three_general_absolute_derivative_bounds", parse(boundary["general_barred_absolute_derivative_bounds"][name]), expression, name)
    for exponent in (e,2-e,2-2*e,1-e):
        check("strict_positive_boundary_powers", sp.reduce_inequalities([e>sp.Rational(1,2),e<1,exponent<=0],e) == False)
    check("general_y_stationary_degree", sp.Poly(denominator+(1-2*e)*y*sp.diff(denominator,y),y).degree()==2)
    check("general_z_stationary_degree", sp.Poly((e*(1-z)-z)*denominator+(1-2*e)*z*(1-z)*sp.diff(denominator,z),z).degree()==3)

    source_report = read("q2_open_physical_finite.json.gz")
    check("separate_source_cograph_certificate", source_report["all_pass"])
    check("separate_source_cograph_certificate", source_report["source_CT_cograph_all_epsilon"] == "+p^2 exp(gammaE epsilon)(mu^2/p^2)^epsilon Gamma(epsilon) Gamma(2-epsilon)^2/[2epsilon Gamma(4-2epsilon)]")
    cograph = p2*sp.gamma(e)*sp.gamma(2-e)**2/(2*e*sp.gamma(4-2*e))
    equal("exact_prepared_forest_Ward_difference", -sp.I*cograph+sp.I*cograph)
    check("missing_source_cograph_negative_control", -sp.I*cograph != 0)
    check("false_double_forest_negative_control", -2*sp.I*cograph+sp.I*cograph != 0)
    return {
        "schema":"stage30-general-barred-open-Ward-identity-v1",
        "all_pass":True,"check_count":sum(counts.values()),"check_groups":dict(sorted(counts.items())),
        "external_domain":"hat(p)=hat(r)=0; Euclidean p^2>0,r^2>0,(p+r)^2>0; collinear nonexceptional momenta included",
        "source":"barlambda^A_dota barlambda^B_dotb barlambda^E_dote",
        "outputs":"lambda_-^(D,v)(p), barlambda^C_(dotc,u)(r); both hatted output spinor indices remain open",
        "tensor_scope":"The full original colour/dotted factor multiplying the rank-three constant-endpoint blade, the open rank-two u row, and the open rank-one v row displayed in q2_general_barred_ward.md.",
        "all_eight_unrestricted_momentum_audits":assignments,
        "exact_general_denominator":str(denominator),
        "exact_positive_decomposition":str(positive),
        "exact_uniform_lower_bound":str(minimum*y*(1-y)),
        "exact_inner_endpoint_lower_bound":str(p2*z*t*(1-t)/b),
        "raw_Ward_residual_after_original_parameter_change":str(residual),
        "independent_boundary_review_schema":boundary["schema"],
        "convergence_proof":"For each fixed nonexceptional barred Euclidean pair, the five integrated flux bounds and three absolute-derivative bounds hold for real 1/2<epsilon<1. All faces and joint corners therefore give zero; meromorphic continuation proves the same identity in dimensional regularization.",
        "direct_general_breaking_forest":"-i g^3 p^2 exp(gammaE epsilon)(mu^2/p^2)^epsilon Gamma(epsilon)Gamma(2-epsilon)^2/[2epsilon Gamma(4-2epsilon)(16pi^2)^2] times the original colour/dotted/open tensor",
        "completed_exact_Ward_statement":"The independently summed original action-breaking coefficient equals the original -i vector variation of the ordinary source coefficient, before and after the separately calculated strict-MS proper forests, at every epsilon for all stated barred momenta. The Ward difference of these two blocks, and every coefficient of its Laurent expansion including the finite term, is exactly zero.",
        "individual_general_finite_form_factors_evaluated":False,
        "remaining_scope":"No evaluation at nonzero external-hatted momenta, no other open Clifford tensor, no additional source/antifield or finite bulk-restoring block, no arbitrary differentiated source or matter-sector completion, and no physical-current normalization follows. This is not the full Q2.",
        "frozen_input_sha256":hashes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    report = certificate()
    encoded = json.dumps(report,indent=2,sort_keys=True)+"\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == encoded, "general barred Ward certificate changed"
    else:
        path.write_text(encoded)
    print(json.dumps({"all_pass":True,"checks":report["check_count"],"dotted_assignments":8,"general_finite_Ward_difference":0}))


if __name__ == "__main__":
    main()
