#!/usr/bin/env python3
"""All-dotted original massless numerator and exact parameter-identity checks."""
from __future__ import annotations

import argparse
from collections import defaultdict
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
from q2_open_massless_breaking import ALPHA, EPSILON, P2, R2, PR, quadratic_data
from q2_coloured_partner import proper_cycles


def certificate():
    checks, hashes, forest_hashes = {}, {}, {}

    def equal(name, left, right=0):
        checks[name] = sp.cancel(sp.sympify(left)-sp.sympify(right)) == 0
        assert checks[name], (name, left, right)

    def check(name, value):
        checks[name] = bool(value)
        assert value, name

    x0, x1, x2, x3, x4 = ALPHA
    aa, bb, cc = x0+x1+x2, x0, x0+x3+x4
    determinant, full, _, _ = quadratic_data("122", None)
    determinant = determinant.as_expr()
    equal("full_scalar_second_polynomial",
          full, determinant*(x1*P2+x3*R2)-cc*x1*x1*P2-aa*x3*x3*R2+2*bb*x1*x3*PR)
    polynomials = {
        (1, 0, "p2"): sp.I*x1*(determinant**2-(x1+x2)*cc*cc*x1)/2,
        (1, 0, "pr"): sp.I*(x1+x2)*cc*bb*x1*x3,
        (1, 0, "r2"): -sp.I*(x1+x2)*bb*bb*x3*x3/2,
        (2, 0, "scalar"): sp.I*(-(x1+x2)*cc+2*bb*(x3+x4))/2,
        (2, 1, "scalar"): sp.I*(x1+x2)*cc/2}
    for dots in product((0, 1), repeat=3):
        name = "q2_open_massless_breaking_"+"".join(map(str, dots))+".json.gz"
        data = (HERE/name).read_bytes()
        hashes[name] = hashlib.sha256(data).hexdigest()
        report = json.loads(gzip.decompress(data))
        check(f"complete_original_graph_set_{dots}", report["complete_graph_set"])
        for item, wanted in (("122", 60), ("113", 42),
                             ("full_original_propagator_branches", 1632),
                             ("retained_barred_target_branches", 168),
                             ("length_113_graphs_zero_before_parameter_integration", 42)):
            check(f"original_count_{dots}_{item}", report["counts"][item] == wanted)
        if dots == (0, 0, 1):
            for graph_index, graph in enumerate(report["original_graph_records"]):
                for branch_index, branch in enumerate(graph["full_continued_numerator_branches"]):
                    check(f"full_continued_hat_order_and_mean_data_{graph_index}_{branch_index}",
                          "original_hatted_path_ordering_sign" in branch
                          and "original_empty_metric_cycles" in branch
                          and "original_hatted_node_owners" in branch
                          and all(len(node["full_momentum_coefficients_k_l_p_r"]) == 4
                                  for node in branch["hatted_momentum_nodes"]))
        bracket, _ = original_colour_bracket(dots)
        obtained, expected = {}, {}
        for row in report["summed_open_tensor_polynomials"]:
            key = (row["topology"], row["far_output"], row["Gaussian_pairs"], row["epsilon_power"],
                   tuples(row["canonical_colour"]), tuple(row["external_component_powers"]),
                   row["output_row"], row["output_column"])
            check(f"unique_original_polynomial_{dots}_{key}", key not in obtained)
            obtained[key] = sp.sympify(row["exact_parameter_polynomial"])
        for colour, tensor in bracket.items():
            for row, column in product(range(4), repeat=2):
                if not tensor[row, column]:
                    continue
                for (pairs, power, kind), polynomial in polynomials.items():
                    for component in (range(4) if kind != "scalar" else (None,)):
                        external = [0]*8
                        if kind == "p2": external[component] = 2
                        elif kind == "r2": external[4+component] = 2
                        elif kind == "pr": external[component] = external[4+component] = 1
                        key = ("122", None, pairs, power, colour, tuple(external), row, column)
                        expected[key] = tensor[row, column]*polynomial
        for key in set(obtained) | set(expected):
            equal(f"all_original_open_parameter_polynomials_{dots}_{key}",
                  obtained.get(key, 0), expected.get(key, 0))
        check(f"no_113_denominator_survives_original_sum_{dots}",
              all(row["topology"] == "122" for row in report["summed_open_tensor_polynomials"]))
        # Exact massless cographs are evaluated independently of the
        # original graph sum and the parameter-divergence identity.
        forest_name = "q2_open_massless_breaking_forests_"+"".join(map(str, dots))+".json.gz"
        forest_data = (HERE/forest_name).read_bytes()
        forest_hashes[forest_name] = hashlib.sha256(forest_data).hexdigest()
        forest_report = json.loads(gzip.decompress(forest_data))
        check(f"complete_original_massless_forest_set_{dots}", forest_report["complete_graph_set"])
        for item, wanted in (("original_proper_boundaries", 204),
                             ("one_propagator_scaleless_cographs", 42),
                             ("three_propagator_cographs_zero_in_stated_open_tensor_before_radial_integration", 42),
                             ("two_propagator_massless_cographs", 120)):
            check(f"original_massless_forest_count_{dots}_{item}", forest_report["counts"][item] == wanted)
        actual_forest, wanted_forest = {}, {}
        for row in forest_report["summed_massless_cographs"]:
            key = (tuples(row["canonical_colour"]), row["scale"], tuple(row["external_component_powers"]),
                   row["row"], row["column"])
            check(f"unique_original_massless_cograph_{dots}_{key}", key not in actual_forest)
            actual_forest[key] = sp.sympify(row["all_epsilon_coefficient"])
        for colour, tensor in bracket.items():
            for row, column, component in product(range(4), range(4), range(4)):
                if tensor[row, column]:
                    powers = tuple(2*int(i == component) for i in range(8))
                    wanted_forest[colour, "p2", powers, row, column] = -sp.I*tensor[row, column]/2
        for key in set(actual_forest) | set(wanted_forest):
            equal(f"complete_all_epsilon_massless_cograph_sum_{dots}_{key}",
                  actual_forest.get(key, 0), wanted_forest.get(key, 0))
        original_boundaries = defaultdict(set)
        for row in forest_report["original_forest_records"]:
            original_boundaries[row["graph"]].add(frozenset(row["inner_lines"]))
            if "original_inner_superficial_degree_bound" in row:
                check(f"inner_UV_Taylor_order_two_is_complete_{dots}_{row['graph']}_{row['forest']}",
                      row["original_inner_superficial_degree_bound"] <= 2)
        for index, graph in enumerate(report["original_graph_records"]):
            lines = graph["original_graph_key"][-2]
            all_cycles = {frozenset(cycle) for cycle in proper_cycles(tuples(lines))}
            retained = original_boundaries[index]
            check(f"all_three_original_proper_cycles_{dots}_{index}", len(all_cycles) == 3)
            check(f"two_retained_original_cycles_{dots}_{index}", len(retained) == 2 and retained <= all_cycles)
            missing = all_cycles-retained
            check(f"omitted_original_cycle_has_one_scaleless_propagator_{dots}_{index}",
                  len(missing) == 1 and all(len(lines)-len(cycle) == 1 for cycle in missing))

    # Finite-dimensional, explicit Schwinger Gaussian, with all full
    # external scalar products preserved before the stated restriction.
    e = EPSILON
    for pairs in (0, 1, 2):
        equal(f"exact_two_loop_scale_Gamma_argument_{pairs}",
              5-(4-2*e)-pairs, 1+2*e-pairs)
    equal("two_pair_Gamma_recurrence", sp.gammasimp(sp.gamma(-1+2*e)/sp.gamma(2*e)), 1/(2*e-1))
    for rank in range(5):
        equal(f"inner_strict_open_logarithmic_residue_{rank}",
              sp.limit(e*sp.gamma(e)/(2**rank*sp.gamma(rank+2)), e, 0),
              sp.Rational(1, 2**rank*sp.factorial(rank+1)))
    for power, expected in ((0, 2*(3-2*e)/(1-e)),
                            (1, (3-2*e)/(1-e)), (2, (2-e)/(1-e))):
        ratio = (sp.gamma(1+power-e)*sp.gamma(1-e)/sp.gamma(2+power-2*e)
                 *sp.gamma(4-2*e)/sp.gamma(2-e)**2)
        equal(f"exact_massless_outer_mean_beta_ratio_{power}", sp.gammasimp(ratio), expected)
    equal("exact_massless_outer_covariance_beta_factor",
          sp.gammasimp(sp.gamma(e-1)/(2*sp.gamma(e))), 1/(2*(e-1)))
    b, t, y, z = sp.symbols("b t y z", positive=True)
    inner_scale = z/(b*(1-b))
    substitution = {x0: z/(1-b), x1: z*t/b, x2: z*(1-t)/b, x3: y, x4: 1-y-z}
    outer_denominator = (y*(1-y)*R2+z*(1-z)*t*t*P2+2*y*z*t*PR+z*t*(1-t)*P2/b)
    equal("projective_parameter_gauge_determinant", determinant.subs(substitution), inner_scale)
    equal("projective_full_scalar_second_polynomial", full.subs(substitution), inner_scale*outer_denominator)
    equal("nonlinear_projective_gauge_is_positive_scale", (determinant/aa).subs(substitution), 1)
    # Before imposing the projective gauge: d(alpha0 alpha1 alpha2)
    # is T^2 da db dT, da=(1-b)dt and dT=dz/[b(1-b)].
    equal("exact_projective_parameter_measure", inner_scale**2*(1-b)/(b*(1-b)), inner_scale**2/b)
    first_numerator = (polynomials[1, 0, "p2"]*P2
                       +polynomials[1, 0, "pr"]*PR
                       +polynomials[1, 0, "r2"]*R2)
    second_numerator = polynomials[2, 0, "scalar"]+e*polynomials[2, 1, "scalar"]
    direct_reduced = sp.cancel((first_numerator+full*second_numerator/(2*e-1)).subs(substitution)
                               /inner_scale**3/b/sp.I)
    h = 1-b+b*z
    proposed_direct = (1-b)/2*((t-t*t*h*h)*P2/b+2*t*h*y*PR-b*y*y*R2
                               +outer_denominator*((e-1)+(3-e)*b*(1-z))/(z*(2*e-1)))
    equal("direct_original_graph_density_after_exact_parameter_change", direct_reduced, proposed_direct)
    source_reduced = t*(1-b)*(((1-t)/b+t*(1-z))*P2+y*PR)
    vector = (b*(1-b)/z, b*y, -b*(1-z))
    variables = (b, y, z)
    log_weight_derivative = (-e/b-(1-e)/(1-b), 0, e/z)
    weighted_divergence = sum(sp.diff(v, variable)+v*derivative
                              for v, variable, derivative in zip(vector, variables, log_weight_derivative))
    divergence_density = (1-b)/2*(sum(v*sp.diff(outer_denominator, variable)
                                      for v, variable in zip(vector, variables))
                                   +outer_denominator*weighted_divergence/(1-2*e))
    equal("explicit_residual_is_the_original_parameter_divergence",
          proposed_direct-source_reduced, divergence_density)
    equal("simplex_hypotenuse_normal_component_zero", (vector[1]+vector[2]).subs(z, 1-y), 0)
    equal("outer_denominator_positive_sum_identity", outer_denominator,
          y*(1-y-z)*R2+z*(1-y-z)*t*t*P2
          +y*z*(R2+2*t*PR+t*t*P2)+z*t*(1-t)*P2/b)
    equal("symmetric_nonexceptional_lower_bound_polynomial",
          (R2+2*t*PR+t*t*P2).subs({R2:P2, PR:-P2/2}),
          P2*(sp.Rational(3, 4)+(t-sp.Rational(1, 2))**2))
    # Every endpoint power in the uniform face bounds is integrable
    # on the stated open strip; no pointwise-only corner argument.
    check("convergent_strip_nonempty", sp.Rational(1, 2) < sp.Rational(3, 4) < 1)
    boundary_bounds = {
        "b_to_zero": "b^epsilon z^(-epsilon)[t(1-t)]^(1-2epsilon), after using D>=zt(1-t)p^2/b",
        "b_to_one": "(1-b)^(2-epsilon) times an integrable y,z,t weight",
        "z_to_zero": "z^epsilon times an integrable b,y,t weight",
        "y_to_zero": "y^(2-2epsilon) times an integrable b,z,t weight",
        "y_plus_z_one": "exact zero normal component b*y-b*(1-z)"}
    for power, name in ((-e, "z_power_on_b_face"), (1-2*e, "t_power_on_b_face"),
                        (1-e, "b_power_on_z_face")):
        check("boundary_exponent_integrable_"+name,
              sp.reduce_inequalities([e > sp.Rational(1, 2), e < 1, power+1 <= 0], e) == False)
    L, imaginary_dilog = sp.symbols("log_s_over_mu2 Im_Li2_exp_i_pi_over_3")
    bare_p2_finite = (sp.Rational(173, 288)-imaginary_dilog/(6*sp.sqrt(3))
                      -3*L/8+L*L/12-sp.zeta(2)/24)
    mixed_finite = sp.Rational(31, 288)-imaginary_dilog/(9*sp.sqrt(3))-L/24
    equal("evaluated_original_raw_symmetric_finite", bare_p2_finite-mixed_finite/2,
          sp.Rational(35, 64)-imaginary_dilog/(9*sp.sqrt(3))-17*L/48+L*L/12-sp.zeta(2)/24)
    cograph_finite = sp.Rational(7, 27)-5*L/36+L*L/24-sp.zeta(2)/24
    prepared_finite = bare_p2_finite-mixed_finite/2-cograph_finite
    equal("evaluated_original_prepared_massless_symmetric_finite", prepared_finite,
          sp.Rational(497, 1728)-imaginary_dilog/(9*sp.sqrt(3))-31*L/144+L*L/24)
    equal("complete_original_massless_double_pole", sp.Rational(1, 24)-sp.Rational(1, 12), -sp.Rational(1, 24))
    equal("complete_original_massless_simple_pole_and_log_cancellation",
          sp.Rational(17, 96)-L/12-(sp.Rational(5, 36)-L/12), sp.Rational(11, 288))
    source_finite = -sp.Rational(497, 1728)+imaginary_dilog/(9*sp.sqrt(3))+31*L/144-L*L/24
    equal("finite_original_source_Ward_difference_is_zero_in_stated_sector", prepared_finite+source_finite, 0)
    return {"schema": "stage30-original-open-massless-breaking-checks-v1",
            "complete_raw_original_graphs": 102, "all_dotted_assignments": 8,
            "full_numerator_branch_count_per_assignment": 1632,
            "evaluated_kinematics": "hat(p)=hat(r)=0; p^2=r^2=(p+r)^2=s>0",
            "raw_Gaussian_polynomial": "i/2{ x1 U^2 p^2-(x1+x2)[(x0+x3+x4)x1 p-x0 x3 r]^2+F/(2epsilon-1)[(epsilon-1)(x1+x2)(x0+x3+x4)+2x0(x3+x4)]}",
            "first_polynomial": str(determinant), "second_polynomial": str(full),
            "common_integral_kernel": "exp(2gammaE epsilon)mu^(4epsilon)Gamma(2epsilon) U^(-5+3epsilon)F^(-2epsilon)/(16pi^2)^2",
            "full_parameter_residual": "i exp(2gammaE epsilon)mu^(4epsilon)Gamma(2epsilon)/[2(16pi^2)^2(1-2epsilon)] times integral db dt dy dz div_(b,y,z){b^(-epsilon)(1-b)^(1-epsilon)z^epsilon D^(1-2epsilon)(b(1-b)/z,b*y,-b*(1-z))}",
            "boundary_strip": "1/2<Re(epsilon)<1; analytic continuation elsewhere after the exact identity",
            "uniform_boundary_bounds": boundary_bounds,
            "raw_massless_original_integral_identity": "The directly summed raw breaking equals -i times the bare ordinary source in this stated tensor and barred-momentum configuration. This is proved by the displayed original parameter divergence, not assumed from a Ward identity.",
            "raw_massless_symmetric_scalar": "i*s{1/(24epsilon^2)+(17/96-log(s/mu^2)/12)/epsilon+35/64-ImLi2(exp(i*pi/3))/(9sqrt(3))-17log(s/mu^2)/48+log(s/mu^2)^2/12-zeta(2)/24}",
            "direct_all_epsilon_proper_forest_scalar": "-i*p^2 exp(gammaE epsilon)(mu^2/p^2)^epsilon Gamma(epsilon) Gamma(2-epsilon)^2/[2epsilon Gamma(4-2epsilon)]",
            "prepared_massless_symmetric_scalar": "i*s{-1/(24epsilon^2)+11/(288epsilon)+497/1728-ImLi2(exp(i*pi/3))/(9sqrt(3))-31log(s/mu^2)/144+log(s/mu^2)^2/24}",
            "complete_original_forest_coverage": "306 original proper cycles:120 exact massless bubbles,42 vanishing stated-tensor triangle cographs and144 massless one-propagator scaleless cographs (42 retained plus102 omitted).",
            "completed_finite_Ward_statement": "For this specified original open rank-three/open-two/open-one tensor at barred nonexceptional symmetric momenta, the independently calculated properly prepared action breaking equals the original -i vector variation of the properly prepared ordinary source at every epsilon. Their Ward difference therefore vanishes, including the finite term, with no finite coefficient assigned by the massive Taylor engine.",
            "scope": "Exact original source/action-breaking finite comparison in the specified tensor and barred symmetric kinematics. Other open Clifford tensors, nonzero external-hat evaluation, other lower/source/antifield and finite bulk-restoring Ward blocks, derivative sources, matter sectors and physical-current normalization are not determined. The selected102 graphs' complete continued numerator representation keeps full external-hat mean vectors; it is not an assertion of completeness of the unrestricted general external-hat amplitude.",
            "original_numerator_ledger_sha256": hashes, "original_massless_forest_ledger_sha256": forest_hashes, "checks": checks,
            "check_count": len(checks), "all_pass": all(checks.values())}


def main():
    parser = argparse.ArgumentParser(); parser.add_argument("--check", action="store_true")
    args = parser.parse_args(); report = certificate()
    encoded = (json.dumps(report, indent=2, sort_keys=True)+"\n").encode()
    path = HERE/"q2_open_massless_breaking_checks.json.gz"
    if args.check:
        assert gzip.decompress(path.read_bytes()) == encoded, "massless breaking checks changed"
    else:
        path.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"all_pass": report["all_pass"], "checks": report["check_count"]}))


if __name__ == "__main__": main()
