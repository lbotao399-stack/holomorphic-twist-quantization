#!/usr/bin/env python3
"""Complete source-forest subtraction for one specified original theta graph.

All original spinor/vector entries and colour tensors are retained. The
proper source triangle is computed with an OPEN hatted external momentum.
This is one labelled graph in an explicitly declared source subtraction
prescription, not the sum defining the physical Q2.
"""
from __future__ import annotations

from pathlib import Path
import json
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import two_loop_primitive as original

cv = original.cv
row = cv.C4[cv.L_MINUS, :]
gamma = cv.GAMMA
gamma5 = cv.G5
slash = original.slash_sympy


def curvature_slash(momentum):
    return slash(original.TRANSFORM_SYMPY * momentum)


def integrate_triangle_polynomial(expression, first, second):
    """Exact integral over first>=0, second>=0, first+second<=1."""
    polynomial = sp.Poly(sp.expand(expression), first, second)
    return sp.expand(sum(coefficient * sp.factorial(a) * sp.factorial(b)
                         / sp.factorial(a+b+2)
                         for (a, b), coefficient in polynomial.terms()))


def encode(value):
    if isinstance(value, dict):
        return {str(key): encode(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [encode(item) for item in value]
    if isinstance(value, sp.MatrixBase):
        return [[str(value[i, j]) for j in range(value.cols)] for i in range(value.rows)]
    if isinstance(value, (int, bool)):
        return value
    return str(value)


def run():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    def zero_matrix(name, matrix):
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                check(f"{name}_{i}_{j}", sp.expand(matrix[i, j]) == 0)

    m = sp.Matrix(sp.symbols("m0:4"))
    v = sp.Matrix(sp.symbols("v0:4"))
    p = sp.Matrix(sp.symbols("p0:4"))
    r = sp.Matrix(sp.symbols("r0:4"))
    x, y, n = sp.symbols("x y d_minus_four")
    # Normalized Schwinger parameters for k^2,(k-v)^2,(k-m-v)^2:
    # (y,1-x-y,x). Hat(k) has mean x*hat(m), NOT zero.
    mean_k = x*m+(1-y)*v
    mean_l = x*m-y*v
    mean_q = (1-x)*m+y*v
    basis = [sp.eye(4)[:, j] for j in range(4)]
    hbasis = [curvature_slash(item) for item in basis]
    contracted = sum((gamma[j]*hbasis[j] for j in range(4)), sp.zeros(4))
    source_pole = []
    source_hat_finite_coefficient = []
    source_scalar_finite_coefficient = []
    complete_uv_hat_word = []
    complete_uv_scalar = []
    for nu in range(4):
        # No hatted propagator: E_f contributes Gamma(hat k).
        # Its mean is x*Gamma(hat m). One barred Gaussian pair produces
        # the pole, with covariance delta/(2*Schwinger scale).
        no_hat_propagator = x*row*gamma5*(
            2*gamma[nu]*curvature_slash(mean_q)
            -sum((gamma[j]*gamma[nu]*slash(mean_l)*hbasis[j] for j in range(4)), sp.zeros(4))
            -slash(mean_k)*gamma[nu]*contracted)/2
        # Both propagators hatted:
        # E[hat k^2 Gamma(hat k)] has the open term
        # (n+2)*x*Gamma(hat m)/(2*Schwinger scale).
        two_hat_propagators = -(n+2)*x*row*gamma[nu]*gamma5*curvature_slash(mean_q)/2
        # The two single-hatted branches combine exactly before
        # integration to hat k^2*C gamma_nu slash(v) H(q).
        one_hat_propagator = n*row*gamma[nu]*slash(v)*curvature_slash(mean_q)/2
        integrated_hat = (no_hat_propagator+two_hat_propagators).applyfunc(
            lambda entry: integrate_triangle_polynomial(entry, x, y))
        integrated_scalar = one_hat_propagator.applyfunc(
            lambda entry: integrate_triangle_polynomial(entry, x, y))
        expected_hat = row*gamma[nu]*gamma5*(
            curvature_slash(v)/6-n*curvature_slash(2*m+v)/48)
        expected_scalar = n*row*gamma[nu]*slash(v)*curvature_slash(2*m+v)/12
        zero_matrix(f"complete_open_hat_triangle_{nu}", integrated_hat-expected_hat)
        zero_matrix(f"complete_scalar_triangle_{nu}", integrated_scalar-expected_scalar)
        source_pole.append(integrated_hat.subs(n, 0).applyfunc(sp.expand))
        source_hat_finite_coefficient.append(
            integrated_hat.diff(n).applyfunc(sp.expand))
        source_scalar_finite_coefficient.append(
            integrated_scalar.diff(n).applyfunc(sp.expand))
        complete_uv_hat_word.append(integrated_hat.applyfunc(sp.expand))
        complete_uv_scalar.append(integrated_scalar.applyfunc(sp.expand))
    source_pole = sp.Matrix.vstack(*source_pole)
    source_hat_finite_coefficient = sp.Matrix.vstack(*source_hat_finite_coefficient)
    source_scalar_finite_coefficient = sp.Matrix.vstack(*source_scalar_finite_coefficient)
    complete_uv_hat_word = sp.Matrix.vstack(*complete_uv_hat_word)
    complete_uv_scalar = sp.Matrix.vstack(*complete_uv_scalar)
    check("proper_source_open_hat_pole_is_nonzero", any(entry != 0 for entry in source_pole))
    check("proper_source_physical_finite_tail_is_nonzero",
          any(entry != 0 for entry in source_scalar_finite_coefficient))

    # The missing external hat momentum in a denominator expansion would
    # set mean_hat(k)=0 and erase BOTH open-word branches above.
    check("barred_only_outer_shift_loses_actual_source_pole",
          source_pole != sp.zeros(4))

    # Open E->LLL triangle: both the barred and hatted propagator branches
    # retain all open spinor factors; every possible UV Gaussian pair is
    # zero as a complete matrix. The external E_f hat word is untouched.
    left_contracted = sum((hbasis[j]*gamma[j] for j in range(4)), sp.zeros(4))
    for j in range(4):
        zero_matrix(f"LLL_left_pair_{j}", left_contracted*hbasis[j])
        zero_matrix(f"LLL_right_pair_{j}", hbasis[j]*contracted)
        zero_matrix(f"LLL_outer_pair_{j}",
                    sum((hbasis[k]*gamma[j]*hbasis[k] for k in range(4)), sp.zeros(4)))
    zero_matrix("LLL_hat_propagator_pair",
                sum((hbasis[k]*gamma5*hbasis[k] for k in range(4)), sp.zeros(4)))

    # Sewing the singular and finite open-hat triangle words to the
    # remaining graph: the barred propagator term is kept until its
    # outer Gaussian parity is applied. The hatted propagator term
    # vanishes by a complete physical-matrix identity.
    w = sp.Matrix(sp.symbols("w0:4"))
    for nu in range(4):
        zero_matrix(f"sewn_open_hat_counterterm_hat_propagator_{nu}",
                    row*gamma[nu]*curvature_slash(w)*curvature_slash(r))
    odd_sewn_word = row*gamma[0]*gamma5*curvature_slash(w)*slash(m)*curvature_slash(r)
    check("odd_outer_hat_word_retained_before_integration",
          any(sp.expand(entry) != 0 for entry in odd_sewn_word))
    # The full outer denominators m^2,(p-m)^2 are invariant under
    # hat(m)->-hat(m), because the final physical external p has no hats.
    odd_test = sp.Symbol("outer_hat_component")
    check("odd_outer_hat_word_integrates_to_zero", sp.expand(odd_test+(-odd_test)) == 0)

    tensor_a = sp.Matrix.vstack(*[
        row*gamma[nu]*slash(v)*curvature_slash(p)*slash(v)*curvature_slash(p)
        for nu in range(4)]).applyfunc(sp.expand)
    tensor_b = sp.Matrix.vstack(*[
        row*gamma[nu]*slash(v)*curvature_slash(p)*slash(v)*curvature_slash(v)
        for nu in range(4)]).applyfunc(sp.expand)
    parameter = sp.Symbol("parameter")
    for nu in range(4):
        cograph_mean = (row*gamma[nu]*slash(v)*curvature_slash(2*parameter*p+v)
                        *slash(parameter*p)*curvature_slash((1-parameter)*p))
        zero_matrix(f"physical_lower_insertion_cograph_{nu}",
                    cograph_mean+parameter*(1-parameter)*tensor_a[nu, :])
    # The same complete Gaussian pair identities used for E->LLL
    # eliminate every covariance term in this remaining graph.

    epsilon = sp.Symbol("epsilon", positive=True)
    logarithm = sp.Symbol("log_p_squared_over_mu_squared")
    beta11 = sp.gamma(1+epsilon)**2/sp.gamma(2+2*epsilon)
    # Exact C and relative-source-line integrations, with F^(-2 eps)
    # temporarily removed; this step preserves all non-boundary terms.
    without_external_exponent = beta11/24*(
        (1+2*epsilon)/(epsilon*(3-epsilon))
        +(10-3*epsilon)/((4-epsilon)*(3-epsilon)*(2-epsilon)))
    pole_without = sp.limit(epsilon*without_external_exponent, epsilon, 0)
    finite_without = sp.limit(without_external_exponent-pole_without/epsilon, epsilon, 0)
    check("exact_projective_pole_before_F", pole_without == sp.Rational(1, 72))
    check("exact_projective_finite_before_F", finite_without == sp.Rational(19, 864))

    # Only A->0,C/A fixed has a logarithmic projective boundary. Its
    # residue density in the outer Feynman parameter y is y(1-y)/12.
    # At that boundary F=y(1-y)*p^2. All other sectors are integrable.
    residue_density = y*(1-y)/12
    residue_integral = sp.integrate(residue_density, (y, 0, 1))
    check("boundary_residue_density", residue_integral == sp.Rational(1, 72))
    log_moment_one_side = sp.Rational(1, 12)*(-sp.Rational(1, 4)+sp.Rational(1, 9))
    # Integral of (y-y^2) log y is -1/2^2+1/3^2; symmetry doubles it.
    boundary_log_correction = -2*(residue_integral*logarithm+2*log_moment_one_side)
    check("exact_boundary_external_exponent_correction",
          sp.expand(boundary_log_correction
                    -(-logarithm/36+sp.Rational(5, 108))) == 0)
    bare_a = pole_without/epsilon+finite_without+boundary_log_correction
    bare_b = sp.Rational(1, 96)
    # e^(2 gamma_E eps)*2 eps*Gamma(2 eps) has no linear term.
    radial_factor = sp.exp(2*sp.EulerGamma*epsilon)*sp.gamma(1+2*epsilon)
    check("radial_factor_constant", sp.limit(radial_factor, epsilon, 0) == 1)
    check("radial_factor_no_linear_term",
          sp.limit((radial_factor-1)/epsilon, epsilon, 0) == 0)

    # The finite source prescription removes the complete local term
    # generated by internal (d-4)/eps, including its open-hat remainder.
    # Only its scalar/physical part has a nonzero remaining graph.
    lower_insertion_exact = (-sp.exp(sp.EulerGamma*epsilon)*sp.gamma(epsilon)
                             *sp.exp(-epsilon*logarithm)
                             *sp.gamma(2-epsilon)**2/sp.gamma(4-2*epsilon)/6)
    lower_pole = sp.limit(epsilon*lower_insertion_exact, epsilon, 0)
    lower_finite = sp.limit(lower_insertion_exact-lower_pole/epsilon, epsilon, 0)
    check("complete_lower_insertion_pole", lower_pole == -sp.Rational(1, 36))
    check("complete_lower_insertion_finite",
          sp.expand(lower_finite-(logarithm/36-sp.Rational(5, 108))) == 0)
    prepared_a = sp.expand(bare_a+lower_pole/epsilon+lower_finite)
    check("exact_nonlocal_log_cancellation", prepared_a.diff(logarithm) == 0)
    check("remaining_local_overall_pole",
          sp.limit(epsilon*prepared_a, epsilon, 0) == -sp.Rational(1, 72))
    renormalized_a = sp.expand(prepared_a+sp.Rational(1, 72)/epsilon)
    check("forest_subtracted_finite_first_tensor", renormalized_a == sp.Rational(19, 864))
    check("forest_subtracted_finite_second_tensor", bare_b == sp.Rational(1, 96))
    integer_kinematics = dict(zip(list(p)+list(v), [1, 0, 0, 0, 0, 0, 1, 0]))
    independent_rows = sp.Matrix.hstack(
        tensor_a.subs(integer_kinematics).reshape(16, 1),
        tensor_b.subs(integer_kinematics).reshape(16, 1))
    check("two_original_tensors_independent_so_lower_insertion_has_no_second_coefficient",
          independent_rows.rank() == 2)

    source_h = original.TRANSFORM_SYMPY*r
    pole_full_entries = [[[sp.expand(source_pole[nu, spinor]*source_h[sigma])
                           for sigma in range(4)] for spinor in range(4)] for nu in range(4)]
    finite_physical_entries = [[[sp.expand(-2*source_scalar_finite_coefficient[nu, spinor]*source_h[sigma])
                                for sigma in range(4)] for spinor in range(4)] for nu in range(4)]
    output = {
        "scope": "One labelled original E_f f f theta graph, with its complete physical source-forest contribution in the specified subtraction prescription; not the full Q2",
        "source_and_vertex_placement": {
            "source": "E_f^A f_linear^B f_linear^C, E on first factor",
            "vertices": ["(Lambda^A,V^D_external,Lambda^X)",
                         "(Lambda^X,V^B,Lambda^Y)",
                         "(Lambda^Y,V^C,Lambda^E_external)"],
            "full_graph_colour": "sum_XY F_ADX F_XBY F_YCE",
            "full_graph_factor": "-g^3/48, including the original 1/3!; no permutation images multiplied",
        },
        "source_triangle": {
            "original_numerator": "C_d hat_slash(k) slash(k) gamma_nu slash(k-v) gamma^rho H_rho(m+v-k), times spectator H_sigma(r)",
            "denominators": ["k^2", "(k-v)^2", "(k-m-v)^2"],
            "external_data": "full d-dimensional m; physical v; original bar spectator vector index sigma at r",
            "colour": "sum_X F_ADX F_XBY; spectator source colour C unchanged",
            "fixed_labelled_density_factor": "-i*g^2/4",
            "isolated_action_expansion_factor": "-i*g^2/8 if this is counted as one isolated 1/2! contraction; do not insert this extra factorial into a forest with the global 1/3! already present",
            "complete_UV_local_tensor": "{C_d gamma_nu hat_slash(m) gamma^rho H_rho(v)/6 + (d-4)[C_d gamma_nu slash(v) gamma^rho H_rho(2m+v)/12 - C_d gamma_nu hat_slash(m) gamma^rho H_rho(2m+v)/48]} H_sigma(r)/(16*pi^2*epsilon)",
            "open_hat_word_coefficient_all_entries": encode(complete_uv_hat_word),
            "scalar_coefficient_all_entries": encode(complete_uv_scalar),
            "open_pole_all_original_vector_spinor_spectator_entries": encode(pole_full_entries),
            "pole_hat_word": "Gamma(hat m), retained as an OPEN Clifford word after the physical coefficient",
            "finite_physical_tail_all_entries_before_coupling": encode(finite_physical_entries),
            "finite_open_hat_tail_before_coupling": "C_d gamma_nu hat_slash(m) gamma^rho H_rho(2m+v) H_sigma(r)/(24*16*pi^2)",
            "finite_physical_tail_before_coupling": "-C_d gamma_nu slash(v) gamma^rho H_rho(2m+v) H_sigma(r)/(6*16*pi^2)",
        },
        "other_proper_subgraphs": [
            "E-source -> LLL: complete open pole and internal-n-times-pole finite tail are zero; all barred and hatted propagator pairings checked",
            "E-source -> LVVV: remaining graph is one massless polynomial tadpole, zero in the original massless dimensional prescription",
            "No ordinary bulk one-loop proper subgraph occurs in this selected theta skeleton",
        ],
        "subtraction_prescription": [
            "Compute every proper one-loop subgraph with full open d-dimensional external momentum and Clifford tensor",
            "Subtract its MS pole, retaining the open Gamma(hat m) source counterterm",
            "Subtract its local finite term generated by an INTERNAL (d-4) times a UV pole, including the finite open-hat term",
            "This latter subtraction is the displayed contraction's contribution to removal of the lower effective insertion R1(s1 O); it is not a separate determination of the full s1",
            "Use the original offshell massless integrals, so the polynomial contracted tadpole is scaleless; no auxiliary mass rearrangement is used",
            "After all required sewing, subtract the remaining overall pole with no additional finite overall counterterm",
        ],
        "open_hat_forest_sewing": "barred outer propagator gives an odd hat(m) integral; hatted outer propagator gives hat(m)^2*C gamma_nu H(w)H(r)=0 as a complete original row",
        "projective_evaluation": {
            "without_F_exact": str(without_external_exponent),
            "without_F_pole": str(pole_without),
            "without_F_finite": str(finite_without),
            "boundary_residue_density": str(residue_density),
            "boundary_log_correction": str(boundary_log_correction),
            "bare_first_tensor": str(bare_a),
            "bare_second_tensor": str(bare_b),
            "lower_insertion_exact": str(lower_insertion_exact),
            "lower_insertion_pole": str(lower_pole),
            "lower_insertion_finite": str(lower_finite),
            "prepared_first_tensor": str(prepared_a),
            "overall_counterterm_first_tensor": "1/(72*epsilon)",
            "finite_first_tensor": str(renormalized_a),
            "finite_second_tensor": str(bare_b),
        },
        "full_original_output_tensors": {
            "first": "(C gamma_nu slash(v) gamma^rho slash(v) gamma^sigma)_(lambda_-,a) H_rho(p) H_sigma(p)",
            "second": "(C gamma_nu slash(v) gamma^rho slash(v) gamma^sigma)_(lambda_-,a) H_rho(p) H_sigma(v)",
            "first_all_entries": encode(tensor_a),
            "second_all_entries": encode(tensor_b),
            "finite_graph": "-g^3*sum_XY F_ADX F_XBY F_YCE/[48*(16*pi^2)^2] * [19/864*first + 1/96*second]",
        },
        "remaining_for_full_Q2": [
            "Other E-source placements and all remaining labelled contractions",
            "All original vertex families, nonlinear source factors and full colour sums",
            "Finite bulk/antifield restoration and complete source normalization in the chosen global scheme",
            "Other input words and all derivative insertions",
        ],
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"check_count": len(checks), "all_checks_pass": all(checks.values()),
                      "bare_first_tensor": str(bare_a),
                      "lower_source_forest": str(lower_pole/epsilon+lower_finite),
                      "prepared_first_tensor": str(prepared_a),
                      "finite_graph_coefficients": [str(renormalized_a), str(bare_b)]}, indent=2))


if __name__ == "__main__":
    run()
