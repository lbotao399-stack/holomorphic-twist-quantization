#!/usr/bin/env python3
"""Exact nested two-loop BMHV masters, including an open evanescent subgraph.

No heat-kernel amplitude or one-loop numerical tensor output is imported.
The measure is (exp(EulerGamma)*mu^2/(4*pi))^epsilon d^d k/(2*pi)^d
per loop, with (16 pi^2)^(-2) suppressed.  L=log(p^2/mu^2).
All primitive Gamma functions, their Laurent coefficients, the inner
counterterm, and the complete rank-two tensor are recorded in the JSON.

This is a two-loop integral/forest certificate, NOT a completed SYM Q_2.
The original source/vertex/color sums and restoring counterterms still
have to multiply and combine these masters.
"""
from pathlib import Path
import itertools
import json
import math
import sympy as sp

epsilon, L = sp.symbols("epsilon L")
dimension_hat = sp.symbols("dimension_hat")
checks = {}


def check(name, value):
    checks[name] = bool(value)
    if not value:
        raise AssertionError(name)


def equal(name, left, right):
    check(name, sp.expand(left - right) == 0)


def rational_gamma_factor(integer, slope):
    """Gamma(integer+slope*epsilon)/Gamma(1+slope*epsilon), exactly."""
    answer = sp.Integer(1)
    if integer >= 1:
        for j in range(1, integer):
            answer *= j + slope * epsilon
    else:
        for j in range(integer, 1):
            answer /= j + slope * epsilon
    return answer


def gamma_laurent(factors, loops, scale, prefactor=1, high=2):
    """Expand a product of integer-shifted Gamma functions by log Gamma.

    Each factor is (integer, epsilon coefficient, power).  The rational
    recurrence factor is exact. The exponential coefficients are obtained
    by the differential recursion n*a_n=sum(j*l_j*a_(n-j)), so no float
    fit or approximate special-function evaluation enters.
    """
    depth = high + 5
    rational = sp.sympify(prefactor)
    for integer, slope, power in factors:
        rational *= rational_gamma_factor(integer, slope) ** power
    gamma_linear = sum(slope * power for _, slope, power in factors)
    check("EulerGamma_cancels_" + repr((factors, loops, scale, str(prefactor))),
          gamma_linear == loops)
    log_coefficients = {1: -scale * L}
    for j in range(2, depth + 1):
        log_coefficients[j] = ((-1) ** j * sp.zeta(j)
                              * sum(power * slope ** j for _, slope, power in factors) / j)
    exponential = {0: sp.Integer(1)}
    for k in range(1, depth + 1):
        exponential[k] = sp.expand(sum(j * log_coefficients[j] * exponential[k - j]
                                      for j in range(1, k + 1)) / k)
    rational = sp.series(rational, epsilon, 0, depth + 1).removeO().expand()
    answer = {}
    for term in sp.Add.make_args(rational):
        degree = int(term.as_powers_dict().get(epsilon, 0))
        coefficient = term / epsilon ** degree
        for k in range(depth + 1):
            if degree + k <= high:
                answer[degree + k] = answer.get(degree + k, 0) + coefficient * exponential[k]
    return {k: sp.expand(v) for k, v in sorted(answer.items()) if v != 0}


def polynomial(coefficients):
    return sp.expand(sum(value * epsilon ** degree for degree, value in coefficients.items()))


def truncate(expression, high=0):
    expression = sp.expand(expression)
    return sp.expand(sum(term for term in sp.Add.make_args(expression)
                         if term.as_powers_dict().get(epsilon, 0) <= high))


def coefficient(expression, degree):
    return sp.expand(expression).coeff(epsilon, degree)


def gamma_expression(factors, loops, scale, prefactor=1):
    return (sp.sympify(prefactor) * sp.exp(loops * sp.EulerGamma * epsilon - scale * epsilon * L)
            * sp.prod(sp.gamma(integer + slope * epsilon) ** power
                      for integer, slope, power in factors))


def serialized_laurent(expression):
    expression = sp.expand(expression)
    powers = sorted({int(term.as_powers_dict().get(epsilon, 0)) for term in sp.Add.make_args(expression)})
    return {str(k): str(coefficient(expression, k)) for k in powers if coefficient(expression, k) != 0}


def blade_product(left, right):
    """Independent finite-dimensional Clifford multiplication, gamma_i^2=-1."""
    word = list(left)
    sign = 1
    for index in right:
        larger = sum(j > index for j in word)
        sign *= (-1) ** larger
        if index in word:
            word.remove(index)
            sign *= -1
        else:
            word.append(index)
            word.sort()
    return sign, tuple(word)


def main():
    # First integrate k in k^2 (k-q)^2, then q in q^2 (q-p)^2.
    bubble_factors = [(0, 1, 1), (1, -1, 2), (2, -2, -1)]
    outer_factors = [(0, 2, 1), (1, -2, 1), (1, -1, 1),
                     (1, 1, -1), (2, -3, -1)]
    scalar_factors = bubble_factors + outer_factors
    bubble = polynomial(gamma_laurent(bubble_factors, 1, 1, high=2))
    bare = polynomial(gamma_laurent(scalar_factors, 2, 2, high=1))
    counterterm = -bubble / epsilon
    prepared = truncate(bare + counterterm)
    expected_bubble = 1 / epsilon + 2 - L + epsilon * (L ** 2 / 2 - 2 * L + 4 - sp.pi ** 2 / 12)
    equal("one_loop_bubble_through_epsilon", truncate(bubble, 1), expected_bubble)
    equal("bare_nested_scalar", truncate(bare),
          1 / (2 * epsilon ** 2) + (sp.Rational(5, 2) - L) / epsilon
          + L ** 2 - 5 * L + sp.Rational(19, 2) - sp.pi ** 2 / 12)
    equal("forest_prepared_scalar", prepared,
          -1 / (2 * epsilon ** 2) + 1 / (2 * epsilon)
          + L ** 2 / 2 - 3 * L + sp.Rational(11, 2))
    equal("prepared_double_pole_local", sp.diff(coefficient(prepared, -2), L), 0)
    equal("prepared_simple_pole_local", sp.diff(coefficient(prepared, -1), L), 0)

    # The full rank-two q_M q_N tensor is A*p^2*delta_MN + B*p_M*p_N.
    metric_one = [(-1, 1, 1), (2, -1, 2), (4, -2, -1)]
    momentum_one = [(0, 1, 1), (1, -1, 1), (3, -1, 1), (4, -2, -1)]
    metric_two = bubble_factors + [(-1, 2, 1), (2, -2, 1), (2, -1, 1),
                                  (1, 1, -1), (4, -3, -1)]
    momentum_two = bubble_factors + [(0, 2, 1), (1, -1, 1), (3, -2, 1),
                                    (1, 1, -1), (4, -3, -1)]
    metric1 = polynomial(gamma_laurent(metric_one, 1, 1, sp.Rational(1, 2), high=2))
    momentum1 = polynomial(gamma_laurent(momentum_one, 1, 1, high=2))
    metric2 = polynomial(gamma_laurent(metric_two, 2, 2, sp.Rational(1, 2), high=1))
    momentum2 = polynomial(gamma_laurent(momentum_two, 2, 2, high=1))
    metric_prepared = truncate(metric2 - metric1 / epsilon)
    momentum_prepared = truncate(momentum2 - momentum1 / epsilon)
    equal("metric_forest_full_tensor", metric_prepared,
          1 / (24 * epsilon ** 2) - 7 / (144 * epsilon)
          - L ** 2 / 24 + sp.Rational(23, 72) * L - sp.Rational(619, 864))
    equal("momentum_forest_full_tensor", momentum_prepared,
          -1 / (6 * epsilon ** 2) + 1 / (36 * epsilon)
          + L ** 2 / 6 - sp.Rational(7, 9) * L + sp.Rational(247, 216))
    for label, tensor in (("metric", metric_prepared), ("momentum", momentum_prepared)):
        for pole in (-2, -1):
            equal(label + "_pole_local_" + str(pole), sp.diff(coefficient(tensor, pole), L), 0)

    # Complete gamma-function trace identity at one loop, where the trace
    # reduces to a scaleless tadpole. This independently checks the two
    # Feynman-parameter tensor coefficients and their relative sign.
    exact_metric1 = gamma_expression(metric_one, 1, 1, sp.Rational(1, 2))
    exact_momentum1 = gamma_expression(momentum_one, 1, 1)
    trace_identity = sp.simplify(sp.expand_func((4 - 2 * epsilon) * exact_metric1 + exact_momentum1))
    equal("one_loop_complete_tensor_trace_identity", trace_identity, 0)

    # Independent simultaneous Schwinger Gaussian. U and F determine the
    # unintegrated graph; no Ward or twisted value determines these data.
    a, b, c, d = sp.symbols("a b c d", positive=True)
    matrix = sp.Matrix([[a + b, -b], [-b, b + c + d]])
    determinant = sp.expand(matrix.det())
    inverse = matrix.inv()
    equal("Schwinger_U", determinant, a * b + a * c + a * d + b * c + b * d)
    f_over_p2 = sp.cancel(d * determinant - d ** 2 * (a + b))
    equal("Schwinger_F", f_over_p2, d * (a * b + a * c + b * c))
    equal("Gaussian_qq_metric", sp.cancel(inverse[1, 1] / 2 - (a + b) / (2 * determinant)), 0)
    equal("Gaussian_qq_momentum", sp.cancel((d * inverse[1, 1]) ** 2
                                           - d ** 2 * (a + b) ** 2 / determinant ** 2), 0)
    for label, expression in (
        ("metric", inverse[0, 1] / 2 - inverse[1, 1] / 4),
        ("momentum", d ** 2 * inverse[0, 1] * inverse[1, 1]
         - d ** 2 * inverse[1, 1] ** 2 / 2),
    ):
        equal("kq_is_half_qq_" + label,
              sp.cancel(expression + expression.subs({a: b, b: a}, simultaneous=True)), 0)

    # The external p is four-dimensional, so the complete internal hat
    # trace of the qq numerator is (d-4)*A*p^2. Keep it until AFTER the
    # open inner tensor counterterm has been inserted.
    hat_bare = truncate(-2 * epsilon * metric2)
    hat_ct = truncate(2 * metric1)
    hat_prepared = truncate(hat_bare + hat_ct)
    equal("hat_q_squared_raw", hat_bare,
          1 / (12 * epsilon) + sp.Rational(13, 24) - L / 6)
    equal("hat_q_squared_inner_counterterm", hat_ct,
          -1 / (6 * epsilon) - sp.Rational(4, 9) + L / 6)
    equal("hat_q_squared_complete_forest", hat_prepared,
          -1 / (12 * epsilon) + sp.Rational(7, 72))
    equal("hat_k_dot_q_complete_forest", hat_prepared / 2,
          -1 / (24 * epsilon) + sp.Rational(7, 144))
    check("raw_hat_graph_not_local_finite", sp.diff(coefficient(hat_bare, 0), L) != 0)
    equal("hat_forest_finite_local", sp.diff(coefficient(hat_prepared, 0), L), 0)

    # Open antisymmetric Clifford sectors.  An inner graph with a rank-r
    # open word must be counterterm-subtracted BEFORE contraction with the
    # second loop. The first loop alone cannot replace the word by zero.
    clifford_rows = []
    for rank in range(1, 13):
        sign = (-1) ** (rank * (rank + 1) // 2)
        contraction = sp.expand(sign * sp.prod(dimension_hat - j for j in range(rank)))
        for integer_dimension in range(1, 9):
            if rank > min(integer_dimension, 5):
                continue
            actual = 0
            for blade in itertools.combinations(range(integer_dimension), rank):
                actual_sign, remaining = blade_product(blade, blade)
                check(f"blade_product_scalar_r{rank}_n{integer_dimension}_{blade}", remaining == ())
                actual += math.factorial(rank) * actual_sign
            equal(f"independent_clifford_contraction_r{rank}_n{integer_dimension}",
                  actual, contraction.subs(dimension_hat, integer_dimension))
        substituted = contraction.subs(dimension_hat, -2 * epsilon)
        prepared_rank = truncate(substituted * prepared)
        predicted_pole = -sign * (-1) ** rank * math.factorial(rank - 1) / epsilon
        predicted_finite = (sign * (-1) ** rank * math.factorial(rank - 1)
                            * (1 - 2 * sp.harmonic(rank - 1)))
        equal("rank_forest_formula_" + str(rank), prepared_rank,
              predicted_pole + predicted_finite)
        equal("rank_forest_local_" + str(rank), sp.diff(coefficient(prepared_rank, 0), L), 0)
        clifford_rows.append({"rank": rank,
                              "full_contraction": str(contraction),
                              "after_inner_forest": serialized_laurent(prepared_rank),
                              "renormalized_finite": str(predicted_finite)})
    equal("rank2_contraction", -dimension_hat * (dimension_hat - 1),
          dimension_hat - dimension_hat ** 2)
    equal("rank2_bare_finite", coefficient(((-2 * epsilon) - (-2 * epsilon) ** 2) * bare, 0),
          2 * L - 7)
    equal("rank2_counterterm_finite", coefficient(((-2 * epsilon) - (-2 * epsilon) ** 2) * counterterm, 0),
          8 - 2 * L)
    check("negative_control_discarded_open_word_loses_nonzero_finite", clifford_rows[1]["renormalized_finite"] == "1")

    output = {
        "scope": "Exact nested two-loop dimensional-regularization scalar/tensor masters and inner-forest subtraction; not a complete physical Q2 amplitude",
        "normalization": "(exp(EulerGamma)*mu^2/(4*pi))^epsilon d^d k/(2*pi)^d per loop; (16*pi^2)^(-2) suppressed; L=log(p^2/mu^2); d=4-2*epsilon; p_hat=0",
        "denominators": ["k^2", "(k-q)^2", "q^2", "(q-p)^2"],
        "nonexceptional_external_momentum": "p^2>0; dimensional expressions are analytically continued from their convergence domains",
        "inner_counterterm": "-1/epsilon times the complete open inner tensor",
        "scalar": {"exact_gamma": str(gamma_expression(scalar_factors, 2, 2)),
                   "bare": serialized_laurent(truncate(bare)),
                   "inner_counterterm_graph": serialized_laurent(truncate(counterterm)),
                   "forest_prepared": serialized_laurent(prepared),
                   "renormalized": str(coefficient(prepared, 0))},
        "full_q_M_q_N_tensor": {
            "decomposition": "p^2*delta_MN*metric + p_M*p_N*momentum; no external tensor component is discarded",
            "metric_exact_gamma": str(gamma_expression(metric_two, 2, 2, sp.Rational(1, 2))),
            "momentum_exact_gamma": str(gamma_expression(momentum_two, 2, 2)),
            "metric_bare": serialized_laurent(truncate(metric2)),
            "metric_inner_counterterm": serialized_laurent(truncate(-metric1 / epsilon)),
            "metric_forest_prepared": serialized_laurent(metric_prepared),
            "momentum_bare": serialized_laurent(truncate(momentum2)),
            "momentum_inner_counterterm": serialized_laurent(truncate(-momentum1 / epsilon)),
            "momentum_forest_prepared": serialized_laurent(momentum_prepared),
        },
        "hat_q_squared": {"prefactor": "p^2", "bare": serialized_laurent(hat_bare),
                          "inner_counterterm": serialized_laurent(hat_ct),
                          "forest_prepared": serialized_laurent(hat_prepared),
                          "renormalized": "7/72"},
        "hat_k_dot_hat_q": {"prefactor": "p^2", "forest_prepared": serialized_laurent(hat_prepared / 2),
                             "renormalized": "7/144"},
        "Schwinger": {"quadratic_matrix": [[str(v) for v in matrix.row(i)] for i in range(2)],
                      "U": str(determinant), "F_over_p_squared": str(f_over_p2),
                      "qq_metric": str((a + b) / (2 * determinant)),
                      "qq_momentum": str(d ** 2 * (a + b) ** 2 / determinant ** 2),
                      "kq_equals_half_qq": "by a<->b symmetry of the full Schwinger measure"},
        "open_Clifford_forests": clifford_rows,
        "all_rank_formula": "(-1)^(r(r+1)/2+r)*(r-1)!*[ -1/epsilon + 1-2*H_(r-1) ]",
        "scope_limitations": [
            "The source, Majorana Wick signs, gauge/color sums, and finite SUSY-restoring terms have not been combined into a full Q2.",
            "The example uses a specified inner minimal counterterm and minimal overall subtraction after all internal indices are contracted.",
            "Closing an open evanescent tensor before the outer integration is invalid; counterterms for its open tensor basis must remain.",
            "A renormalized tensor followed by an epsilon-dependent contraction can differ by a finite local counterterm from the directly renormalized contracted operator.",
        ],
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"check_count": len(checks), "all_checks_pass": all(checks.values()),
                      "scalar_finite": output["scalar"]["renormalized"],
                      "hat_q_squared_finite": "7/72", "hat_k_dot_hat_q_finite": "7/144",
                      "rank2_open_word_finite": clifford_rows[1]["renormalized_finite"]}, indent=2))


if __name__ == "__main__":
    main()
