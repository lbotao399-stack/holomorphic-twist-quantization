#!/usr/bin/env python3
"""The original rank-three witness, with both open-tensor UV forests.

This calculates one specified original g^3 Wick orbit/propagator branch,
not the complete two-loop source or physical charge. No holomorphic
amplitude is used. The scalar integration is performed at nonexceptional
Euclidean external momentum; no infrared rearrangement is needed.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
epsilon, logarithm = sp.symbols("epsilon logarithm")


def gamma_series(factors, loops, scale, prefactor=1, highest=0):
    """Exact Laurent expansion from gamma recurrence and log-gamma.

    A factor is (integer shift, epsilon slope, exponent). Euler's
    constant cancels against the declared modified-minimal-subtraction
    measure. Rational functions are cancelled before series expansion.
    """
    rational = sp.sympify(prefactor)
    for integer, slope, power in factors:
        if integer >= 1:
            recurrence = sp.sympify(sp.prod(sp.Integer(j) + slope * epsilon
                                             for j in range(1, integer)))
        else:
            recurrence = sp.S.One / sp.prod(sp.Integer(j) + slope * epsilon
                                            for j in range(integer, 1))
        rational *= recurrence ** power
    rational = sp.cancel(rational)
    assert sum(slope * power for _, slope, power in factors) == loops
    numerator, denominator = sp.fraction(rational)
    minimum = (min(term[0] for term, value in sp.Poly(numerator, epsilon).terms())
               - min(term[0] for term, value in sp.Poly(denominator, epsilon).terms()))
    depth = highest - minimum
    logarithmic = {1: -scale * logarithm}
    for degree in range(2, depth + 1):
        logarithmic[degree] = (sp.Integer(-1) ** degree * sp.zeta(degree)
                              * sum(power * slope ** degree
                                    for _, slope, power in factors) / degree)
    exponential = {0: sp.S.One}
    for degree in range(1, depth + 1):
        exponential[degree] = sp.expand(sum(
            index * logarithmic.get(index, 0) * exponential[degree - index]
            for index in range(1, degree + 1)) / degree)
    rational_series = sp.series(rational, epsilon, 0, highest + 1).removeO()
    product = sp.expand(rational_series * sum(
        value * epsilon ** degree for degree, value in exponential.items()))
    return sp.expand(sum(term for term in sp.Add.make_args(product)
                         if term.as_powers_dict().get(epsilon, 0) <= highest))


def series_dictionary(expression):
    expression = sp.expand(expression)
    powers = sorted({int(term.as_powers_dict().get(epsilon, 0))
                     for term in sp.Add.make_args(expression)})
    return {str(degree): str(expression.coeff(epsilon, degree))
            for degree in powers if expression.coeff(epsilon, degree) != 0}


def scalar_calculation():
    dimension = sp.Symbol("dimension")
    denominator1, denominator2, denominator3, denominator4, denominator5 = sp.symbols("denominator1:6")
    differentiated = (dimension - (denominator1 + denominator5 - denominator3) / denominator1
                       - (denominator2 + denominator5 - denominator4) / denominator2 - 2)
    reduced = (dimension - 4 - denominator5 / denominator1 - denominator5 / denominator2
               + denominator3 / denominator1 + denominator4 / denominator2)
    assert sp.cancel(differentiated - reduced) == 0
    # In 6-2 epsilon dimensions, G(1,1), G(2,1), G(2,epsilon).
    bubble = [(-1, 1, 1), (2, -1, 2), (4, -2, -1)]
    bubble21 = [(0, 1, 1), (1, -1, 1), (2, -1, 1), (3, -2, -1)]
    bubble2epsilon = [(-1, 2, 1), (1, -1, 1), (3, -2, 1),
                      (0, 1, -1), (4, -3, -1)]
    first = gamma_series(bubble + bubble21, 2, 2, 1 / (1 - epsilon))
    second = gamma_series(bubble + bubble2epsilon, 2, 2, 1 / (1 - epsilon))
    bare = sp.expand(first - second)
    # Two overlapping log triangles, each with residue 1/2. They cannot
    # occur together in one UV forest. Their sum is -G(1,1)/epsilon.
    counterterms = gamma_series(bubble, 1, 1, -1 / epsilon)
    prepared = sp.expand(bare + counterterms)
    expected_bare = (-1 / (12 * epsilon ** 2)
                     + (logarithm / 6 - sp.Rational(1, 2)) / epsilon
                     - logarithm ** 2 / 6 + logarithm
                     - sp.Rational(47, 24) + sp.pi ** 2 / 72)
    expected_prepared = (1 / (12 * epsilon ** 2) - 1 / (18 * epsilon)
                         - logarithm ** 2 / 12
                         + sp.Rational(5, 9) * logarithm - sp.Rational(215, 216))
    assert sp.expand(bare - expected_bare) == 0
    assert sp.expand(prepared - expected_prepared) == 0
    assert all(sp.diff(prepared.coeff(epsilon, degree), logarithm) == 0
               for degree in (-2, -1))
    assert not sp.diff(bare.coeff(epsilon, -1), logarithm) == 0
    one_missing = sp.expand(bare + counterterms / 2)
    assert sp.diff(one_missing.coeff(epsilon, -1), logarithm) == sp.Rational(1, 12)

    # Independent dimension-four check of the same integration-by-parts
    # reduction. The completely off-shell all-unit kite is 6*zeta(3).
    four11 = [(0, 1, 1), (1, -1, 2), (2, -2, -1)]
    four21 = [(1, 1, 1), (0, -1, 1), (1, -1, 1), (1, -2, -1)]
    four2epsilon = [(1, 2, 1), (0, -1, 1), (1, -2, 1),
                    (1, 1, -1), (1, -3, -1)]
    control = sp.expand(gamma_series(four11 + four21, 2, 2, -1 / epsilon)
                        - gamma_series(four11 + four2epsilon, 2, 2, -1 / epsilon))
    assert control == 6 * sp.zeta(3)

    first_state_coefficient, second_state_coefficient = sp.symbols(
        "first_state_coefficient second_state_coefficient")
    state = epsilon * first_state_coefficient + epsilon ** 2 * second_state_coefficient
    prepared_original = sp.expand(-state * prepared / 4)
    finite = prepared_original.coeff(epsilon, 0)
    assert finite == first_state_coefficient / 72 - second_state_coefficient / 48
    assert sp.diff(finite, logarithm) == 0
    assert prepared_original.coeff(epsilon, -1) == -first_state_coefficient / 48
    # Overall tensor subtraction and terminal scalar subtraction are
    # distinct prescriptions. Keep their finite local difference explicit.
    formal_overall_counterterm = state * (1 / (12 * epsilon ** 2) - 1 / (18 * epsilon)) / 4
    after_formal_overall = sp.expand(prepared_original + formal_overall_counterterm)
    assert after_formal_overall.coeff(epsilon, 0) == 0
    assert sp.expand(formal_overall_counterterm).coeff(epsilon, 0) == -finite
    return {
        "suppressed_factor": "p^2/(16*pi^2)^2",
        "logarithm": "log(p^2/mu^2)",
        "bare_shifted_kite": series_dictionary(bare),
        "two_open_tensor_counterterm_cographs": series_dictionary(counterterms),
        "prepared_shifted_kite": series_dictionary(prepared),
        "original_hat_word_multiplier": "-state_rank_3/4",
        "state_convention": "state_rank_3 = epsilon*first_state_coefficient + epsilon^2*second_state_coefficient + higher powers",
        "finite_original_hat_word_after_overall_minimal_subtraction": str(finite),
        "overall_subtraction_convention": "terminal state continuation first, then minimal subtraction of the resulting scalar Laurent series",
        "finite_after_formal_overall_tensor_subtraction_before_terminal_continuation": "0",
        "finite_local_change_from_formal_tensor_to_terminal_scalar_subtraction": str(finite),
        "original_hat_word_simple_pole": str(prepared_original.coeff(epsilon, -1)),
        "missing_either_triangle_is_detected_by_nonlocal_pole": True,
        "four_dimensional_control": str(control),
    }


def antisymmetric_value(indices, entries):
    if len(set(indices)) != len(indices):
        return sp.S.Zero
    sign = (-1) ** sum(indices[i] > indices[j]
                       for i in range(len(indices)) for j in range(i + 1, len(indices)))
    return sign * entries[tuple(sorted(indices))]


def open_tensor_forests():
    # Feynman parameters of a triangle: integral 1=1/2, integral z=1/6.
    source_coefficients = ((sp.Rational(1, 6) - sp.Rational(1, 2)) / 2,
                           sp.Rational(1, 6) / 2, sp.Rational(1, 6) / 2)
    assert source_coefficients == (-sp.Rational(1, 6), sp.Rational(1, 12), sp.Rational(1, 12))
    # Keep the FULL three-index source pole, then sew. Independent
    # antisymmetric indeterminates verify every remaining outer tensor.
    tensor_checks = 0
    for dimension in (3, 4):
        entries = {indices: sp.Symbol("state_" + "_".join(map(str, indices)))
                   for indices in itertools.combinations(range(dimension), 3)}
        value = lambda *indices: antisymmetric_value(indices, entries)
        for outer_left, outer_right in itertools.product(range(dimension), repeat=2):
            full_source = sp.S.Zero
            for a, b, c, m in itertools.product(range(dimension), repeat=4):
                pole = (source_coefficients[0] * int(a == b) * int(c == outer_right)
                        + source_coefficients[1] * int(a == c) * int(b == outer_right)
                        + source_coefficients[2] * int(b == c) * int(a == outer_right))
                full_source -= value(a, outer_left, m) * value(b, m, c) * pole
            full_bulk = sum(value(outer_left, b, m) * value(outer_right, m, b)
                            for b, m in itertools.product(range(dimension), repeat=2)) / 4
            target = -sum(value(a, outer_left, m) * value(a, outer_right, m)
                          for a, m in itertools.product(range(dimension), repeat=2)) / 4
            assert sp.expand(full_source - target) == 0
            assert sp.expand(full_bulk - target) == 0
            tensor_checks += 2

    # Full Gaussian covariance determinant, before any radial integration.
    a0, a1, a2, a3, a4 = sp.symbols("alpha0:5", positive=True)
    quadratic = sp.Matrix([[a0 + a1 + a2, -a2], [-a2, a2 + a3 + a4]])
    covariance = quadratic.inv() / 2
    assert sp.factor(covariance.det() - 1 / (4 * quadratic.det())) == 0

    # Forest membership follows from original edges, not from counting
    # scalar poles after integration. The common line is (Delta,V1).
    first_triangle = {0, 1, 2}
    second_triangle = {2, 3, 4}
    assert first_triangle & second_triangle == {2}
    assert not (first_triangle <= second_triangle or second_triangle <= first_triangle)
    return {
        "source_triangle_edges": sorted(first_triangle),
        "action_breaking_triangle_edges": sorted(second_triangle),
        "allowed_forests": [[], [[0, 1, 2]], [[2, 3, 4]]],
        "source_full_open_tensor_pole": "(-delta_ab*q_c/6 + delta_ac*q_b/12 + delta_bc*q_a/12)/epsilon",
        "action_breaking_full_open_tensor_pole": "-delta_bd/(4*epsilon)",
        "each_sewn_open_pole": "-sum_(a,m) T_[a b m]*T_[a d m]*q_b*q_d/(4*epsilon)",
        "counterterm_is_negative_of_pole": True,
        "full_open_tensor_sewing_checks": tensor_checks,
        "source_explicit_hat_dimension_term": "delta_bc collapses Gamma_b Gamma_m Gamma_b=(dimension_hat-2)*Gamma_m; its commuting-state bilinear is zero before cograph integration",
        "action_explicit_hat_dimension_term": "sum Gamma_b Gamma_m tensor Gamma_m Gamma_b = dimension_hat*1 tensor 1 - sum Gamma_[b m] tensor Gamma_[b m]; the finite dimension_hat/epsilon scalar sews to two zero rank-one bilinears",
        "strict_open_minimal_subtraction_matches_shifted_triangle_poles_for_this_coefficient": True,
        "finite_symmetry_restoring_source_terms_included": False,
    }


def original_witness():
    sys.path.insert(0, str(ROOT / "stage28"))
    import two_loop_remaining_obstruction as original

    exact = original.ENGINE
    records = {}
    for kind in ("fbarlambda2", "barlambda3"):
        source_dots = ([(0, a, b) for a, b in itertools.product((0, 1), repeat=2)]
                       if kind == "fbarlambda2" else list(itertools.product((0, 1), repeat=3)))
        measured = []
        externals = [("L", 0, "C"), ("V" if kind == "fbarlambda2" else "L", 1, "D")]
        for dots in source_dots:
            data = original.original_data(kind, dots)
            terms = original.RUN.terms_for_key(data, original.KEY)
            momenta, loops = exact.OLD.route(terms, list(original.LINES), dict(original.ASSIGNMENT), 2)
            momenta, classes, mode = exact.OLD.theta_basis(list(original.LINES), momenta, 2, loops)
            routing = [momenta[left] for left, right in original.LINES]
            assert routing == [
                (1, 0, (0, 0)), (-1, 0, (1, 0)), (1, -1, (0, 0)),
                (0, 1, (0, 0)), (0, -1, (1, 0))]
            for component in (range(4) if kind == "fbarlambda2" else (None,)):
                external_momenta = (original.POINT[0],
                                    tuple(int(i == component) for i in range(4))
                                    if component is not None else original.POINT[1])
                engine = original.ORDER.OrderedExactTwoLoop(external_momenta, external_degree=3)
                engine.E.set_lines(5)
                numerator = engine.numerator(terms, list(original.LINES), dict(original.ASSIGNMENT),
                                             momenta, externals)
                selected = [(polynomial, hat) for polynomial, hat in numerator[-1]
                            if sorted(item[2][1] for item in hat["K"] if item[2][0] == "l")
                            == [0, 1, 2, 3]]
                assert len(selected) == 1
                polynomial, hat = selected[0]
                values = sp.zeros(4, 4)
                for key, tensor in polynomial.t.items():
                    assert not any(key[1])
                    assert sum(key[2]) == int(component is not None)
                    source_values = tensor.objects()
                    for row, column in itertools.product(range(4), repeat=2):
                        values[row, column] += sp.sympify(str(source_values[row, column]))
                expected = sp.zeros(4, 4)
                coefficient = sp.I * original.FV.CV.EPS_UP[dots[1], dots[2]] / 4
                if component is None:
                    expected[1, 2 + dots[0]] = coefficient
                else:
                    field_strength = original.FV.f_part("A")[0].tensor.objects()
                    for vector in range(4):
                        expected[1, vector] = coefficient * sp.sympify(str(field_strength[vector, component]))
                assert values == expected
                assert numerator[0] == (1 if kind == "fbarlambda2" else -1)
                assert hat["sign"] == -1
                # Reconstruct the raw directed words from the original
                # K-node momenta. The negative k on line one is still
                # present: it has NOT been absorbed into hat['sign'].
                # That sign arises from reversing odd Clifford words
                # when transporting the charge conjugation pairing.
                vectors = {node: tuple(vector) for node, vector, owner in hat["K"]}
                raw_words = [[vectors[node] if node in vectors else "metric_m"
                              for node in word] for word in hat["words"] if word]
                assert raw_words == [[(1, 0), (0, 1), "metric_m"],
                                     [(-1, 0), "metric_m", (1, -1)]]
                family_sign = data["family_signs"]["Delta0"]
                # The original canonical orbit has multiplicity eight
                # and the two identical gg vertices have the factor 1/2!.
                # This is checked independently against its original
                # graph census for one dotted assignment below.
                signed_multiplicity = Fraction(8, 2) * family_sign * numerator[0] * hat["sign"]
                assert signed_multiplicity == -4
                measured.append({
                    "source_dots": dots, "external_vector_momentum_component": component,
                    "full_original_tensor": [[str(values[row, column]) for column in range(4)]
                                             for row in range(4)],
                    "literal_colour": numerator[1],
                    "Wick_and_colour_sign": numerator[0],
                    "hat_orientation_sign": hat["sign"],
                    "source_first_sign": family_sign,
                    "raw_words_from_original_directed_K_nodes": [[str(entry) for entry in word]
                                                                 for word in raw_words],
                    "signed_orbit_factor": str(signed_multiplicity)})
        data = original.original_data(kind, (0, 0, 1))
        tasks, contractions, jobs = original.RUN.canonical_graphs(data, externals=externals)
        assert dict(tasks)[original.KEY] == 8
        records[kind] = measured
    return {
        "original_graph_key": original.KEY,
        "original_internal_denominators": ["k^2", "(p-k)^2", "(k-q)^2", "q^2", "(p-q)^2"],
        "all_dotted_inputs_and_original_output_spinors_checked": True,
        "four_original_vector_momentum_coefficients_checked": True,
        "orbit_multiplicity": 8, "identical_vertex_factor": "1/2!",
        "complete_tensors_and_separate_signs": records,
        "source_hashes": {name: hashlib.sha256((ROOT / "stage28" / name).read_bytes()).hexdigest()
                          for name in ("two_loop_remaining_obstruction.py", "two_loop_mixed_contraction_order.py",
                                       "two_loop_exact_engine.py", "two_loop_mixed_run.py")}}


def certificate():
    scalar = scalar_calculation()
    forests = open_tensor_forests()
    witness = original_witness()
    return {
        "scope": "one specified original leading-g^3 two-loop Wick orbit and four-hatted-fermion branch; complete momentum integral and its two strict-open-MS triangle forests",
        "not_claimed": ["the sum of all source graphs", "all finite symmetry-restoring source/contact insertions",
                        "a fixed continuation for the rank-three state tensor", "the complete physical Q_2"],
        "scalar_integral": scalar, "original_open_tensor_forests": forests,
        "original_witness": witness,
        "all_checks_pass": True,
        "verification_groups": ["exact gamma and integration-by-parts reduction",
                                "both overlapping ultraviolet forests and nonlocal-pole negative controls",
                                "full open source tensors sewn before terminal state evaluation",
                                "arbitrary rank-three tensors and complete Gaussian covariance",
                                "original full spinor/color tensors, routing, and Majorana signs",
                                "dependence on both required evanescent continuation coefficients"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = certificate()
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    destination = Path(__file__).with_suffix(".json")
    if arguments.check:
        assert destination.read_text() == output
    else:
        destination.write_text(output)
    print(json.dumps({"all_checks_pass": True, "verification_groups": len(result["verification_groups"]),
                      "scope": result["scope"]}, sort_keys=True))
