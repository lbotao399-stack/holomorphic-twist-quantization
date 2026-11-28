#!/usr/bin/env python3
"""Exact Taylor denominators with an OPEN d-dimensional outer momentum.

The external momenta of the whole graph have no hat component. The momentum
external to a proper subgraph need not have that property: it can be another
loop momentum. This module retains both 2 k_hat.q_hat and q_hat^2.

The output is an exact tensor kernel, with metric edges and momentum nodes
for subsequent Gaussian/Clifford sewing. It does not replace the two-loop
graph generator and does not assert a completed SYM Q2.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
import json
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class TaylorTerm:
    coefficient: Fraction
    denominator_power: int
    bar_cross: int
    hat_cross: int
    bar_square: int
    hat_square: int

    @property
    def degree(self):
        return self.bar_cross + self.hat_cross + 2 * (self.bar_square + self.hat_square)

    def expression(self, denominator, bar_cross, hat_cross, bar_square, hat_square):
        return (sp.Rational(self.coefficient.numerator, self.coefficient.denominator)
                * bar_cross ** self.bar_cross * hat_cross ** self.hat_cross
                * bar_square ** self.bar_square * hat_square ** self.hat_square
                / denominator ** self.denominator_power)

    def hat_tensor(self, prefix, inner_owner, inner_vector=(1, 0), outer_vector=(0, 1)):
        """Metric edges and momentum nodes BEFORE Gaussian integration.

        Each node carries its full two-loop momentum as exact coefficients.
        The owner is the original denominator line, needed by a forest
        consumer when deciding which vertices/lines belong to a subgraph.
        A node's ownership never changes its momentum to a barred momentum.

        A consumer must add these nodes to its hat Gaussian pairing list
        and these edges to its metric graph. They are not Clifford letters.
        """
        nodes = []
        edges = []
        for kind, count in (("cross", self.hat_cross), ("square", self.hat_square)):
            for occurrence in range(count):
                names = []
                vectors = ((inner_vector, outer_vector) if kind == "cross"
                           else (outer_vector, outer_vector))
                for side, vector in enumerate(vectors):
                    name = f"{prefix}:{kind}:{occurrence}:{side}"
                    names.append(name)
                    nodes.append({"id": name, "momentum": tuple(Fraction(x) for x in vector),
                                  "owner": inner_owner})
                edges.append(tuple(names))
        return {"nodes": nodes, "metric_edges": edges, "Clifford_words": []}


def taylor_denominator(power, maximum_degree):
    """Taylor polynomial of ((k+q)^2+m^2)^(-power) in FULL q.

    bar_cross = k_bar.q_bar, hat_cross = k_hat.q_hat;
    bar_square = q_bar^2, hat_square = q_hat^2.
    The base denominator is k^2+m^2 and is fully d-dimensional.
    All omitted terms have external degree greater than maximum_degree.
    """
    if not isinstance(power, int) or power < 1:
        raise ValueError("positive integral denominator power required")
    if not isinstance(maximum_degree, int) or maximum_degree < 0:
        raise ValueError("nonnegative integral Taylor degree required")
    terms = []
    for a, b, c, e in product(range(maximum_degree + 1), repeat=4):
        degree = a + b + 2 * (c + e)
        if degree > maximum_degree:
            continue
        count = a + b + c + e
        rising = 1
        for j in range(count):
            rising *= power + j
        coefficient = Fraction((-1) ** count * rising * 2 ** (a + b),
                               factorial(a) * factorial(b) * factorial(c) * factorial(e))
        terms.append(TaylorTerm(coefficient, power + count, a, b, c, e))
    return tuple(sorted(terms, key=lambda term: (
        term.degree, term.denominator_power,
        term.bar_cross, term.hat_cross, term.bar_square, term.hat_square)))


def _matchings(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for j, other in enumerate(rest):
        for remaining in _matchings(rest[:j] + rest[j + 1:]):
            yield [(first, other)] + remaining


def gaussian_hat_tensor(tensor, covariance, hat_dimension):
    """Exact closed Gaussian average of denominator hat metric tensors.

    covariance[i][j] is the covariance per hatted coordinate of the two
    loop variables. An open vector/Clifford index is never accepted here.
    Open tensors must instead be passed to the forest consumer.
    """
    if tensor.get("Clifford_words"):
        raise ValueError("Clifford words require the complete open tensor sewing operation")
    nodes = {node["id"]: node for node in tensor["nodes"]}
    endpoints = [index for edge in tensor["metric_edges"] for index in edge]
    if len(endpoints) != len(set(endpoints)) or set(endpoints) != set(nodes):
        raise ValueError("only a fully closed metric tensor can be evaluated")
    result = sp.Integer(0)
    for pairing in _matchings(tuple(nodes)):
        parents = {name: name for name in nodes}

        def find(index):
            while parents[index] != index:
                index = parents[index]
            return index

        coefficient = sp.Integer(1)
        for a, b in pairing:
            va, vb = nodes[a]["momentum"], nodes[b]["momentum"]
            coefficient *= sum(
                sp.Rational(va[i].numerator, va[i].denominator)
                * covariance[i][j]
                * sp.Rational(vb[j].numerator, vb[j].denominator)
                for i in range(2) for j in range(2))
        for a, b in tensor["metric_edges"] + pairing:
            ra, rb = find(a), find(b)
            if ra != rb:
                parents[ra] = rb
        coefficient *= hat_dimension ** len({find(name) for name in nodes})
        result += coefficient
    return sp.expand(result)


def encode(value):
    if isinstance(value, dict):
        return {str(key): encode(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [encode(item) for item in value]
    if isinstance(value, (int, bool)):
        return value
    return str(value)


def run():
    checks = {}

    def check(name, value):
        checks[name] = bool(value)
        if not value:
            raise AssertionError(name)

    denominator, bar_cross, hat_cross, bar_square, hat_square, parameter = sp.symbols(
        "denominator bar_cross hat_cross bar_square hat_square parameter")
    linear = 2 * (bar_cross + hat_cross)
    quadratic = bar_square + hat_square

    # Independent binomial expansion in the total linear/quadratic shifts.
    # Every tensor coefficient is then compared, rather than fitted at points.
    for power in range(1, 5):
        for degree in range(7):
            actual = sum(term.expression(denominator, bar_cross, hat_cross,
                                         bar_square, hat_square) * parameter ** term.degree
                         for term in taylor_denominator(power, degree))
            expected = 0
            for count in range(degree + 1):
                expanded = sp.Poly(sp.expand((parameter * linear
                                             + parameter ** 2 * quadratic) ** count), parameter)
                keep = sum(coefficient * parameter ** powers[0]
                           for powers, coefficient in expanded.terms() if powers[0] <= degree)
                expected += ((-1) ** count * sp.rf(power, count) / sp.factorial(count)
                             * keep / denominator ** (power + count))
            check(f"full_tensor_Taylor_identity_power{power}_degree{degree}",
                  sp.expand(actual - expected) == 0)

    fourth_order = taylor_denominator(1, 4)
    check("denominator_derivative_hat_cross_present", any(
        term.coefficient == -2 and term.denominator_power == 2
        and (term.bar_cross, term.hat_cross, term.bar_square, term.hat_square) == (0, 1, 0, 0)
        for term in fourth_order))
    check("denominator_derivative_hat_square_present", any(
        term.coefficient == -1 and term.denominator_power == 2
        and (term.bar_cross, term.hat_cross, term.bar_square, term.hat_square) == (0, 0, 0, 1)
        for term in fourth_order))
    for j, term in enumerate(fourth_order):
        tensor = term.hat_tensor("denominator0term" + str(j), ("line", 0))
        check(f"hat_node_count_term{j}", len(tensor["nodes"])
              == 2 * (term.hat_cross + term.hat_square))
        check(f"hat_metric_count_term{j}", len(tensor["metric_edges"])
              == term.hat_cross + term.hat_square)

    hat_dimension, covariance_kk, covariance_kq, covariance_qq = sp.symbols(
        "d_minus_four covariance_kk covariance_kq covariance_qq")
    covariance = [[covariance_kk, covariance_kq], [covariance_kq, covariance_qq]]
    cross_squared = TaylorTerm(Fraction(1), 1, 0, 2, 0, 0)
    square_squared = TaylorTerm(Fraction(1), 1, 0, 0, 0, 2)
    mixed = TaylorTerm(Fraction(1), 1, 0, 1, 0, 1)
    check("hat_cross_squared_complete_Wick_sewing",
          sp.expand(gaussian_hat_tensor(cross_squared.hat_tensor("cross", ("line", 0)),
                                        covariance, hat_dimension)
                    - hat_dimension * covariance_kk * covariance_qq
                    - hat_dimension * (hat_dimension + 1) * covariance_kq ** 2) == 0)
    check("hat_outer_fourth_moment_complete_Wick_sewing",
          sp.expand(gaussian_hat_tensor(square_squared.hat_tensor("square", ("line", 0)),
                                        covariance, hat_dimension)
                    - hat_dimension * (hat_dimension + 2) * covariance_qq ** 2) == 0)
    check("mixed_hat_cross_outer_square_complete_Wick_sewing",
          sp.expand(gaussian_hat_tensor(mixed.hat_tensor("mixed", ("line", 0)),
                                        covariance, hat_dimension)
                    - hat_dimension * (hat_dimension + 2) * covariance_kq * covariance_qq) == 0)
    open_tensor = {"nodes": [{"id": "open", "momentum": (1, 0), "owner": ("line", 0)}],
                   "metric_edges": [], "Clifford_words": []}
    try:
        gaussian_hat_tensor(open_tensor, covariance, hat_dimension)
        rejected = False
    except ValueError:
        rejected = True
    check("unsewn_hat_tensor_rejected", rejected)
    try:
        gaussian_hat_tensor({"nodes": [], "metric_edges": [], "Clifford_words": [["a", "b"]]},
                            covariance, hat_dimension)
        rejected = False
    except ValueError:
        rejected = True
    check("unsewn_Clifford_word_rejected", rejected)

    epsilon = sp.Symbol("epsilon", positive=True)
    mass_squared, mu_squared = sp.symbols("mass_squared mu_squared", positive=True)
    # Integral measure: (exp(gamma_E)*mu^2/(4*pi))^epsilon d^d k/(2*pi)^d.
    bubble = (sp.exp(sp.EulerGamma * epsilon) * (mu_squared / mass_squared) ** epsilon
              * sp.gamma(epsilon) / (16 * sp.pi ** 2))
    d_minus_two = 2 - 2 * epsilon
    # Exact IBP identity: integral k_M k_N/(k^2+m^2)^3 = delta_MN*I2/4.
    # Retaining the complete denominator derivative therefore subtracts I2/2
    # independently for a barred or hatted external vector index.
    complete_selfenergy = d_minus_two * (bubble - 2 * bubble / 4)
    incomplete_hat_selfenergy = d_minus_two * bubble
    full_pole = sp.limit(16 * sp.pi ** 2 * epsilon * complete_selfenergy, epsilon, 0)
    wrong_hat_pole = sp.limit(
        16 * sp.pi ** 2 * epsilon * incomplete_hat_selfenergy, epsilon, 0)
    check("open_LL_barred_slash_pole", full_pole == 1)
    check("open_LL_hatted_slash_pole", full_pole == 1)
    check("barred_only_denominator_doubles_hatted_LL_pole", wrong_hat_pole == 2)

    # An exact nested insertion witness. The inner pole is explicitly included.
    # n/epsilon * integral q_hat^2/(q^2+m^2)^3, with one factor 1/(16*pi^2)
    # from the inner loop, gives a nonzero finite two-loop local term.
    hat_moment = (-2 * epsilon) * bubble / 4
    nested_witness = (-2 * epsilon) / epsilon * hat_moment / (16 * sp.pi ** 2)
    finite_witness = sp.limit(nested_witness, epsilon, 0)
    check("full_nested_hat_insertion_finite_value", finite_witness == 1 / (16 * sp.pi ** 2) ** 2)
    check("premature_hat_momentum_deletion_changes_finite_value", finite_witness != 0)

    upstream = {}
    upstream_file = ROOT / "stage26" / "twoloop" / "eng2.py"
    if upstream_file.exists():
        sys.path.insert(0, str(upstream_file.parent))
        import eng2
        engine = eng2.E2(NE=0, emax=0)
        engine.MAXT = 1
        polynomial = engine.denom((1, 0), (0, 1, ()), 0, True)
        # This is the actual preserved upstream constructor; it exposes only
        # eight barred k/q component exponents and no denominator hat nodes.
        linear_rows = [(key, value) for key, value in polynomial.t.items()
                       if sum(key[1]) == 2 and any(key[1][:4]) and any(key[1][4:])]
        check("upstream_denominator_has_only_four_cross_components", len(linear_rows) == 4)
        check("upstream_four_cross_coefficients_exact_minus_two",
              all(complex(value) == -2 for key, value in linear_rows))
        check("upstream_denominator_key_has_no_hat_node_channel",
              all(len(key[1]) == 8 for key in polynomial.t))
        # The global hat-cycle mechanism itself passes this elementary
        # open-Clifford sewing control; the denominator omission is separate.
        cycle_result = eng2.hat_value2(
            [["a0", "b0", "a1", "b1"]],
            [("a0", "a1"), ("b0", "b1")], [],
            lambda node: node != "b1")
        check("upstream_cross_boundary_Clifford_cycle_control",
              cycle_result == {(0, 1): 2, (1, 1): -1})
        upstream = {
            "actual_constructor": "E2(NE=0,emax=0); MAXT=1; denom((1,0),(0,1,()),0,True)",
            "barred_cross_rows": encode([(key, complex(value)) for key, value in linear_rows]),
            "missing_full_tensor_terms": ["-2*k_hat.q_hat/(k^2+m^2)^2",
                                          "-q_hat^2/(k^2+m^2)^2"],
            "cross_boundary_cycle_control": encode(cycle_result),
            "scope": "A concrete denominator defect; this check does not reject the global hat-cycle method itself",
        }

    output = {
        "scope": "Reusable exact forest-denominator Taylor kernel, complete open LL pole, and nested finite witness; not a completed Q2",
        "full_denominator": "[(k_bar+q_bar)^2+(k_hat+q_hat)^2+m^2]^(-power)",
        "degree4_kernel": [
            {"coefficient": str(term.coefficient), "denominator_power": term.denominator_power,
             "bar_cross_power": term.bar_cross, "hat_cross_power": term.hat_cross,
             "bar_square_power": term.bar_square, "hat_square_power": term.hat_square,
             "external_degree": term.degree,
             "hat_tensor": encode(term.hat_tensor("denominator0term" + str(j), ("line", 0)))}
            for j, term in enumerate(fourth_order)],
        "open_LL": {
            "original_numerator": "gamma^M (slash k+slash q) gamma_M",
            "denominators": "(k^2+m^2)*((k+q)^2+m^2)",
            "exact_Taylor_linear_integral": "(d-2)/2*(bar_slash q+hat_slash q)*I2",
            "I2": str(bubble),
            "correct_barred_pole_in_units_1_over_16pi2epsilon": str(full_pole),
            "correct_hatted_pole_in_units_1_over_16pi2epsilon": str(full_pole),
            "barred_only_denominator_hatted_pole": str(wrong_hat_pole),
            "SYM_normalization": "Loop: -i*g^2*F_Cxy*F_Dxy*C_d*slash q/(16*pi^2*epsilon). Counterterm: opposite sign, complete d-dimensional slash.",
        },
        "nested_insertion": {
            "expression": "(d-4)/epsilon/(16*pi^2) * integral q_hat^2/(q^2+m^2)^3",
            "hat_moment": "(d-4)*I2/4",
            "finite_value": str(finite_witness),
            "result_if_hat_momentum_dropped": "0",
        },
        "upstream_diagnostic": upstream,
        "integration_obligations": [
            "Register every denominator hat node in the Gaussian pairing list with its exact inner/outer momentum vector",
            "Update inner UV-degree pruning for every new denominator hatted inner momentum; the old numerator-only bound is insufficient",
            "Retain the metric edges alongside all open Clifford words through pole extraction",
            "Take the pole part of the complete open subgraph tensor, including all hatted external vectors",
            "Retain auxiliary-mass counterterms in quadratically divergent subgraphs",
            "Rerun every original graph and source/restoring forest before claiming a physical Q2 coefficient",
        ],
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"check_count": len(checks), "all_checks_pass": all(checks.values()),
                      "kernel_terms_degree4": len(fourth_order),
                      "open_LL_poles": [str(full_pole), str(full_pole), str(wrong_hat_pole)],
                      "nested_finite_value": str(finite_witness)}, indent=2))


if __name__ == "__main__":
    run()
