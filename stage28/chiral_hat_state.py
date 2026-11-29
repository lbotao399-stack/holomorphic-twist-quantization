#!/usr/bin/env python3
"""Exact distinction between the original constant hat spinor and a trace.

This certificate proves a Clifford-algebra obstruction to a general
per-open-chain scalar-trace rule.  It does not assert that its independent
rank-three tensor has a nonzero coefficient in a specified Feynman graph.
"""
from __future__ import annotations

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import sympy as sp


def sparse(matrix):
    return {"shape": list(matrix.shape), "unlisted_entries": "0",
            "entries": [[i, j, str(matrix[i, j])]
                        for i in range(matrix.rows) for j in range(matrix.cols)
                        if matrix[i, j] != 0]}


def run():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    identity = sp.eye(2)
    exchange = sp.Matrix([[0, 1], [1, 0]])
    sign = sp.diag(1, -1)
    antisymmetric = sp.Matrix([[0, 1], [-1, 0]])
    seven = [sp.kronecker_product(*factors) for factors in (
        (antisymmetric, antisymmetric, antisymmetric),
        (identity, sign, antisymmetric),
        (identity, exchange, antisymmetric),
        (sign, antisymmetric, identity),
        (exchange, antisymmetric, identity),
        (antisymmetric, identity, sign),
        (antisymmetric, identity, exchange),
    )]
    gamma = [sp.kronecker_product(value, sign) for value in seven]
    gamma.append(sp.kronecker_product(sp.eye(8), antisymmetric))
    charge = sp.eye(16)
    for i, first in enumerate(gamma):
        check(f"original_symmetric_charge_antisymmetric_gamma_{i}",
              charge*first == -(charge*first).T)
        for j, second in enumerate(gamma):
            check(f"complete_Clifford_relation_{i}_{j}",
                  first*second+second*first == -2*int(i == j)*charge)

    volume = sp.eye(16)
    for value in gamma:
        volume = volume*value
    check("eight_gamma_product_symmetric", volume == volume.T)
    check("eight_gamma_product_square_one", volume*volume == sp.eye(16))
    for i, value in enumerate(gamma):
        check(f"eight_gamma_product_anticommutes_{i}", volume*value+value*volume == sp.zeros(16))

    commuting = sp.Matrix(sp.symbols("constant_spinor0:16"))
    norm = (commuting.T*charge*commuting)[0]
    chirality = (commuting.T*charge*volume*commuting)[0]
    three_forms = []
    for i, j, k in combinations(range(8), 3):
        word = gamma[i]*gamma[j]*gamma[k]
        check(f"rank_three_charge_word_symmetric_{i}_{j}_{k}", word == word.T)
        check(f"rank_three_normalized_trace_zero_{i}_{j}_{k}", sp.trace(word) == 0)
        three_forms.append(((i, j, k), word, (commuting.T*word*commuting)[0]))

    # This is the complete quartic Fierz identity, not a numerical fit.
    # All 3876 degree-four monomials in the 16 independent commuting
    # spinor entries are checked separately.
    actual = sp.Poly(sp.expand(sum(value**2 for _, _, value in three_forms)), *commuting)
    expected = sp.Poly(sp.expand(7*(norm**2-chirality**2)), *commuting)
    for indices in combinations_with_replacement(range(16), 4):
        powers = tuple(indices.count(i) for i in range(16))
        check("quartic_Fierz_coefficient_"+"_".join(map(str, indices)),
              actual.coeff_monomial(powers) == expected.coeff_monomial(powers))
    check("quartic_tensor_not_identically_zero", actual != 0)

    first = sp.eye(16)[:, 0]
    second = sp.eye(16)[:, 1]
    states = []
    for label, state, wanted_chirality, wanted_value in (
        ("mixed_chirality", first, 0, 7),
        ("positive_chirality", (first+second)/sp.sqrt(2), 1, 0),
        ("negative_chirality", (first-second)/sp.sqrt(2), -1, 0),
    ):
        measured = sp.simplify(sum((state.T*word*state)[0]**2 for _, word, _ in three_forms))
        check(label+"_same_original_unit_normalization", (state.T*charge*state)[0] == 1)
        check(label+"_exact_chirality", (state.T*volume*state)[0] == wanted_chirality)
        check(label+"_rank_three_contraction", measured == wanted_value)
        for i, value in enumerate(gamma):
            check(f"{label}_commuting_rank_one_bilinear_zero_{i}", (state.T*value*state)[0] == 0)
        for i, j in combinations(range(8), 2):
            check(f"{label}_commuting_rank_two_bilinear_zero_{i}_{j}",
                  (state.T*gamma[i]*gamma[j]*state)[0] == 0)
        states.append({"state": label, "complete_spinor": [str(value) for value in state],
                       "norm": "1", "eight_gamma_chirality": str(wanted_chirality),
                       "sum_over_ordered_distinct_triples": str(6*measured),
                       "sum_over_increasing_triples": str(measured)})

    return {
        "scope": "An exact original-sign Clifford counterexample to identifying a normalized commuting constant hatted spinor with a normalized trace on each open fermion chain; no Feynman coefficient is asserted",
        "hatted_dimension_for_counterexample": 8,
        "open_hatted_spinor_dimension": 16,
        "charge_conjugation": sparse(charge),
        "all_eight_original_sign_generators": [sparse(value) for value in gamma],
        "complete_quartic_Fierz_identity": "sum_{m<n<p} (s^T Gamma_m Gamma_n Gamma_p s)^2 = 7*((s^T s)^2-(s^T Gamma_1...Gamma_8 s)^2)",
        "ordered_triple_identity": "sum_{m,n,p} (s^T Gamma_[m Gamma_n Gamma_p] s)^2 = 42*((s^T s)^2-(s^T Gamma_1...Gamma_8 s)^2), with antisymmetrization weight 1/3!",
        "same_normalization_different_rank_three_values": states,
        "normalized_trace_rule_value_for_every_state": "0",
        "meaning": "Rank-three cross-chain tensors are independent of the scalar normalization. A calculation may discard them only after proving their own coefficients vanish or after explicitly choosing an additional continuation prescription.",
        "leading_mixed_graph_boundary": "The leading g^3 mixed graph rank census is a separate calculation. Its proposed adjacent equal-momentum hat-slash cancellation is neither assumed nor contradicted by this certificate.",
        "no_analytic_continuation_inferred_from_integer_dimension": True,
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = run()
    content = json.dumps(data, indent=2)+"\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == content, "certificate changed"
    else:
        path.write_text(content)
    print(json.dumps({"check_count": data["check_count"], "all_checks_pass": data["all_checks_pass"]}))
