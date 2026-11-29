#!/usr/bin/env python3
"""Exact finite-normalization lemma for the original one-loop SYM sources.

This is a canonical field/coupling change, not a loop amplitude calculator.
It verifies all original pure-SYM vertex scaling weights, including gauge
ghosts and antifields, and solves the two relevant normalization conditions.
No cohomology representatives or restricted propagators enter this file.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV


def certificate():
    alpha, beta, eta = sp.symbols("alpha beta eta")
    initial_a, initial_b, initial_r = sp.symbols("initial_a initial_b initial_r")
    weights = {"V": alpha, "Lambda": beta, "D": eta, "c": alpha,
               "cbar": -alpha, "B": -alpha, "g": -alpha,
               "gauge_parameter": 2 * alpha}
    weights.update({field + "^ddagger": -weights[field]
                    for field in ("V", "Lambda", "D", "c", "cbar", "B")})
    # Each row keeps the full original covariant structure. Numerical action
    # coefficients and spinor indices do not change under scalar rescaling.
    vertices = [
        ("gauge kinetic", {"V": 2}, 2 * alpha),
        ("three-vector", {"g": 1, "V": 3}, 2 * alpha),
        ("four-vector", {"g": 2, "V": 4}, 2 * alpha),
        ("Majorana kinetic", {"Lambda": 2}, 2 * beta),
        ("gaugino-vector", {"g": 1, "V": 1, "Lambda": 2}, 2 * beta),
        ("auxiliary quadratic", {"D": 2}, 2 * eta),
        ("vector BRST derivative", {"V^ddagger": 1, "c": 1}, 0),
        ("vector BRST connection", {"V^ddagger": 1, "g": 1, "V": 1, "c": 1}, 0),
        ("gaugino BRST", {"Lambda^ddagger": 1, "g": 1, "c": 1, "Lambda": 1}, 0),
        ("auxiliary BRST", {"D^ddagger": 1, "g": 1, "c": 1, "D": 1}, 0),
        ("ghost BRST", {"c^ddagger": 1, "g": 1, "c": 2}, 0),
        ("nonminimal BRST doublet", {"cbar^ddagger": 1, "B": 1}, 0),
        ("vector SUSY", {"V^ddagger": 1, "Lambda": 1}, beta - alpha),
        ("gaugino SUSY field strength, linear", {"Lambda^ddagger": 1, "V": 1}, alpha - beta),
        ("gaugino SUSY field strength, quadratic", {"Lambda^ddagger": 1, "g": 1, "V": 2}, alpha - beta),
        ("gaugino SUSY auxiliary", {"Lambda^ddagger": 1, "D": 1}, eta - beta),
        ("auxiliary SUSY derivative", {"D^ddagger": 1, "Lambda": 1}, beta - eta),
        ("auxiliary SUSY connection", {"D^ddagger": 1, "g": 1, "V": 1, "Lambda": 1}, beta - eta),
        ("gauge fixing multiplier", {"B": 1, "V": 1}, 0),
        ("gauge fixing multiplier square", {"gauge_parameter": 1, "B": 2}, 0),
        ("Faddeev-Popov kinetic", {"cbar": 1, "c": 1}, 0),
        ("Faddeev-Popov vertex", {"cbar": 1, "g": 1, "V": 1, "c": 1}, 0),
        ("SUSY gauge fixing mixing", {"cbar": 1, "Lambda": 1}, beta - alpha),
    ]
    rows = []
    for name, powers, expected in vertices:
        actual = sp.expand(sum(weights[key] * power for key, power in powers.items()))
        assert sp.expand(actual - expected) == 0, name
        rows.append({"vertex": name, "field_and_coupling_powers": powers,
                     "infinitesimal_weight": str(actual)})

    # A coordinate and its antifield scale inversely, preserving every
    # original BV pair, for bosons and fermions alike.
    canonical_pairs = []
    for field in ("V", "Lambda", "D", "c", "cbar", "B"):
        assert sp.expand(weights[field] + weights[field + "^ddagger"]) == 0
        canonical_pairs.append(field)

    conditions = sp.Matrix([initial_b + 2 * beta, initial_r + beta - alpha])
    jacobian = conditions.jacobian([alpha, beta])
    assert jacobian.det() == 2
    solution = {beta: -initial_b / 2, alpha: initial_r - initial_b / 2}
    assert conditions.subs(solution, simultaneous=True) == sp.zeros(2, 1)
    final_a = sp.expand((initial_a + 2 * alpha).subs(solution, simultaneous=True))
    assert final_a == initial_a - initial_b + 2 * initial_r

    # Independent finite substitution: expand the exact multiplicative
    # coefficients rather than their linear transformation matrix.
    hbar = sp.Symbol("hbar")
    exact_b = (1 + hbar * initial_b) * sp.exp(2 * hbar * beta)
    exact_r = (1 + hbar * initial_r) * sp.exp(hbar * (beta - alpha))
    assert sp.expand(sp.diff(exact_b, hbar).subs(hbar, 0).subs(solution)) == 0
    assert sp.expand(sp.diff(exact_r, hbar).subs(hbar, 0).subs(solution)) == 0

    # Check the affected original source tensor directly, for every original
    # momentum coordinate and every Majorana component, with no EOM imposed.
    p = sp.symbols("p0:4")
    lambda_entries = sp.Matrix(sp.symbols("Lambda0:4"))
    q_vector = [sp.I * (CV.XI4.T * CV.C4 * CV.GAMMA[mu] * lambda_entries)[0]
                for mu in range(4)]
    q_vector_plus = [sum(CV.SIG[mu][0, dotted] * q_vector[mu] for mu in range(4))
                     for dotted in range(2)]
    derivative_plus = [sum(CV.SIG[mu][0, dotted] * sp.I * p[mu] for mu in range(4))
                       for dotted in range(2)]
    q_f = sp.expand(sp.I / 2 * (derivative_plus[0] * q_vector_plus[1]
                              - derivative_plus[1] * q_vector_plus[0]))
    eom = sp.expand(sum((CV.C4 * CV.GAMMA[mu] * lambda_entries)[CV.L_MINUS]
                        * sp.I * p[mu] for mu in range(4)))
    assert sp.expand(q_f + eom) == 0
    source_components = []
    for mu in range(4):
        for spinor in range(4):
            actual = sp.expand(q_f).coeff(p[mu]).coeff(lambda_entries[spinor])
            expected = -sp.expand(eom).coeff(p[mu]).coeff(lambda_entries[spinor])
            assert actual == expected
            source_components.append({"momentum_coordinate": mu, "Majorana_component": spinor,
                                      "Q_f_coefficient": str(actual)})
    assert q_f != 0  # Negative control: an antifield counterterm can contribute.

    return {
        "schema": "stage28-finite-normalization-v1",
        "scope": "Canonical normalization of relevant one-loop bulk coefficients; no loop integrals evaluated here.",
        "input_theorem": "Existence of a full restored action in the anomaly-free Stage22 setting.",
        "conditions": {"finite_gaugino_kinetic_coefficient": "b=0",
                       "finite_V_antifield_QV_coefficient": "r_V=0"},
        "canonical_pairs_verified": canonical_pairs,
        "complete_vertex_weights": rows,
        "normalization_jacobian": [[str(x) for x in jacobian.row(i)] for i in range(2)],
        "normalization_jacobian_determinant": str(jacobian.det()),
        "solution": {"alpha": str(solution[alpha]), "beta": str(solution[beta])},
        "resulting_gauge_kinetic_coefficient": str(final_a),
        "gauge_kinetic_value_not_fixed_by_this_lemma": True,
        "independent_exact_exponential_substitution_checks": 2,
        "source_field_strength_original_components": source_components,
        "source_field_strength_variation_is_minus_original_EOM": True,
        "negative_control_antifield_bracket_does_not_vanish_automatically": True,
        "all_checks_pass": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = Path(__file__).with_suffix(".json")
    output = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    if args.check:
        assert path.read_text() == output, "finite_normalization.json differs"
    else:
        path.write_text(output)
    print("finite normalization: 23 full vertex weights, 6 canonical pairs, 16 source tensor entries; all checks pass")


if __name__ == "__main__":
    main()
