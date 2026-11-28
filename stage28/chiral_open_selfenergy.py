#!/usr/bin/env python3
"""Full open Majorana self-energy for a two-loop BMHV forest.

The result is for pure N=1 SYM.  No terminal spinor, hat-state trace or
external hat-momentum restriction is used in its derivation.  The complete
open gamma tensor is derived in the formal Clifford algebra and replayed
as matrices with one and three hatted directions.  A separate physical
pole comparison checks the original Stage25 Wick/color normalization.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV


def hats(count):
    if count == 1:
        return [sp.Matrix([[0, 1], [-1, 0]])]
    assert count == 3
    return [sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0],
                       [0, 0, 0, -1], [0, 0, 1, 0]]),
            sp.Matrix([[0, 0, -1, 0], [0, 0, 0, 1],
                       [1, 0, 0, 0], [0, -1, 0, 0]]),
            sp.Matrix([[0, 0, 0, -1], [0, 0, -1, 0],
                       [0, 1, 0, 0], [1, 0, 0, 0]])]


def matrix_record(matrix):
    return {"shape": list(matrix.shape), "unlisted_entries": "0",
            "entries": [[i, j, str(matrix[i, j])]
                        for i, j in itertools.product(range(matrix.rows),
                                                      range(matrix.cols))
                        if matrix[i, j] != 0]}


def open_matrix_replay(count):
    hat = hats(count)
    one = sp.eye(hat[0].rows)
    gamma = [sp.kronecker_product(g, one) for g in CV.GAMMA]
    gamma += [sp.kronecker_product(CV.G5, g) for g in hat]
    charge = sp.kronecker_product(CV.C4, one)
    size = charge.rows
    identity = sp.eye(size)
    assert charge + charge.T == sp.zeros(size)
    assert all(charge * g == (charge * g).T for g in gamma)
    for a, b in itertools.product(range(len(gamma)), repeat=2):
        assert gamma[a] * gamma[b] + gamma[b] * gamma[a] == -2 * int(a == b) * identity

    rows = []
    for direction, middle in enumerate(gamma):
        # The external momentum index remains completely open.  The only
        # summed index is the internal gauge propagator's Lorentz index.
        physical = sum((charge * g * middle * g for g in gamma[:4]), sp.zeros(size))
        evanescent = sum((charge * g * middle * g for g in gamma[4:]), sp.zeros(size))
        physical_factor = 2 if direction < 4 else 4
        evanescent_factor = count if direction < 4 else count - 2
        assert physical == physical_factor * charge * middle
        assert evanescent == evanescent_factor * charge * middle
        assert physical + evanescent == (count + 2) * charge * middle
        rows.append({"external_momentum_direction": direction,
                     "external_momentum_kind": "bar" if direction < 4 else "hat",
                     "bar_vector_contraction": matrix_record(physical),
                     "hat_vector_contraction": matrix_record(evanescent),
                     "full_open_numerator": matrix_record(physical + evanescent),
                     "open_pole_spinor_matrix": matrix_record(-sp.I * charge * middle)})

    return {"hat_dimension": count, "original_open_spinor_dimension": size,
            "clifford_matrix_entries_checked": len(gamma) ** 2 * size ** 2,
            "majorana_vertex_symmetry_entries_checked": len(gamma) * size ** 2,
            "split_open_matrix_entries_checked": 2 * len(gamma) * size ** 2,
            "full_open_matrix_entries_checked": len(gamma) * size ** 2,
            "all_external_hat_components_retained": True, "directions": rows}


def physical_wick_replay():
    # This checks only the pole in the original physical external sector.
    # The open hatted result above does not call this evaluator, and no
    # finite term is inferred from its d=4 angular residue.
    import exact_fp_engine as E
    from derivative_taylor_replay import TaylorEngine

    engine = TaylorEngine(1, 1)
    ring = E.EX.ExactRing(E.EX.Model, engine)
    vertex, _ = E.EX.exact_vertices()
    result = ring.run(vertex, [vertex],
                      [("L", [1], "C"), ("L", [-1], "D")])
    colour = ((("C", "x0", "x1"), ("D", "x0", "x1")), ())
    assert set(result) == {colour}, set(result)
    actual = [sp.zeros(4) for _ in range(4)]
    for powers, dimensional in result[colour].items():
        tensor = dimensional.get(0)
        if tensor is None:
            continue
        assert sum(powers) == 1, powers
        mu = powers.index(1)
        # Both vertices are ordinary action vertices; undo the marked
        # insertion convention by the expansion factor 1/2.
        for a, b in itertools.product(range(4), repeat=2):
            actual[mu][a, b] += E.expression(tensor[a, b]) / 2
    expected = [-sp.I * CV.C4 * g for g in CV.GAMMA]
    assert actual == expected, [(i, actual[i], expected[i])
                                for i in range(4) if actual[i] != expected[i]]
    return {"colour": colour, "coefficient_unit": "g^2/(16*pi^2*epsilon)",
            "external_order": "Lambda^C(p), Lambda^D(-p)",
            "ordinary_vertex_expansion_factor": "1/2",
            "pole_entries_checked": 64,
            "complete_physical_pole_matrices": [matrix_record(m) for m in actual],
            "all_equal_to_action_derived_open_tensor": True,
            "does_not_determine_external_hat_tensor": True}


def certificate():
    n, epsilon = sp.symbols("n epsilon")
    # These four identities follow by one use of the anticommutator:
    # gamma_M gamma_N = -gamma_N gamma_M - 2 delta_MN.
    def contracted_word(dimension, middle_in_summed_sector):
        # gamma_M gamma_N gamma_M = gamma_N - 2 delta_MN gamma_M.
        return sp.expand(dimension - 2 * int(middle_in_summed_sector))
    split = {"bar_vector_bar_momentum": contracted_word(sp.Integer(4), True),
             "hat_vector_bar_momentum": contracted_word(n, False),
             "bar_vector_hat_momentum": contracted_word(sp.Integer(4), False),
             "hat_vector_hat_momentum": contracted_word(n, True)}
    bar = split["bar_vector_bar_momentum"] + split["hat_vector_bar_momentum"]
    hat = split["bar_vector_hat_momentum"] + split["hat_vector_hat_momentum"]
    assert bar == n + 2 and hat == n + 2
    # Source convention: external momenta p,-p; internal denominators
    # k^2 (k+p)^2.  Exchanging k <-> -p-k gives integral k = -p/2.
    vector_moment = -sp.Rational(1, 2)
    # Each Majorana action vertex is 1/2; its two choices of background
    # fermion give two equal terms.  The Gaussian contraction sign is -1.
    mixed_vertex = sp.Rational(1, 2) * 2
    connected_expansion = sp.Rational(1, 2)
    fermion_reordering = -1
    propagator_phase = -sp.I
    action_factor = mixed_vertex ** 2 * connected_expansion * fermion_reordering * propagator_phase
    assert action_factor == sp.I / 2
    amputated_factor = 2 * action_factor
    assert amputated_factor == sp.I
    bar_factor = sp.expand(amputated_factor * vector_moment * bar)
    hat_factor = sp.expand(amputated_factor * vector_moment * hat)
    assert bar_factor == hat_factor
    assert sp.expand(bar_factor + sp.I * (1 + n / 2)) == 0
    assert sp.expand(bar_factor.subs(n, -2 * epsilon) + sp.I * (1 - epsilon)) == 0
    # A physical external self-energy alone cannot detect this error.
    truncated_bar = split["bar_vector_bar_momentum"] / 2
    truncated_hat = split["bar_vector_hat_momentum"] / 2
    assert truncated_bar == 1 and truncated_hat == 2

    x = sp.Symbol("x", positive=True)
    scalar_parameter = sp.gamma(1 - epsilon) ** 2 / sp.gamma(2 - 2 * epsilon)
    # Beta-integral symmetry establishes the first moment in d dimensions.
    beta_first = sp.gamma(2 - epsilon) * sp.gamma(1 - epsilon) / sp.gamma(3 - 2 * epsilon)
    first_moment_ratio = sp.simplify(sp.expand_func(beta_first / scalar_parameter))
    assert first_moment_ratio == sp.Rational(1, 2)
    assert sp.limit(epsilon * sp.gamma(epsilon) * scalar_parameter, epsilon, 0) == 1

    replay = [open_matrix_replay(count) for count in (1, 3)]
    physical = physical_wick_replay()
    return {"schema": "stage28-open-majorana-selfenergy-v1",
            "theory": "pure N=1 SYM, manuscript BMHV continuation, Feynman gauge, weight exp(S/hbar)",
            "external_order": "Lambda^C(p), Lambda^D(-p), with full d-dimensional p",
            "colour": "F_Cxy*F_Dxy",
            "symbolic_clifford_reduction": "gamma_M*gamma_N*gamma_M = gamma_N - 2*delta_MN*gamma_M, with M fixed; sum within each declared Lorentz sector",
            "split_clifford_coefficients": {key: str(value) for key, value in split.items()},
            "bar_and_hat_coefficients_before_vector_integration": str(bar),
            "majorana_action_vertex_coefficient": "1/2",
            "mixed_background_quantum_vertex_coefficient": str(mixed_vertex),
            "connected_expansion_factor": str(connected_expansion),
            "fermion_reordering_sign": str(fermion_reordering),
            "propagator_phase": str(propagator_phase),
            "quadratic_action_numerator_factor": str(action_factor),
            "amputated_numerator_factor": str(amputated_factor),
            "vector_bubble_first_moment": str(vector_moment),
            "complete_bar_bubble_factor": str(bar_factor),
            "complete_hat_bubble_factor": str(hat_factor),
            "scalar_bubble": "mu^(2*epsilon)/(4*pi)^(2-epsilon)*Gamma(epsilon)*Gamma(1-epsilon)^2/Gamma(2-2*epsilon)*(bar_p^2+hat_p^2)^(-epsilon)",
            "full_amputated_bubble": "-i*g^2*F_Cxy*F_Dxy*(1-epsilon)*C_d*(bar_slash_p+hat_slash_p)*scalar_bubble",
            "pole_open_tensor": "-i*g^2/(16*pi^2*epsilon)*F_Cxy*F_Dxy*C_d*(bar_slash_p+hat_slash_p)",
            "MS_counterterm_open_tensor": "+i*g^2/(16*pi^2*epsilon)*F_Cxy*F_Dxy*C_d*(bar_slash_p+hat_slash_p)",
            "MS_counterterm_action": "-g^2/(32*pi^2*epsilon)*F_Cxy*F_Dxy*Integral Lambda^C^T*C_d*gamma^M*partial_M Lambda^D",
            "MS_bar_kinetic_counterterm_relative_to_tree": "-g^2*F_Cxy*F_Dxy/(16*pi^2*epsilon)",
            "MS_hat_kinetic_counterterm_relative_to_tree": "-g^2*F_Cxy*F_Dxy/(16*pi^2*epsilon)",
            "negative_control_omit_hat_vector_vertices": {"bar_pole_multiplier": "1", "hat_pole_multiplier": "2", "incorrect": True},
            "beta_first_moment_ratio": str(first_moment_ratio),
            "open_matrix_replay": replay,
            "physical_Wick_normalization_replay": physical,
            "scope": "One uncontracted bulk one-loop forest counterterm. This is not a two-loop composite-source coefficient, and it does not supply source-contact or vertex subtractions.",
            "all_checks_pass": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    value = certificate()
    output = json.dumps(value, indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == output, "chiral_open_selfenergy.json differs"
    else:
        path.write_text(output)
    print("open Majorana self-energy: complete barred/hatted pole, exact Majorana orientation, 64 physical pole entries; all checks pass")


if __name__ == "__main__":
    main()
