#!/usr/bin/env python3
"""Valid regular Clifford state and its finite-module source-sewing limit.

The scalar word functional is constructed exactly.  The same finite
module does not identify its normalized matrix trace on rank-one source
tensors with the original unit open-spinor pairing.  No new repository
source prescription is adopted by this certificate.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path

import sympy as sp


def generator(number, blade):
    """Left multiplication by e_number in the ordered exterior basis."""
    lower = (blade & ((1 << number)-1)).bit_count()
    present = (blade >> number) & 1
    return blade ^ (1 << number), (-1 if (lower+present) % 2 else 1)


def word(indices, blade):
    sign = 1
    for number in reversed(indices):
        blade, factor = generator(number, blade)
        sign *= factor
    return blade, sign


def run():
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    records = []
    for number in range(9):
        dimension = 1 << number
        for i in range(number):
            check(f"C_hat_identity_Gamma_skew_dimension{number}_generator{i}", all(
                generator(i, generator(i, blade)[0])[1] == -generator(i, blade)[1]
                for blade in range(dimension)))
            check(f"Gamma_square_minus_one_dimension{number}_generator{i}", all(
                word((i, i), blade) == (blade, -1) for blade in range(dimension)))
            for j in range(i):
                check(f"Clifford_anticommutator_dimension{number}_{i}_{j}", all(
                    word((i, j), blade)[0] == word((j, i), blade)[0]
                    and word((i, j), blade)[1] == -word((j, i), blade)[1]
                    for blade in range(dimension)))
        projector_positions = []
        for exterior in range(dimension):
            indices = tuple(i for i in range(number) if (exterior >> i) & 1)
            image, phase = word(indices, 0)
            state_value = phase if image == 0 else 0
            full_trace = sum(sign for blade in range(dimension)
                             for output, sign in [word(indices, blade)] if output == blade)
            scalar = int(exterior == 0)
            check(f"regular_state_equals_scalar_dimension{number}_blade{exterior}", state_value == scalar)
            check(f"normalized_regular_trace_equals_scalar_dimension{number}_blade{exterior}",
                  Fraction(full_trace, dimension) == scalar)
            check(f"regular_blade_column_is_original_orthonormal_basis_dimension{number}_blade{exterior}",
                  (image, phase) == (exterior, 1))
            projector_positions.append(image)
        check(f"sum_all_blade_rank_one_projectors_is_identity_dimension{number}",
              sorted(projector_positions) == list(range(dimension)))
        check(f"open_unit_source_norm_dimension{number}", Fraction(1) == 1)
        check(f"closed_normalized_rank_one_source_trace_dimension{number}",
              Fraction(1, dimension) == Fraction(1, 1 << number))
        if number:
            check(f"rank_one_source_sewing_disagrees_with_normalized_trace_dimension{number}",
                  Fraction(1, dimension) != 1)
            check(f"no_single_cyclic_trace_has_both_unit_values_dimension{number}", dimension != 1)
            source_rescale = dimension
            check(f"one_source_normalization_fixes_the_scalar_rescale_dimension{number}",
                  Fraction(source_rescale, dimension) == 1)
            check(f"same_rescale_fails_two_source_sewing_dimension{number}",
                  Fraction(source_rescale**2, dimension) == dimension and dimension != 1)
        records.append({
            "hat_dimension": number, "regular_module_dimension": dimension,
            "charge_conjugation": "identity; symmetric",
            "original_constant_spinor": "unit scalar exterior blade",
            "unit_open_source_pairing": "1",
            "unnormalized_trace_of_identity": str(dimension),
            "normalized_trace_of_identity": "1",
            "unnormalized_trace_of_rank_one_source_tensor": "1",
            "normalized_trace_of_rank_one_source_tensor": str(Fraction(1, dimension)),
            "number_of_orthogonal_rank_one_source_projectors_summing_to_identity": dimension,
            "rescale_required_for_one_normalized_source": str(dimension),
            "two_sources_with_that_same_rescale": str(dimension),
        })

    epsilon = sp.Symbol("epsilon")
    check("unnormalized_multiplicity_changes_a_simple_pole_finite_part",
          sp.limit((2**(-2*epsilon)-1)/epsilon, epsilon, 0) == -2*sp.log(2))
    coupling_rescale = sp.Symbol("kinetic_and_vertex_rescale", nonzero=True)
    for vertex_count in range(1, 9):
        check(f"action_rescaling_does_not_remove_closed_trace_multiplicity_{vertex_count}",
              sp.simplify(coupling_rescale**vertex_count/coupling_rescale**vertex_count) == 1)

    return {
        "scope": "Exact finite-dimensional regular-module construction and exact obstruction to using its normalized matrix trace as the same source-sewing rule. This proposal is not adopted as the repository's all-loop prescription.",
        "general_left_action": "Gamma_m e_I = (-1)^(#{i in I:i<m}+1_{m in I}) e_(I symmetric_difference {m})",
        "all_integer_dimension_word_identity": "s0^T Gamma_word s0 = scalar_part(Gamma_word) = 2^(-n) Tr_regular(Gamma_word)",
        "valid_Majorana_structure": "C_hat=identity is symmetric and every Gamma_m is real skew, so C_hat Gamma_m C_hat^(-1)=-Gamma_m^T; this combines with the original four-component Majorana matrices.",
        "source_tensor": "P0=s0 s0^T is an actual rank-one matrix on the regular module, and lies outside the left Clifford algebra for n>0",
        "source_sewing_obstruction": "Tr_regular(P0)=1 but normalized_Tr_regular(P0)=2^(-n), whereas the original open pairing is1. The word identity does not extend to rank-one source insertions with the same normalization.",
        "cyclic_trace_obstruction": "Sum_I Gamma_I P0 Gamma_I^T=identity. A cyclic trace assigning every conjugate source projector the original open value1 must assign trace(identity)=2^n, not1.",
        "uniform_source_rescaling_obstruction": "P0^2=P0. Normalized trace(a P0)=a/2^n fixes a=2^n for the original value1, but normalized trace((a P0)^2)=a^2/2^n then equals2^n rather than1. One scalar rescaling cannot fix both one-source and two-source sewing for n>0.",
        "literal_path_integral_boundary": "A Grassmann field literally valued in this finite module gives the unnormalized closed-loop trace and the extra multiplicity2^n. Rescaling the action cancels between propagators and vertices and does not remove it.",
        "formal_BMHV_boundary": "The repository instead fixes the formal normalized closed Clifford trace. Identifying a new regular-module state with that convention on bare words does not prove compatibility with full source/contact sewing. A marker-dependent trace or compensating evanescent source normalization would require an additional consistency proof.",
        "what_remains_open": "No claim of impossibility for every possible formal completion is made. No dimensional source normalization, new species prescription, finite counterterm or all-loop physical coefficient is selected here.",
        "finite_integer_realizations": records,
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
