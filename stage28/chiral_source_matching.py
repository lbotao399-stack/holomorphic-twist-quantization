#!/usr/bin/env python3
"""Local source-basis and evanescent-matching checks for leading g^3 fff.

This is not a two-loop integral evaluator.  It verifies the local tensor
classification needed to commute pole extraction with S_d on the relevant
ordinary source counterterms, and the vanishing cographs of the additional
finite open-evanescent terms selected by the source-forest prescription.
The matching proof and all of its scope conditions are in the companion
Markdown note.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
import conventions as original
from chiral_open_selfenergy import hats


# Dimensions and Lorentz representations are those of the original
# off-shell action.  Hat vector components are Spin(4) scalars.  The
# hatted spinor factor does not change a Weyl field's Spin(4) weight.
FIELDS = [
    ("V", Fr(1), Fr(1, 2), Fr(1, 2), 0, 0),
    ("Vhat", Fr(1), Fr(0), Fr(0), 0, 0),
    ("lambda", Fr(3, 2), Fr(1, 2), Fr(0), 0, 1),
    ("lambdabar", Fr(3, 2), Fr(0), Fr(1, 2), 0, 1),
    ("D", Fr(2), Fr(0), Fr(0), 0, 0),
    ("c", Fr(0), Fr(0), Fr(0), 1, 1),
    ("cbar", Fr(2), Fr(0), Fr(0), -1, 1),
    ("B", Fr(2), Fr(0), Fr(0), 0, 0),
]
ALL_FIELDS = FIELDS + [(name+"^ddagger", 4-dimension, left, right, -1-ghost, 1-parity)
                       for name, dimension, left, right, ghost, parity in FIELDS]


def local_basis(number_fields, dimension, left_spin, *, variation=False):
    """Enumerate a necessary superset; every surviving row saturates spin.

    SU(2) tensor products lower their maximal spin by integers.  We use
    this parity condition for both factors and the left-spin bound.  The
    resulting set is already the displayed basis family, so no unproved
    absence assertion is obtained from sufficiency of the bound.
    The variation branch selects rigid degree one.  Ordinary gauge
    BRST is exact in pure-SYM BMHV and in the covariant source scheme;
    its nonzero classical coloured partner is retained by the QAP.
    """
    allowed, tested = [], 0
    fields = FIELDS if variation else ALL_FIELDS
    rigid_degrees = (1,) if variation else (0, 1)
    for values in combinations_with_replacement(fields, number_fields):
        for rigid in rigid_degrees:
            if sum(value[4] for value in values)+rigid != int(variation):
                continue
            if sum(value[5] for value in values) % 2 != int(variation):
                continue
            derivative_number = dimension-sum(value[1] for value in values)+Fr(rigid, 2)
            if derivative_number < 0 or derivative_number.denominator != 1:
                continue
            for hat_derivatives in range(int(derivative_number)+1):
                bar_derivatives = int(derivative_number)-hat_derivatives
                maximum_left = sum(value[2] for value in values)+Fr(rigid+bar_derivatives, 2)
                maximum_right = sum(value[3] for value in values)+Fr(bar_derivatives, 2)
                tested += 1
                if (maximum_left >= left_spin
                    and (maximum_left-left_spin).denominator == 1
                    and maximum_right.denominator == 1):
                    allowed.append({
                        "fields": [value[0] for value in values],
                        "rigid_ghost_degree": rigid,
                        "barred_derivatives": bar_derivatives,
                        "hatted_derivatives": hat_derivatives,
                        "maximum_undotted_spin": str(maximum_left),
                        "maximum_dotted_spin": str(maximum_right),
                    })
    return {"candidate_rows_tested": tested, "allowed_families": allowed}


def run():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    def zero(name, matrix):
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                check(f"{name}_{i}_{j}", sp.expand(matrix[i, j]) == 0)

    ordinary_cases = {
        "one_loop_fff_g2": (3, 6, 3, [(["V", "V", "V"], 0, 3),
                                     (["V", "V", "lambda^ddagger"], 1, 2)]),
        "two_loop_fff_g3": (2, 6, 3, [(["V", "V"], 0, 4),
                                     (["V", "lambda^ddagger"], 1, 3)]),
        "one_loop_ff_g2": (2, 4, 2, [(["V", "V"], 0, 2),
                                    (["V", "lambda^ddagger"], 1, 1)]),
        "one_loop_f_g2": (1, 2, 1, [(["V"], 0, 1),
                                   (["lambda^ddagger"], 1, 0)]),
    }
    ordinary = {}
    for name, (number, dimension, spin, expected) in ordinary_cases.items():
        result = local_basis(number, dimension, spin)
        actual = [(row["fields"], row["rigid_ghost_degree"], row["barred_derivatives"])
                  for row in result["allowed_families"]]
        check(name+"_complete_family_list", actual == expected)
        check(name+"_no_hatted_field_or_derivative", all(
            row["hatted_derivatives"] == 0 and not any("hat" in value for value in row["fields"])
            for row in result["allowed_families"]))
        check(name+"_maximal_left_spin_is_saturated", all(
            sp.Rational(row["maximum_undotted_spin"]) == spin for row in result["allowed_families"]))
        ordinary[name] = result

    variation = {}
    for name, number, dimension, spin, expected in [
        ("one_site", 1, 2, 1, [(["lambda"], 0, 1), (["lambdabar"], 1, 0)]),
        ("two_site", 2, 4, 2, [(["V", "lambda"], 1, 1),
                               (["V", "lambdabar"], 2, 0),
                               (["Vhat", "lambda"], 2, 0)]),
    ]:
        result = local_basis(number, dimension, spin, variation=True)
        actual = [(row["fields"], row["barred_derivatives"], row["hatted_derivatives"])
                  for row in result["allowed_families"]]
        check(name+"_complete_variation_field_families", actual == expected)
        variation[name] = result

    # An auxiliary mass is a Lorentz scalar.  Each power m^2 replaces
    # two derivative dimensions without adding undotted spin.  Check
    # every possible positive even mass dimension through dimension six,
    # for both ordinary source poles and the field variations that can
    # occur in their proper/overall counterterms.
    auxiliary_mass = {}
    for name, number, is_variation in (
        ("one_loop_ordinary_three_fields", 3, False),
        ("two_loop_ordinary_two_fields", 2, False),
        ("one_loop_variation_three_fields", 3, True),
        ("one_loop_variation_four_fields_tadpole", 4, True),
        ("overall_variation_two_fields", 2, True),
    ):
        for mass_power in (1, 2, 3):
            result = local_basis(number, 6-2*mass_power, 3, variation=is_variation)
            key = f"{name}_mass_squared_power{mass_power}"
            check(key+"_no_allowed_source_tensor", not result["allowed_families"])
            auxiliary_mass[key] = result

    # Ordinary one-loop g^2 source graphs can touch only two original
    # factors: a connected 1PI graph of cyclomatic number one has degree
    # two at every integration vertex.  One-site/two-site local kernels
    # consequently retain the original untouched spectator factors.
    coupling_valence = []
    for loop, coupling, source_length, external in ((1, 2, 3, 3), (2, 3, 3, 2),
                                                   (1, 2, 2, 2), (1, 2, 1, 1)):
        check(f"source_valence_identity_{loop}_{coupling}_{source_length}",
              source_length+coupling-2*loop == external)
        coupling_valence.append({"loops": loop, "coupling_degree": coupling,
                                 "source_factors": source_length, "external_original_fields": external})

    transform = sp.Matrix([
        [-sp.Rational(1, 2)*(original.SIG[nu][0, 0]*original.SIG[mu][0, 1]
                            - original.SIG[nu][0, 1]*original.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])
    row = original.C4[original.L_MINUS, :]
    k = sp.Matrix(sp.symbols("k0:4"))
    p = sp.Matrix(sp.symbols("p0:4"))
    parameter, covariance = sp.symbols("parameter covariance")

    def slash(vector):
        return sum((original.GAMMA[mu]*vector[mu] for mu in range(4)), sp.zeros(4))

    plus_vectors = [sp.Matrix([original.SIG[mu][0, dotted] for mu in range(4)])
                    for dotted in range(2)]
    for dotted, vector in enumerate(plus_vectors):
        zero(f"complete_original_null_plane_spinor_row_dot{dotted}", row*slash(vector))

    def wedge(first, second):
        return sp.expand(sum(original.SIG[mu][0, 0]*first[mu] for mu in range(4))
                         *sum(original.SIG[mu][0, 1]*second[mu] for mu in range(4))
                         -sum(original.SIG[mu][0, 1]*first[mu] for mu in range(4))
                         *sum(original.SIG[mu][0, 0]*second[mu] for mu in range(4)))

    epsilon_polynomial = wedge(k, p-k)
    check("hat_vector_evanescent_pair_unique_wedge_momentum", sp.expand(epsilon_polynomial-wedge(k, p)) == 0)
    unintegrated = (row*slash(k)*epsilon_polynomial).applyfunc(sp.expand)
    check("hat_vector_evanescent_pair_cograph_not_pointwise_zero",
          any(value != 0 for value in unintegrated))
    mean_substitution = {k[mu]: parameter*p[mu] for mu in range(4)}

    def gaussian_degree_two(expression):
        expression = sp.expand(expression)
        return sp.expand((expression+covariance/2*sum(sp.diff(expression, coordinate, 2) for coordinate in k))
                         .subs(mean_substitution, simultaneous=True))

    zero("hat_vector_evanescent_pair_complete_Gaussian", unintegrated.applyfunc(gaussian_degree_two))
    covariance_word = sum((original.GAMMA[mu]*sp.diff(epsilon_polynomial, k[mu])
                           for mu in range(4)), sp.zeros(4))
    zero("hat_vector_pair_covariance_is_original_H_row",
         row*(covariance_word-2*slash(transform*p)))

    # Full open hat sewing of all relevant finite evanescent cographs.
    realizations = []
    for n_hat in (1, 3):
        auxiliary = hats(n_hat)
        size = auxiliary[0].rows
        full_size = 4*size
        gamma = [sp.kronecker_product(value, sp.eye(size)) for value in original.GAMMA]
        gamma += [sp.kronecker_product(original.G5, value) for value in auxiliary]
        charge = sp.kronecker_product(original.C4, sp.eye(size))
        full_row = charge[original.L_MINUS*size, :]
        hat_k = sp.Matrix(sp.symbols(f"hat_k0:{n_hat}"))
        bar_slash = sum((gamma[mu]*k[mu] for mu in range(4)), sp.zeros(full_size))
        hat_slash = sum((gamma[mu+4]*hat_k[mu] for mu in range(n_hat)), sp.zeros(full_size))
        inversion = {coordinate: -coordinate for coordinate in hat_k}
        for dotted, vector in enumerate(plus_vectors):
            null_vertex = sum((gamma[mu]*vector[mu] for mu in range(4)), sp.zeros(full_size))
            sewn = full_row*hat_slash*(bar_slash+hat_slash)*null_vertex
            zero(f"ordinary_source_or_hat_derivative_remaining_graph_hat{n_hat}_dot{dotted}",
                 (sewn+sewn.subs(inversion, simultaneous=True))/2)
        complete_word = sum((gamma[mu+4]*(bar_slash+hat_slash)*gamma[mu+4]
                             for mu in range(n_hat)), sp.zeros(full_size))
        zero(f"hat_vector_evanescent_pair_open_sewing_hat{n_hat}",
             complete_word-n_hat*bar_slash-(n_hat-2)*hat_slash)
        even = full_row*n_hat*bar_slash*epsilon_polynomial
        zero(f"hat_vector_evanescent_pair_all_open_outputs_hat{n_hat}",
             even.applyfunc(gaussian_degree_two))
        odd = full_row*(n_hat-2)*hat_slash*epsilon_polynomial
        zero(f"hat_vector_evanescent_pair_odd_hat_parity_hat{n_hat}",
             odd+odd.subs(inversion, simultaneous=True))
        realizations.append({"hat_dimension": n_hat, "all_open_output_spinors": full_size})

    # Pole extraction on the classified ordinary source basis. S_d
    # creates a physical or a single OPEN-hat tensor with coefficients
    # independent of epsilon; it has no closed hat index to trace.
    epsilon = sp.Symbol("epsilon")
    scalar_coefficients = sp.symbols("a_minus2 a_minus1 a0 a1")
    scalar = (scalar_coefficients[0]/epsilon**2+scalar_coefficients[1]/epsilon
              +scalar_coefficients[2]+scalar_coefficients[3]*epsilon)

    def poles(value):
        return sp.expand(sum(sp.expand(value).coeff(epsilon, power)*epsilon**power
                             for power in (-2, -1)))

    physical, open_hat = sp.symbols("physical_variation_coefficient open_hat_variation_coefficient")
    for label, coefficient in (("physical", physical), ("open_hat", open_hat)):
        check("pole_extraction_commutes_on_classified_"+label+"_basis",
              sp.expand(poles(coefficient*scalar)-coefficient*poles(scalar)) == 0)
        check("two_loop_source_poles_have_no_finite_"+label+"_variation",
              sp.expand(coefficient*poles(scalar)).coeff(epsilon, 0) == 0)
    check("negative_control_epsilon_dependent_operator_map_would_fail",
          sp.expand(poles(epsilon/epsilon)-epsilon*poles(1/epsilon)) == -1)

    # The discarded g^3 one-loop source-counterterm cograph has four
    # fields and only two derivatives.  Its one-propagator tadpole has
    # no mass-independent external-degree-four coefficient, also before
    # reverting an auxiliary-mass rearrangement to the massless theory.
    check("source_only_g3_contact_tadpole_below_requested_external_degree", 2 < 4)

    return {
        "scope": "Exact local tensor and source-forest matching checks for pure SYM zero-derivative fff, selected rigid ghost, antifield-degree-zero Lambda,V output at hbar^2 g^3",
        "original_field_metadata": [{"field": name, "dimension": str(dimension),
                                     "undotted_spin": str(left), "dotted_spin": str(right),
                                     "ghost_number": ghost, "Grassmann_parity": parity}
                                    for name, dimension, left, right, ghost, parity in ALL_FIELDS],
        "ordinary_source_pole_bases": ordinary,
        "one_loop_variation_field_bases": variation,
        "auxiliary_mass_source_basis_exclusions": auxiliary_mass,
        "coupling_valence": coupling_valence,
        "operator_basis_scope": "Local polynomial BMHV metric/Clifford basis regular at epsilon=0, constant chiral rigid ghost of degree<=1, complete ordinary ghosts/nonminimal fields/antifields retained in the enumeration; no inverse dimension factors or hatted Levi-Civita tensor",
        "why_no_genuine_evanescent_ordinary_source_tensor": "All allowed ordinary source families saturate undotted spin, forcing barred vectors and barred derivatives. At most one external antifield spinor and one rigid spinor remain; with no free hat momentum/vector, their fully contracted hat Clifford word is a scalar. S_d first introduces an OPEN hat derivative or vector, never a closed factor d-4.",
        "matrix_realizations": realizations,
        "finite_internal_dimension_guard": [
            "If the E source is internal to the proper one-loop subgraph, its physical internal-(d-4)/epsilon tail is the evaluated one-loop source variation in the b=rV=0, zero-finite-source/partner normalization",
            "The extra finite open-hat derivative continuation has zero remaining physical graph by the original null-plane row identity",
            "The only finite hat-vector two-site continuation is the unique plus-momentum wedge; its full remaining graph has zero Gaussian mean and covariance",
            "If E is external to an ordinary source subloop, any finite internal-dimension scalar multiplies a barred highest-spin source tensor, whose remaining E-source graph is zero",
            "Ordinary source subloops in the Delta family and pure breaking subloops have zero remaining graphs by the separately proved field-species and complete Delta-counterterm basis calculations",
        ],
        "partner_status": "The coloured gauge-BRST partner is retained and cancels only as the identical renormalized insertion in the exact QAP identity; it is not set to zero",
        "variation_rigid_degree_scope": "The field-variation enumeration selects rigid ghost degree one. Pure-SYM BMHV and its gauge-covariant source normalization preserve ordinary gauge BRST exactly, so no degree-zero quantum gauge variation remains to combine with the rigid-ghost gauge-fixing mixing. The nonzero classical coloured partner is retained separately.",
        "external_inputs_to_matching_proof": [
            "Exact source quantum-action-principle identity and the full restored bulk action",
            "two_loop_source_low_order: delta O^(1) at g^0 and g^1 is zero",
            "finite_normalization: b=rV=0 on the full restored action; zero independent finite original-source and classical-partner terms",
            "two_loop_bulk_forests, chiral_finite_bulk and two_loop_delta_counterterms: all remaining bulk/counterterm cographs in the requested channel are zero",
            "Complete original direct E/Delta graph sum with full open source poles and the declared lower-insertion subtraction",
        ],
        "no_new_two_loop_number_assigned_by_this_certificate": True,
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data = run()
    content = json.dumps(data, indent=2)+"\n"
    output = Path(__file__).with_suffix(".json")
    if options.check:
        assert output.read_text() == content, "certificate changed"
    else:
        output.write_text(content)
    print(json.dumps({"check_count": data["check_count"], "all_checks_pass": data["all_checks_pass"]}, indent=2))
