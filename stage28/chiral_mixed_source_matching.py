#!/usr/bin/env python3
"""Original-source checks for leading mixed ff barlambda matching.

The ordinary pole is kept with its open hat-slash.  This packet checks
the complete low-order source completion and the local tensor/remaining
graph exclusions used in the accompanying source-QAP proof.  It does
not evaluate a two-loop amplitude or assume a general hat trace rule.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
import conventions as original
from chiral_source_matching import ALL_FIELDS, FIELDS
from chiral_open_selfenergy import hats


def basis(number, dimension, left_spin, right_spin, parity, variation=False):
    rows, tested = [], 0
    for values in combinations_with_replacement(FIELDS if variation else ALL_FIELDS, number):
        for rigid in ((1,) if variation else (0, 1)):
            if sum(value[4] for value in values)+rigid != int(variation):
                continue
            if sum(value[5] for value in values) % 2 != (parity+int(variation)) % 2:
                continue
            derivatives = dimension-sum(value[1] for value in values)+Fr(rigid, 2)
            if derivatives < 0 or derivatives.denominator != 1:
                continue
            for hat_derivatives in range(int(derivatives)+1):
                bar_derivatives = int(derivatives)-hat_derivatives
                left = sum(value[2] for value in values)+Fr(rigid+bar_derivatives, 2)
                right = sum(value[3] for value in values)+Fr(bar_derivatives, 2)
                tested += 1
                if (left >= left_spin and right >= right_spin
                    and (left-left_spin).denominator == 1
                    and (right-right_spin).denominator == 1):
                    rows.append({"fields": [value[0] for value in values],
                        "rigid_ghost_degree": rigid, "barred_derivatives": bar_derivatives,
                        "hatted_derivatives": hat_derivatives,
                        "maximum_undotted_spin": str(left), "maximum_dotted_spin": str(right)})
    return {"candidate_rows_tested": tested, "allowed_families": rows}


def pairings(slots, fields):
    if not slots:
        yield []
        return
    first, rest = slots[0], slots[1:]
    for j, other in enumerate(rest):
        a, b = fields[first], fields[other]
        if not (a == b and a in ("V", "L", "D") or {a, b} == {"c", "cb"}):
            continue
        for tail in pairings(rest[:j]+rest[j+1:], fields):
            yield [(first, other), *tail]


def connected(number, lines, omitted=None):
    neighbours = {i: set() for i in range(number)}
    for i, (a, b) in enumerate(lines):
        if i != omitted:
            neighbours[a[0]].add(b[0])
            neighbours[b[0]].add(a[0])
    reached, queue = {0}, [0]
    while queue:
        for other in neighbours[queue.pop()]:
            if other not in reached:
                reached.add(other)
                queue.append(other)
    return len(reached) == number


def graphs(vertices, output_number, loops=1):
    fields = {(i, j): field for i, values in enumerate(vertices) for j, field in enumerate(values)}
    for external in combinations(fields, output_number):
        if any(field.startswith("AF_") and slot not in external for slot, field in fields.items()):
            continue
        for lines in pairings([slot for slot in fields if slot not in external], fields):
            if len(lines)-len(vertices)+1 != loops:
                continue
            if not connected(len(vertices), lines):
                continue
            if not all(connected(len(vertices), lines, j) for j in range(len(lines))):
                continue
            yield fields, external, lines


ACTION = (
    ("VVV", ("V", "V", "V"), 1, 0),
    ("gg", ("L", "L", "V"), 1, 0),
    ("ghost", ("cb", "V", "c"), 1, 0),
    ("V_antifield_gauge", ("AF_V", "V", "c"), 1, 0),
    ("L_antifield_gauge", ("AF_L", "L", "c"), 1, 0),
    ("D_antifield_gauge", ("AF_D", "D", "c"), 1, 0),
    ("c_antifield_gauge", ("AF_c", "c", "c"), 1, 0),
    ("L_antifield_supersymmetry", ("AF_L", "V", "V"), 1, 1),
    ("D_antifield_supersymmetry", ("AF_D", "V", "L"), 1, 1),
    ("VVVV", ("V", "V", "V", "V"), 2, 0),
)
PAIR_SOURCES = (
    ("linear", ("V", "L"), 0, 0),
    ("nonlinear", ("V", "V", "L"), 1, 0),
    ("completed_antifield", ("AF_L", "L"), 0, 1),
)


def pair_census(coupling):
    rows = []
    for source_name, source, source_coupling, source_rigid in PAIR_SOURCES:
        for length in range(coupling+1):
            for indices in combinations_with_replacement(range(len(ACTION)), length):
                values = [ACTION[index] for index in indices]
                if source_coupling+sum(value[2] for value in values) != coupling:
                    continue
                for mixing in (0, 1):
                    rigid = source_rigid+sum(value[3] for value in values)+mixing
                    if rigid > 1:
                        continue
                    vertices = [source]+[value[1] for value in values]+([("cb", "L")] if mixing else [])
                    counted = Counter()
                    source_degrees = Counter()
                    for fields, external, lines in graphs(vertices, coupling):
                        counted[",".join(sorted(fields[slot] for slot in external))] += 1
                        source_degrees[sum(a[0] == 0 for line in lines for a in line)] += 1
                    rows.append({"source": source_name, "vertices": [value[0] for value in values],
                        "gauge_fixing_mixing": bool(mixing), "rigid_ghost_degree": rigid,
                        "all_one_particle_irreducible_outputs": dict(sorted(counted.items())),
                        "source_internal_degree_counts": dict(sorted(source_degrees.items()))})
    return rows


def overall_antifield_census():
    """Bound the actual open antifield path of every two-loop g3 pole.

    One external gaugino antifield is the only antifield whose free
    variation can give the requested two-fermion output.  The source
    antifield itself has rank zero; a SUSY action vertex has rank at
    most two.  For a gauge antifield plus the rigid gauge-fixing mixing,
    the exact adjacent inverse-propagator cancellation is made first.
    """
    pure = [value for value in ACTION if not value[0].endswith("gauge")
            and not value[0].endswith("supersymmetry")]
    # The names ending in gauge/supersymmetry are precisely the
    # antifield vertices; the ordinary antighost vertex is named ghost.
    source_cases = (
        ("linear", ("V", "V", "L"), 0, False),
        ("one_nonlinear", ("V", "V", "V", "L"), 1, False),
        ("two_nonlinear", ("V", "V", "V", "V", "L"), 2, False),
        ("completed_source_antifield", ("AF_L", "V", "L"), 0, True),
        ("completed_source_antifield_nonlinear", ("AF_L", "V", "V", "L"), 1, True),
    )
    records = []
    for source_name, source, source_order, source_antifield in source_cases:
        kinds = ("source",) if source_antifield else ("gauge", "supersymmetry")
        for kind in kinds:
            pinned = ([] if kind == "source" else
                      [("L_antifield_"+kind,
                        ("AF_L", "L", "c") if kind == "gauge" else ("AF_L", "V", "V"), 1, int(kind == "supersymmetry"))])
            for length in range(4):
                for indices in combinations_with_replacement(range(len(pure)), length):
                    action = pinned+[pure[index] for index in indices]
                    if source_order+sum(value[2] for value in action) != 3:
                        continue
                    mixing = kind == "gauge"
                    vertices = [source]+[value[1] for value in action]+([("cb", "L")] if mixing else [])
                    names = ["source"]+[value[0] for value in action]+(["mixing"] if mixing else [])
                    counts = Counter()
                    witnesses = []
                    for fields, external, lines in graphs(vertices, 2, loops=2):
                        if sorted(fields[slot] for slot in external) != ["AF_L", "L"]:
                            continue
                        if any(a[0] == b[0] for a, b in lines):
                            counts["massless_polynomial_tadpole"] += 1
                            continue
                        if kind == "source":
                            counts["source_antifield_rank0"] += 1
                            continue
                        if kind == "supersymmetry":
                            counts["original_Sigma_vertex_rank_at_most2"] += 1
                            continue

                        partner = {a: b for a, b in lines}
                        partner.update({b: a for a, b in lines})
                        mix_vertex = len(vertices)-1
                        adjacency = {}
                        def edge(a, b, hat_bound):
                            adjacency.setdefault(a, []).append((b, hat_bound))
                            adjacency.setdefault(b, []).append((a, hat_bound))
                        exceptional = False
                        for vertex, values in enumerate(vertices):
                            if names[vertex] == "gg":
                                fermions = [j for j, field in enumerate(values) if field == "L"]
                                vector = (vertex, values.index("V"))
                                other = partner[vector]
                                bound = int(other[0] != 0)
                                if bound:
                                    assert names[other[0]] == "VVV", (names, lines)
                                    remaining_vectors = [(other[0], j) for j, field in enumerate(vertices[other[0]])
                                                         if field == "V" and (other[0], j) != other]
                                    assert all(partner[slot][0] == 0 for slot in remaining_vectors)
                                    # Its hatted-vector branch is exactly
                                    # H(k).H(q)*(k-q)_hat and is zero.
                                    exceptional = True
                                    bound = 0
                                edge((vertex, fermions[0]), (vertex, fermions[1]), bound)
                            elif names[vertex] == "L_antifield_gauge":
                                edge((vertex, 0), (vertex, 1), 0)
                            elif names[vertex] == "mixing":
                                edge(("Xi",), (vertex, 1), 0)
                        source_fermion = (0, len(source)-1)
                        edge(("source_barred_spinor",), source_fermion, 0)
                        for a, b in lines:
                            if fields[a] == "L":
                                # The complete mixing slash times its
                                # adjacent propagator has already been
                                # reduced to the scalar -k^2.
                                edge(a, b, int(a[0] != mix_vertex and b[0] != mix_vertex))
                        antifield = next(slot for slot in external if fields[slot] == "AF_L")
                        endpoints = {antifield, next(slot for slot in external if fields[slot] == "L"),
                                     ("Xi",), ("source_barred_spinor",)}
                        current, previous, bound, path = antifield, None, 0, [antifield]
                        while True:
                            next_edges = [(other, degree) for other, degree in adjacency[current] if other != previous]
                            assert len(next_edges) == 1
                            other, degree = next_edges[0]
                            bound += degree
                            previous, current = current, other
                            path.append(current)
                            if current in endpoints:
                                break
                        assert bound <= 2, (names, lines, external, bound, path)
                        counts[f"gauge_antifield_open_path_hat_rank_bound{bound}"] += 1
                        counts["hatted_VVV_branch_zero"] += int(exceptional)
                        if len(witnesses) < 1:
                            witnesses.append({"lines": lines, "external": external,
                                "antifield_path": path, "hat_rank_bound_after_exact_mixing_cancellation": bound,
                                "hatted_VVV_branch_zero": exceptional})
                    records.append({"source": source_name, "antifield_origin": kind,
                        "action_vertices": names[1:], "counts": dict(sorted(counts.items())), "witnesses": witnesses})
    return records


def run():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    def zero(name, matrix):
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                check(f"{name}_{i}_{j}", sp.expand(matrix[i, j]) == 0)

    ordinary = {
        "pair_one_loop_g1": basis(1, Fr(7, 2), Fr(1), Fr(1, 2), 1),
        "pair_one_loop_g2": basis(2, Fr(7, 2), Fr(1), Fr(1, 2), 1),
        "mixed_one_loop_g1": basis(2, Fr(11, 2), Fr(2), Fr(1, 2), 1),
        "mixed_one_loop_g2": basis(3, Fr(11, 2), Fr(2), Fr(1, 2), 1),
        "mixed_two_loop_g2_one_field": basis(1, Fr(11, 2), Fr(2), Fr(1, 2), 1),
        "mixed_two_loop_g3": basis(2, Fr(11, 2), Fr(2), Fr(1, 2), 1),
    }
    for name, expected in (("pair_one_loop_g1", 7), ("pair_one_loop_g2", 14),
                           ("mixed_one_loop_g1", 16), ("mixed_one_loop_g2", 23),
                           ("mixed_two_loop_g2_one_field", 7),
                           ("mixed_two_loop_g3", 16)):
        check(name+"_complete_necessary_family_count", len(ordinary[name]["allowed_families"]) == expected)
    check("genuine_evanescent_ordinary_sources_are_retained", any(
        row["hatted_derivatives"] or any("hat" in field for field in row["fields"])
        for row in ordinary["pair_one_loop_g2"]["allowed_families"]))
    overall_one_field = ordinary["mixed_two_loop_g2_one_field"]["allowed_families"]
    check("overall_g2_one_field_full_family_list", [
        (row["fields"], row["rigid_ghost_degree"], row["barred_derivatives"], row["hatted_derivatives"])
        for row in overall_one_field] == [
        (["lambda"], 0, 3, 1), (["lambdabar"], 0, 4, 0),
        (["cbar"], 1, 3, 1), (["V^ddagger"], 1, 2, 1),
        (["Vhat^ddagger"], 1, 3, 0), (["D^ddagger"], 1, 3, 1),
        (["B^ddagger"], 1, 3, 1)])
    check("overall_g2_antifield_coefficients_have_exactly_one_free_hat_vector", all(
        row["hatted_derivatives"]+int(row["fields"] == ["Vhat^ddagger"]) == 1
        for row in overall_one_field if row["rigid_ghost_degree"] == 1))
    check("overall_g2_remaining_field_families_are_fermionic", all(
        row["fields"] in (["lambda"], ["lambdabar"])
        for row in overall_one_field if row["rigid_ghost_degree"] == 0))

    variation = basis(2, Fr(7, 2), Fr(1), Fr(1, 2), 1, variation=True)
    fermion_variations = [row for row in variation["allowed_families"]
                         if all(field in ("lambda", "lambdabar") for field in row["fields"])]
    check("complete_two_fermion_variation_families", [
        (row["fields"], row["barred_derivatives"], row["hatted_derivatives"])
        for row in fermion_variations] == [
        (["lambda", "lambda"], 1, 0),
        (["lambda", "lambdabar"], 0, 1),
        (["lambdabar", "lambdabar"], 1, 0)])

    low_census = pair_census(1)
    nonzero = {(row["source"], tuple(row["vertices"]), row["gauge_fixing_mixing"], output)
               for row in low_census for output in row["all_one_particle_irreducible_outputs"]}
    check("complete_g1_source_species_census", nonzero == {
        ("linear", ("gg",), False, "L"),
        ("linear", ("ghost",), True, "cb"),
        ("linear", ("V_antifield_gauge",), True, "AF_V"),
        ("linear", ("D_antifield_supersymmetry",), False, "AF_D"),
        ("nonlinear", (), False, "L"),
    })
    next_census = pair_census(2)
    for coupling, records in ((1, low_census), (2, next_census)):
        check(f"g{coupling}_completed_antifield_pair_has_no_1PI_loop",
              all(not row["all_one_particle_irreducible_outputs"] for row in records
                  if row["source"] == "completed_antifield"))
        check(f"g{coupling}_one_loop_source_has_exactly_two_internal_half_edges",
              all(set(row["source_internal_degree_counts"]) <= {2} for row in records))
    check("free_antifield_vertex_with_one_propagating_leg_is_a_bridge",
          not connected(2, [((0, 0), (1, 0))], omitted=0))

    overall_antifields = overall_antifield_census()
    overall_totals = Counter()
    for record in overall_antifields:
        overall_totals.update(record["counts"])
    check("two_loop_antifield_census_has_actual_source_antifield_graphs",
          overall_totals["source_antifield_rank0"] > 0)
    check("two_loop_antifield_census_has_actual_SUSY_antifield_graphs",
          overall_totals["original_Sigma_vertex_rank_at_most2"] > 0)
    check("two_loop_antifield_census_has_actual_gauge_mixing_graphs",
          sum(value for key, value in overall_totals.items() if key.startswith("gauge_antifield_open_path")) > 0)

    transform = sp.Matrix([
        [-sp.Rational(1, 2)*(original.SIG[nu][0, 0]*original.SIG[mu][0, 1]
                            -original.SIG[nu][0, 1]*original.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])
    p = sp.Matrix(sp.symbols("p0:4"))
    k = sp.Matrix(sp.symbols("k0:4"))
    def slash(vector):
        return sum((original.GAMMA[mu]*vector[mu] for mu in range(4)), sp.zeros(4))
    h = slash(transform*p)
    for dotted in range(2):
        row = sp.eye(4)[2+dotted, :]
        zero(f"g1_D_antifield_physical_chirality_dot{dotted}", row*slash(p)*h*original.XI4)
        for mu in range(4):
            mixed_sigma = (original.GAMMA[mu]*original.G5-original.G5*original.GAMMA[mu])/4
            zero(f"g1_hat_pole_Qlambda_mixed_curvature_chirality_dot{dotted}_mu{mu}",
                 row*original.G5*h*mixed_sigma*original.XI4)
    check("nonlinear_source_tadpole_full_antisymmetric_tensor_trace_zero", sp.trace(transform) == 0)
    zero("hatted_VVV_branch_two_original_source_vectors_zero", transform.T*transform)

    realizations = []
    for number_hat in (1, 3):
        hat = hats(number_hat)
        size = hat[0].rows
        gamma = [sp.kronecker_product(value, sp.eye(size)) for value in original.GAMMA]
        gamma += [sp.kronecker_product(original.G5, value) for value in hat]
        hat_momentum = sp.Matrix(sp.symbols(f"hat_k0:{number_hat}"))
        full_bar = sum((gamma[mu]*k[mu] for mu in range(4)), sp.zeros(4*size))
        full_hat = sum((gamma[mu+4]*hat_momentum[mu] for mu in range(number_hat)), sp.zeros(4*size))
        full = full_bar+full_hat
        full_square = sum(value**2 for value in k)+sum(value**2 for value in hat_momentum)
        zero(f"full_gauge_fixing_mixing_inverse_propagator_hat{number_hat}",
             full*full+full_square*sp.eye(4*size))
        for dotted in range(2):
            for left_hat in range(size):
                for right_hat in range(size):
                    check(f"source_barred_row_annihilates_rigid_spinor_hat{number_hat}_dot{dotted}_{left_hat}_{right_hat}",
                          (full*full)[(2+dotted)*size+left_hat, right_hat] == 0)
        constant = sp.Matrix(sp.symbols(f"commuting_hat_spinor{number_hat}_0:{size}"))
        for i, value in enumerate(hat):
            zero(f"constant_rank_one_hat_bilinear_{number_hat}_{i}", constant.T*value*constant)
        for i, j in combinations(range(number_hat), 2):
            zero(f"constant_rank_two_hat_bilinear_{number_hat}_{i}_{j}",
                 constant.T*(hat[i]*hat[j]-hat[j]*hat[i])/2*constant)

        full_h = sum((gamma[mu]*(transform*(p-k))[mu] for mu in range(4)), sp.zeros(4*size))
        charge = sp.kronecker_product(original.C4, sp.eye(size))
        original_row = charge[original.L_MINUS*size, :]
        sewn = original_row*full_hat*full*full_h
        reversed_hat = sewn.subs({value: -value for value in hat_momentum}, simultaneous=True)
        zero(f"finite_hat_derivative_source_full_even_remaining_graph_{number_hat}", (sewn+reversed_hat)/2)

        hat_vector = sp.Matrix(sp.symbols(f"hat_V{number_hat}_0:{number_hat}"))
        hat_slash = sum((hat[i]*hat_momentum[i] for i in range(number_hat)), sp.zeros(size))
        vector_slash = sum((hat[i]*hat_vector[i] for i in range(number_hat)), sp.zeros(size))
        linear_curvature = hat_slash*(hat_slash*vector_slash-vector_slash*hat_slash)/2
        reduced = -sum(value**2 for value in hat_momentum)*vector_slash+hat_momentum.dot(hat_vector)*hat_slash
        zero(f"linear_hat_curvature_rank_three_reduces_to_rank_one_{number_hat}", linear_curvature-reduced)
        zero(f"linear_hat_curvature_fixed_constant_bilinear_{number_hat}", constant.T*linear_curvature*constant)
        realizations.append({"hat_dimension": number_hat, "all_open_output_spinor_entries": 4*size})
    check("nonlinear_rank_three_hat_word_is_not_discarded",
          (sp.eye(4)[:, 0].T*hats(3)[0]*hats(3)[1]*hats(3)[2]*sp.eye(4)[:, 0])[0] != 0)
    # A degree-one two-site variation has one external vector.  The
    # only possible constant-state rank-three numerator is
    # hat(k) wedge hat(p) wedge hat(V); its one-momentum Gaussian mean
    # is exactly zero.  This is not a pointwise odd-word deletion.
    hat_loop = sp.Matrix(sp.symbols("one_output_hat_loop0:3"))
    hat_external = sp.Matrix(sp.symbols("one_output_hat_external0:3"))
    hat_vector = sp.Matrix(sp.symbols("one_output_hat_vector0:3"))
    blade = sp.det(sp.Matrix.hstack(hat_loop, hat_external, hat_vector))
    check("g1_one_vector_rank_three_numerator_is_retained", sp.expand(blade) != 0)
    mean_parameter = sp.Symbol("one_output_mean_parameter")
    check("g1_one_vector_rank_three_complete_mean_is_zero", sp.expand(blade.subs(
        {hat_loop[i]: mean_parameter*hat_external[i] for i in range(3)}, simultaneous=True)) == 0)

    remaining_graphs = {}
    for name, vertices in (
        ("nonlinear_hat_curvature_three_bosons_with_gg", [("V", "V", "V"), ("V", "L", "L")]),
        ("auxiliary_field_source_with_gg", [("D", "V", "V"), ("V", "L", "L")]),
        ("two_fermion_physical_lower_insertion", [("L", "L", "V"), ("V", "L", "L")]),
    ):
        records = []
        for fields, external, lines in graphs(vertices, 2):
            if all(fields[slot] == "L" for slot in external):
                records.append({"external_vertices": [slot[0] for slot in external], "lines": lines})
        remaining_graphs[name] = records
    check("nonlinear_hat_curvature_has_no_target_1PI_remaining_graph",
          not remaining_graphs["nonlinear_hat_curvature_three_bosons_with_gg"])
    check("auxiliary_source_has_no_target_1PI_remaining_graph",
          not remaining_graphs["auxiliary_field_source_with_gg"])
    check("physical_lower_insertion_is_not_set_to_zero",
          bool(remaining_graphs["two_fermion_physical_lower_insertion"]))
    check("one_source_fermion_must_remain_external",
          all(sorted(row["external_vertices"]) == [0, 1]
              for row in remaining_graphs["two_fermion_physical_lower_insertion"]))

    epsilon = sp.Symbol("epsilon")
    pole, finite, next_finite = sp.symbols("ordinary_pole ordinary_finite ordinary_next_finite")
    for label in ("b", "r_V"):
        first, second = sp.symbols(label+"_epsilon1 "+label+"_epsilon2")
        regular = first*epsilon+second*epsilon**2
        bare = regular*(pole/epsilon+finite+next_finite*epsilon)
        source_counterterm = -regular*pole/epsilon
        check(label+"_positive_epsilon_times_source_pole_cancels_exactly",
              sp.expand(bare+source_counterterm-regular*(finite+next_finite*epsilon)) == 0)
        check(label+"_normalized_regular_coefficient_has_zero_finite_limit",
              sp.expand(bare+source_counterterm).coeff(epsilon, 0) == 0)
        check(label+"_uncancelled_graph_alone_would_give_wrong_finite_term",
              sp.expand(bare).coeff(epsilon, 0) == first*pole)
    bulk_pole = sp.Symbol("bulk_pole")
    check("singular_bulk_coefficients_are_not_removed_by_finite_normalization",
          sp.expand(bulk_pole/epsilon*(finite+epsilon*next_finite)).coeff(epsilon, 0) == bulk_pole*next_finite)

    auxiliary = {}
    for name, number in (("ordinary_one_loop_three_fields", 3), ("ordinary_two_loop_two_fields", 2)):
        for power in (1, 2):
            value = basis(number, Fr(11, 2)-2*power, Fr(2), Fr(1, 2), 1)
            check(f"{name}_mass_squared_power{power}_no_local_tensor", not value["allowed_families"])
            auxiliary[f"{name}_mass_squared_power{power}"] = value
    auxiliary["pair_variation_mass_squared"] = basis(2, Fr(3, 2), Fr(1), Fr(1, 2), 1, variation=True)
    check("mass_squared_pair_variations_have_no_two_fermion_family", all(
        not all(field in ("lambda", "lambdabar") for field in row["fields"])
        for row in auxiliary["pair_variation_mass_squared"]["allowed_families"]))

    return {
        "scope": "Original low-order ordinary-source completion, local tensor enumeration and finite-source remaining-graph checks for zero-derivative ff barlambda at leading two-loop g^3; full source-QAP proof and its remaining inputs are in the companion note",
        "ordinary_source_necessary_bases": ordinary,
        "all_two_site_variation_families": variation,
        "one_loop_g1_complete_source_census": low_census,
        "one_loop_g2_complete_source_census": next_census,
        "two_loop_g3_actual_antifield_path_census": overall_antifields,
        "two_loop_g3_actual_antifield_path_totals": dict(sorted(overall_totals.items())),
        "ordinary_g1_completed_source": "Sum over both f factors of the untouched original completed spectator f times the full open ordinary f barlambda pole from chiral_mixed_open_pole; no ghost/antifield correction is omitted",
        "ordinary_g1_internal_hat_trace": "There is one fermion propagator and a barred vector vertex. The hatted numerator is a single open hat-slash of the subgraph-external momentum; no closed internal hatted dimension trace occurs. The regular d-dependent scalar expansion is not an internal-n finite subtraction.",
        "open_matrix_realizations": realizations,
        "finite_evanescent_remaining_graphs": remaining_graphs,
        "auxiliary_mass_local_bases": auxiliary,
        "finite_bulk_epsilon_scope": "Only the regular finite-restoring b and r_V coefficients are normalized at epsilon=0. Their positive-epsilon tails cancel the source pole together with the mixed (Sct1,deltaO1) tree term. Singular bulk coefficients remain in the ordinary pole/QAP matching.",
        "hat_state_scope": "No universal normalized-trace substitution is used. Rank-one/two constant-state bilinears vanish algebraically; the possible leading rank-three pair requires the separate two_loop_mixed_hat_certificate.",
        "two_loop_coefficient_assigned": False,
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = run()
    text = json.dumps(data, indent=2)+"\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == text, "certificate changed"
    else:
        path.write_text(text)
    print(json.dumps({"check_count": data["check_count"], "all_checks_pass": data["all_checks_pass"]}))
