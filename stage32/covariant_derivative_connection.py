#!/usr/bin/env python3
"""Original first covariant-derivative connection into two open gauginos.

The original source/action bubble, both source fermion endpoints, both
ordered outputs, and every continued momentum component are retained.
Only conventions and Clifford test representations are imported.  The
Wick enumeration, graph census and scalar integral checks are local.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage25"))
sys.path.insert(0, str(ROOT / "stage28"))
import conventions as CV
from chiral_open_selfenergy import hats


def permutation_sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


def wick_by_removal(internal_source, internal_action, external):
    """Contract one original pair, then order the two residual fields."""
    initial = [0, 1, 3, 5]
    first, second = initial.index(internal_source), initial.index(internal_action)
    sign = (-1) ** (second - first - 1)
    residual = [slot for slot in initial if slot not in (internal_source, internal_action)]
    return sign * permutation_sign([residual.index(slot) for slot in external])


def literal_attachments():
    # Source slots (0,1,2) are (Lambda,Lambda,V), with their original
    # fermion order. Action slots (3,4,5) are (Lambda,V,Lambda).
    records = []
    for placement, internal_source, internal_action_choice, output_swap in product(
            ("left", "right"), (0, 1), (0, 1), (0, 1)):
        internal_action = (3, 5)[internal_action_choice]
        action_external = (5, 3)[internal_action_choice]
        source_external = 1 - internal_source
        external = ([action_external, source_external] if not output_swap
                    else [source_external, action_external])
        fermions = [internal_source, internal_action] + external
        wick = permutation_sign(fermions)
        assert wick == wick_by_removal(internal_source, internal_action, external)
        action_output, source_output = ("C", "D") if not output_swap else ("D", "C")
        action_momentum_sign = 1 if not output_swap else -1

        contracted_connection_fermion = internal_source == (0 if placement == "left" else 1)
        if placement == "left":
            source_colour = ["A", "x", "y" if contracted_connection_fermion else source_output]
            internal_colour = "y" if internal_source == 0 else "B"
            delta = ["B", source_output] if internal_source == 0 else None
        else:
            source_colour = ["B", "x", "y" if contracted_connection_fermion else source_output]
            internal_colour = "A" if internal_source == 0 else "y"
            delta = ["A", source_output] if internal_source == 1 else None
        action_colour = ([internal_colour, "x", action_output] if not internal_action_choice
                         else [action_output, "x", internal_colour])
        # F_y x C = -F_C x y in the Casimir term. For the other endpoint
        # the displayed original tensor F_B x C or F_A x C is retained.
        colour_orientation = (-1 if contracted_connection_fermion else 1)
        if internal_action_choice:
            colour_orientation *= -1
        coefficient_of_i = sp.Rational(-wick * colour_orientation * action_momentum_sign, 2)
        wanted = sp.Rational(1 if placement == "left" else -1, 2)
        assert coefficient_of_i == wanted
        records.append({
            "derivative_placement": placement,
            "internal_source_fermion_slot": internal_source,
            "internal_action_fermion_slot": internal_action,
            "vector_edge": [2, 4],
            "fermion_edge": [internal_source, internal_action],
            "external_slots_in_CD_order": external,
            "fermion_permutation": fermions,
            "wick_sign": wick,
            "independent_pair_removal_sign": wick,
            "literal_source_colour": source_colour,
            "literal_action_colour": action_colour,
            "external_source_colour_delta": delta,
            "original_action_majorana_factor": "1/2",
            "action_expansion_factor": "1",
            "vector_propagator_sign": 1,
            "fermion_propagator_phase": "-i",
            "action_output": action_output,
            "source_output": source_output,
            "action_output_momentum_in_units_of_p": action_momentum_sign,
            "colour_orientation_to_displayed_tensor": colour_orientation,
            "coefficient_of_i_before_bubble_first_moment": str(coefficient_of_i),
        })
    assert len(records) == 16
    for placement, internal_source, output_swap in product(("left", "right"), (0, 1), (0, 1)):
        chosen = [row for row in records
                  if row["derivative_placement"] == placement
                  and row["internal_source_fermion_slot"] == internal_source
                  and row["action_output"] == ("D" if output_swap else "C")]
        assert len(chosen) == 2
        assert sum(sp.Rational(row["coefficient_of_i_before_bubble_first_moment"])
                   for row in chosen) == (1 if placement == "left" else -1)
    return records


DUAL = {"L": "L", "V": "V", "M": "M", "D": "D", "P": "Pb", "Pb": "P",
        "F": "Fb", "Fb": "F", "c": "cb", "cb": "c"}
ACTION = {
    "gaugino_vector": ("L", "V", "L"),
    "three_vector": ("V", "V", "V"),
    "ghost_vector": ("cb", "V", "c"),
    "matter_vector": ("M", "V", "M"),
    "scalar_vector": ("Pb", "V", "P"),
    "holomorphic_gauge_yukawa": ("M", "L", "Pb"),
    "antiholomorphic_gauge_yukawa": ("M", "L", "P"),
    "D_scalar": ("Pb", "D", "P"),
    "holomorphic_superpotential_yukawa": ("P", "M", "M"),
    "antiholomorphic_superpotential_yukawa": ("Pb", "M", "M"),
    "holomorphic_superpotential_auxiliary": ("F", "P", "P"),
    "antiholomorphic_superpotential_auxiliary": ("Fb", "Pb", "Pb"),
}


def pairings(slots, fields):
    if not slots:
        yield ()
        return
    first = slots[0]
    for j in range(1, len(slots)):
        last = slots[j]
        if DUAL[fields[first]] != fields[last]:
            continue
        for tail in pairings(slots[1:j] + slots[j + 1:], fields):
            yield ((first, last),) + tail


def connected(vertices, edges, omitted=None):
    reached = {0}
    while True:
        enlarged = set(reached)
        for index, (first, last) in enumerate(edges):
            if index != omitted and (first in reached or last in reached):
                enlarged.update((first, last))
        if enlarged == reached:
            return reached == set(vertices)
        reached = enlarged


def original_census():
    records = {}
    for name, action in ACTION.items():
        fields = dict(enumerate(("L", "L", "V") + action))
        rows = []
        for external in permutations(range(6), 2):
            if tuple(fields[i] for i in external) != ("L", "L"):
                continue
            internal = tuple(i for i in range(6) if i not in external)
            for lines in pairings(internal, fields):
                vertex_edges = [(int(a >= 3), int(b >= 3)) for a, b in lines]
                if not connected(range(2), vertex_edges):
                    continue
                if not all(connected(range(2), vertex_edges, j) for j in range(len(lines))):
                    continue
                assert len(lines) - 2 + 1 == 1
                rows.append({"external_slots_in_order": list(external),
                             "internal_edges": [list(edge) for edge in lines]})
        records[name] = rows
    assert {name: len(rows) for name, rows in records.items() if rows} == {"gaugino_vector": 8}
    actual = {(tuple(row["external_slots_in_order"]), tuple(map(tuple, row["internal_edges"])))
              for row in records["gaugino_vector"]}
    literal = {(tuple(row["external_slots_in_CD_order"]),
                tuple(sorted((tuple(row["vector_edge"]), tuple(row["fermion_edge"])))))
               for row in literal_attachments() if row["derivative_placement"] == "left"}
    assert actual == literal
    return {"all_original_cubic_species": records,
            "one_loop_g_squared_two_gaugino_connection_topologies": 1,
            "labelled_contractions_per_derivative_placement": 8,
            "proper_ultraviolet_subgraphs": [], "proper_forests": [[]],
            "external_antifields_absent": True,
            "source_total_momentum": "0"}


def open_spinor_replay(attachments):
    reports = []
    for count, state_number in product((1, 3), (0, 1)):
        hat = hats(count)
        hat_size = hat[0].rows
        identity = sp.eye(hat_size)
        charge = sp.kronecker_product(CV.C4, identity)
        inverse = charge.inv()
        gamma = [sp.kronecker_product(g, identity) for g in CV.GAMMA]
        gamma += [sp.kronecker_product(CV.G5, g) for g in hat]
        state = (identity[:, 0] if state_number == 0 else
                 sp.Matrix([sp.Rational(3, 5), sp.Rational(4, 5)] + [0] * (hat_size - 2)))
        rows = [sp.kronecker_product(sp.eye(4)[2 + dot, :], state.T) for dot in range(2)]
        size = charge.rows
        assert all(charge * g == (charge * g).T for g in gamma)
        # exp(S) gives covariance -K^{-1}.  The Feynman-gauge vector
        # kernel is -p^2 delta; its covariance is consequently positive.
        p2 = sp.Symbol("p_squared", nonzero=True)
        assert sp.simplify((-p2) * (1 / p2)) == -1
        assert all((-sp.I * g * inverse) * (sp.I * charge * g) == -sp.eye(size)
                   for g in gamma)
        checks = 0
        hatted_nonzero = 0
        for source_first, source_second, derivative_dot, numerator_direction in product(
                range(2), range(2), range(2), range(len(gamma))):
            source_rows = [rows[source_first], rows[source_second]]
            gamma_derivative = sum((CV.SIG[mu][0, derivative_dot] * gamma[mu]
                                    for mu in range(4)), sp.zeros(size))
            vertex = charge * gamma_derivative / 2
            propagator = -sp.I * gamma[numerator_direction] * inverse
            for record in attachments:
                internal = record["internal_source_fermion_slot"]
                action = vertex if record["internal_action_fermion_slot"] == 3 else vertex.T
                chain = source_rows[internal] * propagator * action
                untouched = source_rows[1 - internal]
                literal = chain.T * untouched
                target_chain = source_rows[internal] * gamma[numerator_direction] * gamma_derivative
                target = target_chain.T * untouched
                if record["action_output"] == "D":
                    literal, target = literal.T, target.T
                literal *= (record["wick_sign"] * record["colour_orientation_to_displayed_tensor"]
                            * record["action_output_momentum_in_units_of_p"])
                target *= sp.I * sp.Rational(record["coefficient_of_i_before_bubble_first_moment"])
                assert literal == target
                checks += 1
                if numerator_direction >= 4 and literal != sp.zeros(size):
                    hatted_nonzero += 1
        assert hatted_nonzero
        reports.append({"hatted_directions": count, "source_hat_state": state_number,
                        "open_output_spinor_dimension": size, "literal_attachment_matrix_checks": checks,
                        "nonzero_hatted_momentum_attachment_matrices": hatted_nonzero,
                        "output_spinors_closed": False})
    return reports


def scalar_integral():
    epsilon, logarithm = sp.symbols("epsilon log_p2_over_mu2")
    first_moment = (sp.gamma(epsilon) * sp.gamma(2 - epsilon) * sp.gamma(1 - epsilon)
                    / sp.gamma(3 - 2 * epsilon))
    half_bubble = sp.gamma(epsilon) * sp.gamma(1 - epsilon) ** 2 / (2 * sp.gamma(2 - 2 * epsilon))
    assert sp.simplify(sp.expand_func(first_moment / half_bubble)) == 1
    # After Gamma recurrence, the rational factor is 1/[2e(1-2e)].
    # Euler's constant cancels the one-loop measure. Nonrational Gamma
    # terms begin at epsilon^2 and cannot change the pole or finite term.
    rational = 1 / (2 * epsilon * (1 - 2 * epsilon))
    gamma_log = -sp.zeta(2) * epsilon ** 2 / 2 - 7 * sp.zeta(3) * epsilon ** 3 / 3
    expanded = sp.series(rational * sp.exp(gamma_log - epsilon * logarithm), epsilon, 0, 1).removeO()
    assert sp.expand(expanded - (1 / (2 * epsilon) + 1 - logarithm / 2)) == 0
    return {"original_integrand": "k_N/[k^2 (k-p)^2]",
            "exact_coefficient_of_p_N_times_16pi2":
                "exp(EulerGamma*epsilon)*(mu^2/p^2)^epsilon*Gamma(epsilon)*Gamma(1-epsilon)^2/[2*Gamma(2-2epsilon)]",
            "Feynman_parameter_beta_form_without_scale": str(first_moment),
            "pole_residue": "1/2", "finite_coefficient": "1-log(p^2/mu^2)/2",
            "strict_counterterm_coefficient": "-1/(2*epsilon)",
            "original_vector_integral_common_absolute_convergence_strip": "1/2 < Re(epsilon) < 1",
            "source_graph_proper_subtractions": [],
            "hatted_external_momentum_retained": True}


def source_expansion(word):
    """Normal order each finite ordered D word by the original Leibniz rule.

    A factor is (field, defining vector index or None, ordinary derivative
    indices). Vector factors retain their adjoint-matrix order. This is
    a tree identity, not an inference about renormalized amplitudes.
    """
    terms = [(('Lambda', None, ()),)]
    for index in reversed(word):
        new = []
        for term in terms:
            new.append((('V', index, ()),) + term)
            for position, (field, vector_index, derivatives) in enumerate(term):
                differentiated = (field, vector_index, (index,) + derivatives)
                new.append(term[:position] + (differentiated,) + term[position + 1:])
        terms = new
    return terms


def source_identities():
    expansions = [source_expansion(tuple(range(order))) for order in range(5)]
    assert [len(terms) for terms in expansions] == [1, 2, 5, 15, 52]
    for order, terms in enumerate(expansions):
        for term in terms:
            represented = [index for field, index, _ in term if field == 'V']
            represented += [index for _, _, derivatives in term for index in derivatives]
            assert sorted(represented) == list(range(order))
        assert sum(sum(field == 'V' for field, _, _ in term) == 1 for term in terms) == 2 ** order - 1
    # The colour check does not identify or contract any output spinors.
    # F_{Axy}=-F_{yxA} alone cancels the two connection source vertices
    # after their invariant adjoint source contraction.
    independent_colour_symbols = sp.symbols('F012 F013 F023 F123')
    colour = {key: value for key, value in zip(combinations(range(4), 3), independent_colour_symbols)}
    def original_f(a, x, y):
        return 0 if len({a, x, y}) < 3 else permutation_sign([a, x, y]) * colour[tuple(sorted((a, x, y)))]
    source_checks = 0
    for x, first, second in product(range(4), repeat=3):
        assert sp.expand(original_f(second, x, first) + original_f(first, x, second)) == 0
        source_checks += 1
    # Verify the source-fermion exchange relation of the final four
    # colour tensors before evaluating their spinor words.
    colour_checks = 0
    for C, D in product(range(4), repeat=2):
        first = sum(original_f(a, x, D) * original_f(a, x, C) for a, x in product(range(4), repeat=2))
        second = sum(original_f(C, x, y) * original_f(D, x, y) for x, y in product(range(4), repeat=2))
        assert sp.expand(first - second) == 0
        colour_checks += 1
    return {"finite_ordered_word_term_counts_0_through_4": [len(terms) for terms in expansions],
            "second_order_full_original_expansion": expansions[2],
            "one_connection_word_term_count": "2^order-1 before grouping prefix Leibniz derivatives",
            "arbitrary_antisymmetric_colour_source_checks": source_checks,
            "independent_colour_kernel_checks": colour_checks,
            "singlet_cancellation_is_only_a_check": True,
            "tree_Leibniz_identity_not_used_to_infer_missing_loop_kernels": True}


def certificate():
    attachments = literal_attachments()
    census = original_census()
    print("PASS original 16 connection attachments and complete cubic species census", flush=True)
    replay = open_spinor_replay(attachments)
    print("PASS all open-spinor entries, including hatted momentum and both source states", flush=True)
    return {"schema": "stage32-original-covariant-derivative-connection-v1",
            "all_checks_passed": True,
            "original_source_convention": "D_R Lambda^A = partial_R Lambda^A + g sum_xy F_Axy V_R^x Lambda^y",
            "original_action_convention": "+g/2 sum_UxC F_UxC Lambda^U C_d gamma_R V_R^x Lambda^C in exp(S/hbar)",
            "literal_attachments": attachments, "original_census": census,
            "open_spinor_replays": replay, "scalar_integral": scalar_integral(),
            "source_expansion_checks": source_identities(),
            "direct_left_colour_and_row_terms": [
                "+i delta_BD sum_xy F_Axy F_Cxy (e_barlambda_a^T slash(p) gamma_R)_c (e_barlambda_b^T)_d",
                "+i sum_x F_AxD F_BxC (e_barlambda_b^T slash(p) gamma_R)_c (e_barlambda_a^T)_d"],
            "direct_right_colour_and_row_terms": [
                "-i sum_x F_BxD F_AxC (e_barlambda_a^T slash(p) gamma_R)_c (e_barlambda_b^T)_d",
                "-i delta_AD sum_xy F_Bxy F_Cxy (e_barlambda_b^T slash(p) gamma_R)_c (e_barlambda_a^T)_d"],
            "output_antisymmetrization": "subtract C,c,p <-> D,d,-p; the odd first moment makes all four fixed-p terms have the displayed common sign",
            "common_factor_for_direct_terms": "g^2 sigma^R_{+ dot_r} exp(EulerGamma*epsilon)*(mu^2/p^2)^epsilon Gamma(epsilon)Gamma(1-epsilon)^2/[32*pi^2 Gamma(2-2epsilon)]",
            "scope": "Complete one-loop g^2 connection-source contribution for one covariant derivative, zero total source momentum and two open Majorana outputs, using the original massless Feynman-gauge action. The ordinary derivative triangle, other output blocks, higher-loop connection diagrams, and physical Q1-Q3 assembly remain separate."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    data = certificate()
    encoded = json.dumps(data, indent=2, sort_keys=True) + '\n'
    path = Path(__file__).with_suffix('.json')
    if args.check:
        assert path.read_text() == encoded, 'Covariant connection certificate changed'
    else:
        path.write_text(encoded)
    print(json.dumps({"all_checks_passed": True, "original_labelled_attachments": 16,
                      "open_matrix_checks": sum(row['literal_attachment_matrix_checks'] for row in data['open_spinor_replays']),
                      "proper_ultraviolet_subgraphs": 0,
                      "bubble_pole_residue": "1/2", "bubble_finite": "1-log(p^2/mu^2)/2"}), flush=True)


if __name__ == '__main__':
    main()
