#!/usr/bin/env python3
"""Full open one-loop g^2 barred-gaugino-pair source pole.

The original action, source order, Feynman gauge, and exp(S/hbar)
convention are inherited from Stage 25.  Both output hatted spinor
indices remain open.  The physical-output check is deliberately separate
from the complete tensor calculation.  No full Q_2 or Q_3 is asserted.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV
from chiral_open_selfenergy import hats
from chiral_mixed_source_matching import ACTION, graphs
from recovery_clifford import expand_word, gamma_right


def sparse(matrix):
    return {
        "shape": list(matrix.shape),
        "unlisted_entries": "0",
        "entries": [[i, j, str(sp.expand(matrix[i, j]))]
                    for i, j in product(range(matrix.rows), range(matrix.cols))
                    if sp.expand(matrix[i, j]) != 0],
    }


def permutation_sign(values):
    return (-1) ** sum(values[i] > values[j]
                      for i in range(len(values))
                      for j in range(i + 1, len(values)))


def literal_attachments():
    """Sixteen labelled Wick contractions, independently of the old ring.

    Global slots: source (0,1); action vertices (2,3,4), (5,6,7).
    Each action vertex is (Lambda,V,Lambda).  There are 2 source-to-
    vertex assignments, 2 choices of internal fermion per vertex,
    and 2 assignments of ordered external colours C,D.
    """
    records = []
    for source_swap, internal_first, internal_second, output_swap in product((0, 1), repeat=4):
        internal = [2 if internal_first == 0 else 4,
                    5 if internal_second == 0 else 7]
        external = [4 if internal_first == 0 else 2,
                    7 if internal_second == 0 else 5]
        source_for_vertex = [source_swap, 1 - source_swap]
        output_for_vertex = [output_swap, 1 - output_swap]
        paired = [(source_for_vertex[0], internal[0]),
                  (source_for_vertex[1], internal[1])]
        paired.sort()
        ordered_external = [external[output_for_vertex.index(i)] for i in (0, 1)]
        fermion_order = [x for edge in paired for x in edge] + ordered_external
        wick = permutation_sign(fermion_order)
        names = {0: "A", 1: "B", 3: "x", 6: "x"}
        for vertex in (0, 1):
            names[internal[vertex]] = "AB"[source_for_vertex[vertex]]
            names[external[vertex]] = "CD"[output_for_vertex[vertex]]
        triples = [(names[2], "x", names[4]), (names[5], "x", names[7])]
        colour_sign = sp.prod(permutation_sign(list(t)) for t in triples)
        colour = tuple(sorted(tuple(sorted(t)) for t in triples))
        direct = colour == (("A", "C", "x"), ("B", "D", "x"))
        assert direct or colour == (("A", "D", "x"), ("B", "C", "x"))
        # Two original 1/2 Majorana vertices and the ordinary 1/2!
        # action expansion.  The source momenta k,-k cancel (-i)^2.
        coefficient = sp.Rational(wick * colour_sign, 8)
        records.append({
            "source_to_vertex": source_for_vertex,
            "internal_slots": internal,
            "external_slots_in_CD_order": ordered_external,
            "fermion_permutation": fermion_order,
            "wick_sign": wick,
            "literal_action_colour_triples": triples,
            "colour_sign": int(colour_sign),
            "channel": "direct" if direct else "crossed",
            "coefficient_before_angular_integral": str(coefficient),
        })
    return records


def independent_physical_replay(check):
    """Only the physical pole is compared with the frozen original engine."""
    import exact_fp_engine as E
    from derivative_taylor_replay import TaylorEngine

    gg, _ = E.EX.exact_vertices()
    records = []
    direct_colour = ((("A", "C", "x0"), ("B", "D", "x0")), ())
    crossed_colour = ((("A", "D", "x0"), ("B", "C", "x0")), ())
    for first, second in product(range(2), repeat=2):
        engine = TaylorEngine(2, 0)
        ring = E.EX.ExactRing(E.EX.Model, engine)
        result = ring.run(E.EX.exact_operator(2 + first, 2 + second), [gg, gg],
                          [("L", 0, "C"), ("L", 1, "D")], order=2)
        check(f"frozen_original_colour_channels_{first}_{second}",
              set(result) == {direct_colour, crossed_colour})
        expected = sp.zeros(4)
        for a, b in product(range(2), repeat=2):
            expected[2+a, 2+b] = 2 * CV.EPS_DOWN[first, second] * CV.EPS_DOWN[a, b]
        for channel, colour, target in (("direct", direct_colour, expected),
                                        ("crossed", crossed_colour, -expected.T)):
            actual = sp.zeros(4)
            for powers, dimensional in result[colour].items():
                check(f"frozen_zero_external_momentum_degree_{first}_{second}_{channel}",
                      not any(powers))
                tensor = dimensional.get(0)
                if tensor is not None:
                    for a, b in product(range(4), repeat=2):
                        actual[a, b] += E.expression(tensor[a, b])
            check(f"frozen_all_physical_entries_{first}_{second}_{channel}", actual == target)
            records.append({"source_dots": [first, second], "colour_channel": channel,
                            "complete_physical_pole": sparse(actual)})
    return records


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    attachments = literal_attachments()
    for channel, wanted in (("direct", 1), ("crossed", -1)):
        selected = [r for r in attachments if r["channel"] == channel]
        check(f"eight_labelled_original_{channel}_attachments", len(selected) == 8)
        check(f"literal_Wick_and_colour_{channel}_sum",
              sum(sp.Rational(r["coefficient_before_angular_integral"])
                  for r in selected) == wanted)
        check(f"every_{channel}_attachment_has_correct_sign",
              all(sp.Rational(r["coefficient_before_angular_integral"]) == sp.Rational(wanted, 8)
                  for r in selected))

    # Full original species census, with no unphysical species deleted.
    census = []
    for number in (1, 2):
        for indices in combinations_with_replacement(range(len(ACTION)), number):
            vertices = [ACTION[index] for index in indices]
            if sum(v[2] for v in vertices) != 2 or sum(v[3] for v in vertices) != 0:
                continue
            count = 0
            for fields, external, lines in graphs([("L", "L")] + [v[1] for v in vertices], 2):
                if tuple(sorted(fields[slot] for slot in external)) == ("L", "L"):
                    count += 1
                    check(f"source_is_fully_internal_{tuple(indices)}_{count}",
                          all(slot[0] != 0 for slot in external))
            census.append({"vertices": [v[0] for v in vertices],
                           "unlabelled_external_two_gaugino_graphs": count})
    check("complete_original_two_gaugino_census",
          [(r["vertices"], r["unlabelled_external_two_gaugino_graphs"])
           for r in census if r["unlabelled_external_two_gaugino_graphs"]] == [(["gg", "gg"], 8)])
    # In a general renormalizable N=1 matter extension the gauge Yukawa
    # vertices have one gaugino, while superpotential vertices have none.
    # The source-exchange triangle needs four action-vertex gaugino slots.
    matter_valences = {"gg": 2, "gaugino_matter_Yukawa": 1,
                       "conjugate_gaugino_matter_Yukawa": 1,
                       "superpotential_Yukawa": 0, "conjugate_superpotential_Yukawa": 0}
    check("no_additional_matter_triangle_for_this_output_block",
          [tuple(v) for v in combinations_with_replacement(matter_valences, 2)
           if sum(matter_valences[x] for x in v) == 4] == [("gg", "gg")])

    epsilon, hat_dimension = sp.symbols("epsilon d_minus_four")
    dimension = 4 - 2*epsilon
    # Massive infrared rearrangement, justified for this primitive,
    # logarithmically divergent triangle only.
    radial = (dimension/4) * sp.gamma(epsilon)
    check("full_d_tensor_radial_coefficient",
          sp.simplify(radial/dimension - sp.gamma(epsilon)/4) == 0)
    check("one_loop_tensor_pole_exact_one_quarter",
          sp.limit(epsilon * radial/dimension, epsilon, 0) == sp.Rational(1, 4))
    check("explicit_hat_dimension_term_is_finite",
          sp.expand((hat_dimension/(4*epsilon)).subs(hat_dimension, -2*epsilon)) == -sp.Rational(1, 2))
    check("formal_open_two_gamma_decomposition",
          expand_word(("m", "n")) == {((("m", "n"),), ()): Fraction(-1),
                                       ((), ("m", "n")): Fraction(1)})
    # Sewing one further gamma on each side of the source rank-two term
    # produces the rank-three state tensor with coefficient +1 per word.
    sewn = gamma_right({((), ("m", "n")): Fraction(1)}, "r")
    check("rank_three_source_cograph_word_is_retained",
          sewn[((), ("m", "n", "r"))] == 1)
    check("other_sewn_terms_have_only_vanishing_state_rank_one",
          all(len(word) in (1, 3) for _, word in sewn))

    matrix_records = []
    physical_records = []
    for number_hat in (1, 3):
        hat = hats(number_hat)
        size = hat[0].rows
        gamma = [sp.kronecker_product(g, sp.eye(size)) for g in CV.GAMMA]
        gamma += [sp.kronecker_product(CV.G5, g) for g in hat]
        charge = sp.kronecker_product(CV.C4, sp.eye(size))
        inverse = charge.inv()
        for index, g in enumerate(gamma):
            check(f"literal_Majorana_vertex_symmetry_{number_hat}_{index}", charge*g == (charge*g).T)
            check(f"literal_charge_reversal_{number_hat}_{index}",
                  charge*g*inverse == -g.T)
        states = [sp.eye(size)[:, 0],
                  sp.Matrix([sp.Rational(3, 5), sp.Rational(4, 5)] + [0]*(size-2))]
        for state_number, state in enumerate(states):
            check(f"state_normalization_{number_hat}_{state_number}", (state.T*state)[0] == 1)
            for first, second in product(range(2), repeat=2):
                source_first = sp.kronecker_product(sp.eye(4)[2+first, :], state.T)
                source_second = sp.kronecker_product(sp.eye(4)[2+second, :], state.T)
                full = sp.zeros(4*size)
                bar = sp.zeros(4*size)
                mixed = sp.zeros(4*size)
                two_hat = sp.zeros(4*size)
                for vector, momentum in product(range(4+number_hat), repeat=2):
                    a = source_first*gamma[momentum]*gamma[vector]
                    b = source_second*gamma[momentum]*gamma[vector]
                    term = a.T*b
                    full += term
                    if vector < 4 and momentum < 4:
                        bar += term
                    elif (vector < 4) != (momentum < 4):
                        mixed += term
                    else:
                        two_hat += term
                scalar = source_first.T*source_second
                blade = sp.zeros(4*size)
                for m, n in product(range(number_hat), repeat=2):
                    word = (hat[m]*hat[n]-hat[n]*hat[m])/2
                    matrix = sp.kronecker_product(sp.eye(4), word)
                    blade += (source_first*matrix).T*(source_second*matrix)
                check(f"full_open_hat_split_{number_hat}_{state_number}_{first}_{second}",
                      full == bar+mixed+number_hat*scalar+blade)
                check(f"full_open_two_hat_blade_{number_hat}_{state_number}_{first}_{second}",
                      two_hat == number_hat*scalar+blade)

                # Independent closed spinor-index formula, with the output
                # hatted indices u,v open.  Dotted/undotted blocks retain
                # all four physical components and their zeros.
                one_hat_rows = sum(((state.T*g).T*(state.T*g) for g in hat), sp.zeros(size))
                two_hat_rows = sp.zeros(size)
                for m, n in product(range(number_hat), repeat=2):
                    row = state.T*(hat[m]*hat[n]-hat[n]*hat[m])/2
                    two_hat_rows += row.T*row
                expected = sp.zeros(4*size)
                for a, b in product(range(2), repeat=2):
                    physical_coefficient = CV.EPS_DOWN[first, second]*CV.EPS_DOWN[a, b]
                    for u, v in product(range(size), repeat=2):
                        expected[a*size+u, b*size+v] = physical_coefficient*one_hat_rows[u, v]
                        expected[(2+a)*size+u, (2+b)*size+v] = (
                            2*physical_coefficient*state[u]*state[v]
                            + int(a == first)*int(b == second)*two_hat_rows[u, v]/4)
                pole = (bar+mixed+blade)/4
                check(f"all_open_spinor_pole_formula_{number_hat}_{state_number}_{first}_{second}",
                      pole == expected)
                if first == 0 and second == 1:
                    check(f"open_rank_one_counterterm_nonzero_{number_hat}_{state_number}", mixed != sp.zeros(4*size))
                    if number_hat == 3:
                        check(f"open_rank_two_counterterm_nonzero_{state_number}", blade != sp.zeros(4*size))
                        check(f"premature_physical_endpoint_replacement_loses_source_pole_{state_number}",
                              pole != bar/4)

                # Pull back only here to the physical external states;
                # this tests the already-computed kernel, not a subgraph
                # prescription.  Open pole above remains the deliverable.
                physical = sp.zeros(4)
                for a, b in product(range(4), repeat=2):
                    physical[a, b] = (state.T * pole[a*size:(a+1)*size, b*size:(b+1)*size] * state)[0]
                expected_physical = sp.zeros(4)
                for a, b in product(range(2), repeat=2):
                    expected_physical[2+a, 2+b] = 2*CV.EPS_DOWN[first, second]*CV.EPS_DOWN[a, b]
                check(f"all_physical_endpoint_checks_{number_hat}_{state_number}_{first}_{second}",
                      physical == expected_physical)
                matrix_records.append({"hat_realization": number_hat, "state_number": state_number,
                                       "source_dots": [first, second],
                                       "strict_MS_pole_direct_colour": sparse(pole),
                                       "retained_rank_one_open_part": sparse(mixed/4),
                                       "retained_rank_two_open_part": sparse(blade/4)})
                physical_records.append({"hat_realization": number_hat, "state_number": state_number,
                                         "source_dots": [first, second], "pole": sparse(physical)})

    frozen_replay = independent_physical_replay(check)
    return {
        "schema": "stage29-ordinary-barlambda-pair-open-source-pole-v1",
        "theory": "Pure N=1 SYM in the original BMHV continuation, Feynman gauge; the same two-gaugino block in general renormalizable N=1 gauge theories",
        "source": "ordered barlambda_dot_a^A barlambda_dot_b^B, with no derivative insertions",
        "outputs": "two original full Majorana fields; both output hatted spinor indices remain open",
        "loop_and_coupling_degree": "one loop, g^2",
        "coefficient_unit": "g^2/(16*pi^2*epsilon)",
        "direct_colour": "sum_x F_A_C_x F_B_D_x",
        "crossed_colour": "sum_x F_A_D_x F_B_C_x; coefficient is minus the direct kernel with the two output spinor slots transposed",
        "unreduced_direct_tensor": "(1/4)*sum_MN (e_dot_a^T gamma_N gamma_M)_c (e_dot_b^T gamma_N gamma_M)_d",
        "strict_MS_rule": "Expand the open hatted words into the regular antisymmetric Clifford basis; the explicit (d-4)*identity term is -2*epsilon*identity and contributes no pole. Retain all open rank-one and rank-two cross-chain tensors.",
        "physical_dotted_output_coefficient": "2*epsilon_dot_a_dot_b*epsilon_dot_c_dot_d*(F_A_C_x*F_B_D_x+F_A_D_x*F_B_C_x)",
        "physical_other_chiralities": "zero only after the complete external endpoint pairing; the open undotted-undotted block is nonzero",
        "MS_counterterm": "negative of the displayed complete open pole, with both ordered colour structures",
        "rank_two_cograph_sewing": "sum_mnr (s0^T C_hat Gamma^[mn] Gamma^r s0)^2 = sum_mnr (s0^T C_hat Gamma^[mnr] s0)^2; direct source-pole coefficient 1/4, counterterm coefficient -1/4. This is sewing algebra, not a computed full cograph amplitude.",
        "literal_original_attachments": attachments,
        "complete_original_census": census,
        "open_matrix_checks": matrix_records,
        "physical_endpoint_checks": physical_records,
        "independent_frozen_original_replay": frozen_replay,
        "not_claimed": ["complete one-loop source mixing into all field species",
                        "arbitrary covariant derivative source words",
                        "rigid-degree-one source poles",
                        "complete two-loop rank-three cancellation",
                        "full Q_2, full Q_3, or all Q_n"],
        "all_checks_pass": all(checks.values()),
        "check_count": len(checks),
        "checks": checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data = certificate()
    content = json.dumps(data, indent=2, sort_keys=True)+"\n"
    destination = Path(__file__).with_suffix(".json")
    if options.check:
        assert destination.read_text() == content, "source pole certificate changed"
    else:
        destination.write_text(content)
    print(json.dumps({"all_checks_pass": data["all_checks_pass"], "check_count": data["check_count"]}))


if __name__ == "__main__":
    main()
