#!/usr/bin/env python3
"""Original open-flavour fermion-edge contributions to the chiral source.

All original Majorana slots, ordering signs, and open output entries are
retained.  The scalar output momentum is exactly zero; the other continued
momentum p has p^2>0.  Generic scalar-output momentum remains separate.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import gzip
import hashlib
import itertools
import json
from math import factorial
from pathlib import Path

import sympy as sp

import chiral_two_loop_source as SOURCE


def target_flavours():
    return {
        "internal_edge_holomorphic_first": SOURCE.canonical_factors((
            ("y", "k", "j", "a"), ("y", "ell", "i", "b"),
            ("y", "a", "r", "s"), ("bar_y", "b", "r", "s"))),
        "internal_edge_antiholomorphic_first": SOURCE.canonical_factors((
            ("y", "k", "j", "a"), ("y", "ell", "i", "b"),
            ("bar_y", "a", "r", "s"), ("y", "b", "r", "s"))),
        "source_edge_holomorphic_first": SOURCE.canonical_factors((
            ("y", "k", "a", "n"), ("y", "ell", "i", "n"),
            ("y", "j", "r", "s"), ("bar_y", "a", "r", "s"))),
        "source_edge_antiholomorphic_first": SOURCE.canonical_factors((
            ("y", "k", "a", "n"), ("y", "ell", "i", "n"),
            ("bar_y", "j", "r", "s"), ("y", "a", "r", "s"))),
    }


@lru_cache(maxsize=1)
def original_matchings():
    names = ("ordinary_source", "holomorphic_Yukawa", "holomorphic_Yukawa",
             "holomorphic_Yukawa", "antiholomorphic_Yukawa")
    species = (("Pb", "M"),)+tuple(SOURCE.ACTION[name] for name in names[1:])
    slots = [(v, slot) for v, row in enumerate(species) for slot in range(len(row))]
    fields = {slot: species[slot[0]][slot[1]] for slot in slots}
    targets = {value: key for key, value in target_flavours().items()}
    records = {key: [] for key in targets.values()}
    for external in itertools.permutations(slots, 2):
        if tuple(fields[slot] for slot in external) != ("P", "M"):
            continue
        for lines in SOURCE.pairings([slot for slot in slots if slot not in external], fields):
            if not SOURCE.irreducible(set(range(5)), lines):
                continue
            flavour = SOURCE.canonical_factors(SOURCE.tensor_flavour(names, species, external, lines))
            if flavour not in targets:
                continue
            bubble_hol = []
            for hol in range(1, 4):
                between = [edge for edge in lines if {edge[0][0], edge[1][0]} == {hol, 4}]
                if sorted(SOURCE.line_kind(fields[edge[0]]) for edge in between) == ["fermion", "scalar"]:
                    bubble_hol.append(hol)
            assert len(bubble_hol) == 1
            bubble_edge = next(edge for edge in lines
                               if {edge[0][0], edge[1][0]} == {bubble_hol[0], 4}
                               and fields[edge[0]] == "M")
            # The full open fermion chain has one endpoint at the source
            # and the other at the actual external Majorana slot.  Route
            # -k from the source toward the output, and -l on its one
            # inner bubble propagator.  The inner scalar carries k-l.
            chain = []
            current = (0, 1)
            while current != external[1]:
                edge = next(edge for edge in lines if current in edge and fields[edge[0]] == "M")
                other = edge[1] if edge[0] == current else edge[0]
                chain.append((edge, current, edge == bubble_edge))
                current = next((other[0], slot) for slot in (1, 2) if (other[0], slot) != other)
            assert len(chain) == 4
            order = [slots.index(slot) for edge in lines for slot in edge if fields[slot] == "M"]
            order += [slots.index(external[1])]
            wick = (-1)**sum(a > b for index, a in enumerate(order) for b in order[index+1:])
            records[targets[flavour]].append({"external": external, "lines": lines,
                                             "chain": chain, "wick_sign": wick})
    assert all(len(rows) == 96 for rows in records.values())
    return names, species, fields, records


def literal_replay(hat_directions, state_number, inner_momentum="same"):
    ORIGINAL, OPEN = SOURCE.ORIGINAL, SOURCE.OPEN
    generators = SOURCE.hats(hat_directions)
    size = generators[0].rows
    state = (sp.eye(size)[:, 0] if state_number == 0 else
             sp.Matrix([sp.Rational(3, 5), sp.Rational(4, 5)]+[0]*(size-2)))
    charge = sp.kronecker_product(ORIGINAL.CV.C4, sp.eye(size))
    left = sp.kronecker_product((sp.eye(4)+ORIGINAL.CV.G5)/2, sp.eye(size))
    right = sp.eye(charge.rows)-left
    gamma = [sp.kronecker_product(g, sp.eye(size)) for g in ORIGINAL.CV.GAMMA]
    gamma += [sp.kronecker_product(ORIGINAL.CV.G5, g) for g in generators]
    row = sp.kronecker_product(sp.eye(4)[0, :], state.T)
    k = sp.Matrix([1, 2, 3, 4]+[2+a for a in range(hat_directions)])
    if inner_momentum == "same":
        ell = k
    elif inner_momentum == "different":
        ell = sp.Matrix([3, 1, -2, 2]+[1+a for a in range(hat_directions)])
    else:
        assert isinstance(inner_momentum, int)
        ell = sp.eye(len(gamma))[:, inner_momentum]
    slash = lambda vector: sum((vector[index]*gamma[index] for index in range(len(gamma))), sp.zeros(charge.rows))
    names, species, fields, records = original_matchings()
    totals = {}
    for name, graphs in records.items():
        total = sp.zeros(1, charge.rows)
        for graph in graphs:
            tensors = [([(0, 1)], ORIGINAL.E.array(list(row)))]
            for vertex in range(1, 5):
                tensors.append(([(vertex, 1), (vertex, 2)],
                                ORIGINAL.E.array((charge*left/2 if vertex != 4 else -charge*right/2).tolist())))
            for edge, start, inner in graph["chain"]:
                momentum = -(ell if inner else k)
                if edge[0] != start:
                    momentum = -momentum
                tensors.append((list(edge), ORIGINAL.E.array((-sp.I*slash(momentum)*charge.inv()).tolist())))
            value = OPEN.contract(tensors, [graph["external"][1]])
            total += sp.Matrix(1, charge.rows, [ORIGINAL.E.QQ_I.to_sympy(value[index])
                                              for index in range(charge.rows)])*graph["wick_sign"]/factorial(3)
        totals[name] = total
    bar_k = sum((k[index]*gamma[index] for index in range(4)), sp.zeros(charge.rows))
    bar_ell = sum((ell[index]*gamma[index] for index in range(4)), sp.zeros(charge.rows))
    hat_k_squared = sum(k[index]**2 for index in range(4, len(gamma)))
    for name, total in totals.items():
        expected = sp.expand(hat_k_squared*row*(bar_k*bar_ell if name.endswith("antiholomorphic_first") else bar_ell*bar_k))
        assert total == expected, (name, inner_momentum, total, expected)
    return totals, {"hat_directions": hat_directions, "constant_source_state": state_number,
                    "inner_momentum_test": inner_momentum,
                    "full_open_row_entries": charge.rows,
                    "original_matchings_per_open_flavour_class": 96,
                    "original_vertex_expansion": "1/3! with all four original Yukawa halves",
                    "closed_fermion_loops": 0,
                    "all_open_row_entries_agree": True,
                    "complete_numerator_holomorphic_first": "+hat(k)^2 * original_source_row * slashbar(ell) * slashbar(k)",
                    "complete_numerator_antiholomorphic_first": "+hat(k)^2 * original_source_row * slashbar(k) * slashbar(ell)"}


def tensor_ratios(inner_bubbles):
    epsilon = SOURCE.NESTED.epsilon
    hat_ratio = sp.Symbol("hat_p_squared_over_p_squared")
    assert inner_bubbles in (0, 1)
    half_dimension = 2-epsilon
    def beta(first, second):
        return sp.gamma(first)*sp.gamma(second)/sp.gamma(first+second)
    scalar = (sp.gamma((inner_bubbles+1)*epsilon)*sp.gamma(1-(inner_bubbles+1)*epsilon)*sp.gamma(1-epsilon)
              /(sp.gamma(1+inner_bubbles*epsilon)*sp.gamma(2-(inner_bubbles+2)*epsilon)))
    first_power = 2+inner_bubbles*epsilon
    second_power = sp.Integer(1)
    total_power = first_power+second_power-half_dimension
    rank_two = (-epsilon*sp.gamma(total_power-1)*beta(second_power+1-total_power, first_power+1-total_power)
                +hat_ratio*sp.gamma(total_power)*beta(second_power+2-total_power, first_power-total_power))
    rank_two /= sp.gamma(first_power)*sp.gamma(second_power)
    first_power += 1
    total_power += 1
    rank_four = (-epsilon*(1-epsilon)*sp.gamma(total_power-2)*beta(second_power+2-total_power, first_power+2-total_power)
                 +2*(1-epsilon)*hat_ratio*sp.gamma(total_power-1)*beta(second_power+3-total_power, first_power+1-total_power)
                 +hat_ratio**2*sp.gamma(total_power)*beta(second_power+4-total_power, first_power-total_power))
    rank_four /= sp.gamma(first_power)*sp.gamma(second_power)
    return tuple(sp.factor(sp.simplify(sp.expand_func(value/scalar))) for value in (rank_two, rank_four))


def integrated_kernel():
    epsilon, logarithm = SOURCE.NESTED.epsilon, SOURCE.NESTED.L
    bubble = sum(value*epsilon**power for power, value in SOURCE.NESTED.bare(1, 2).items())
    nested = sum(value*epsilon**power for power, value in SOURCE.NESTED.bare(2, 2).items())
    nested_two, nested_four = tensor_ratios(1)
    outer_two, outer_four = tensor_ratios(0)
    original = -(nested_two-nested_four)*nested/2
    counterterm = (outer_two-outer_four)*bubble/(2*epsilon)
    coefficients = {}
    for name, expression in (("original_bare", original), ("strict_proper_cograph", counterterm),
                             ("prepared", original+counterterm)):
        expanded = sp.series(expression, epsilon, 0, 1).removeO().expand()
        coefficients[name] = {str(power): str(sp.factor(expanded.coeff(epsilon, power)))
                              for power in (-2, -1, 0)}
    return {"exact_nested_rank_two_ratio": str(nested_two),
            "exact_nested_rank_four_ratio": str(nested_four),
            "exact_contracted_rank_two_ratio": str(outer_two),
            "exact_contracted_rank_four_ratio": str(outer_four),
            "exact_original_multiplier_of_B2": str(sp.factor(-(nested_two-nested_four)/2)),
            "exact_strict_cograph_multiplier_of_B1": str(sp.factor((outer_two-outer_four)/(2*epsilon))),
            "Laurent_coefficients": coefficients,
            "one_loop_fermion_finite_restoration": "zero in the already fixed original normalization",
            "overall_strict_source_counterterm": "+1/(12 epsilon) for EACH displayed open-flavour tensor; units (16 pi^2)^-2",
            "ordinary_finite_coefficient_without_external_hat_tensor": "1/72"}


def certificate():
    check_records = {}
    def check(name, value):
        check_records[name] = bool(value)
        assert value, name
    original_path = Path(__file__).with_name("chiral_two_loop_source.json.gz")
    original_bytes = gzip.decompress(original_path.read_bytes())
    census = json.loads(original_bytes)
    matching = {}
    source_partner = {}
    lower_source = {}
    for name, target in target_flavours().items():
        graphs = [graph for pool in census["ordinary_two_loop_source"]
                  for graph in pool["topology_and_open_flavour_classes"]
                  if SOURCE.canonical_factors(graph["open_flavour_tensor"]) == target]
        check(name+"_exactly_one_ordinary_graph_class", len(graphs) == 1)
        check(name+"_96_original_labelled_matchings", graphs[0]["labelled_matchings"] == 96)
        proper = graphs[0]["proper_ultraviolet_candidates"]
        check(name+"_only_one_proper_bulk_fermion_selfenergy", len(proper) == 1
              and proper[0]["role"] == "bulk" and proper[0]["external_species"] == ["M", "M"])
        matching[name] = graphs
        source_partner[name] = {}
        for output, rows in census["actual_classical_partner_two_loop"].items():
            partner_matches = [graph for row in rows for graph in row["topology_and_open_flavour_classes"]
                               if SOURCE.canonical_factors(graph["open_flavour_tensor"]) == target]
            source_partner[name][output] = partner_matches
            check(name+"_absent_actual_partner_"+output, not partner_matches)
        lower_source[name] = []
        for source, outputs in census["ordinary_one_loop_lower_source_operation"].items():
            for output, rows in outputs.items():
                for pool in rows:
                    for graph in pool["topology_and_open_flavour_classes"]:
                        tensor = SOURCE.composed_lower_flavour(source, graph["open_flavour_tensor"])
                        lower_source[name].append({"lower_source": source, "output": output,
                                                   "composed_flavour_tensor": tensor})
                        check(name+"_absent_lower_source_"+str(len(lower_source[name])), tensor != target)
    _, _, _, records = original_matchings()
    for name, rows in records.items():
        check(name+"_independently_reenumerated_original_matchings", len(rows) == 96)
    integrated = integrated_kernel()
    epsilon, logarithm = SOURCE.NESTED.epsilon, SOURCE.NESTED.L
    hat_ratio = sp.Symbol("hat_p_squared_over_p_squared")
    final = integrated["Laurent_coefficients"]["prepared"]
    expected = (sp.Rational(1, 72)+(2*hat_ratio-hat_ratio**2)*logarithm/12
                +(11*hat_ratio**2-19*hat_ratio)/72)
    check("no_double_source_pole", sp.sympify(final["-2"]) == 0)
    check("all_nonlocal_source_poles_cancel", sp.sympify(final["-1"]) == -sp.Rational(1, 12))
    check("complete_finite_continued_ordinary_coefficient", sp.simplify(sp.sympify(final["0"])-expected) == 0)
    check("ordinary_finite_without_external_hat_tensor", sp.sympify(final["0"]).subs(hat_ratio, 0) == sp.Rational(1, 72))
    # The inner vector-bubble coefficient is exactly one half, without
    # an angular approximation or removal of the external hat momentum.
    check("exact_inner_vector_bubble_half", sp.simplify(sp.gamma(2-epsilon)*sp.gamma(1-epsilon)
          /sp.gamma(3-2*epsilon)*sp.gamma(2-2*epsilon)/sp.gamma(1-epsilon)**2) == sp.Rational(1, 2))
    powers = {"outer_k_soft_inner_endpoint_away": -2*epsilon,
              "outer_k_and_inner_ell_simultaneously_soft": 1-4*epsilon,
              "inner_ell_soft_outer_k_nonzero": 2-2*epsilon,
              "inner_ell_minus_k_soft_outer_k_nonzero": 1-2*epsilon,
              "outer_k_plus_p_soft": 1-2*epsilon,
              "strict_cograph_k_or_k_plus_p_soft": 1-2*epsilon}
    for region, power in powers.items():
        check("IR_integrable_at_epsilon_zero_"+region, power.subs(epsilon, 0) > -1)
        check("IR_common_open_strip_"+region,
              min(power.subs(epsilon, 0), power.subs(epsilon, sp.Rational(1, 2))) >= -1)
    replays = []
    for dimensions, state in itertools.product((1, 3), (0, 1)):
        for inner_direction in range(4+dimensions):
            _, record = literal_replay(dimensions, state, inner_direction)
            replays.append(record)
        _, record = literal_replay(dimensions, state, "same")
        replays.append(record)
        print(json.dumps({"matrix_replay_progress": {"hat_directions": dimensions,
                                                    "constant_source_state": state,
                                                    "inner_components_and_integrated_word_passed": True}}), flush=True)
    check("every_complete_inner_momentum_component_retained", len(replays) == 28)
    return {"schema": "stage30-original-two-loop-chiral-source-fermion-edges-v1",
            "checks": check_records, "check_count": len(check_records), "all_checks_passed": True,
            "scope": "Four separate original open-flavour fermion-edge source classes at g=0, zero masses, total y^3 bar_y, scalar-output momentum exactly zero and arbitrary full continued p^2>0. Includes every original Majorana matching, strict proper and overall source subtractions, the actual partner and composed lower-operation flavour audit. Other ordinary source classes and generic scalar-output momentum remain separate.",
            "complete_census_decompressed_sha256": hashlib.sha256(original_bytes).hexdigest(),
            "open_flavour_tensors": {name: value for name, value in target_flavours().items()},
            "full_original_graph_classes_and_proper_subgraphs": matching,
            "actual_classical_partner_audit": source_partner,
            "actual_composed_lower_source_audit": lower_source,
            "literal_original_open_matrix_replays": replays,
            "integrated_original_forest": integrated,
            "infrared_radial_powers": {name: str(power) for name, power in powers.items()},
            "exact_inner_sewing": "Each original chirality/flavour orientation gives -1/2 * hat(k)^2 * bar(k)^2 * B(k) times the full open source row. The original inner hatted slash vanishes by the opposite-chirality matrix multiplication, not by an external-momentum restriction.",
            "proper_forests_per_class": [[], ["original_opposite_chirality_fermion_selfenergy"]],
            "finite_normalization": "The fixed one-loop bulk fermion restoring term is zero. No independent finite source, partner, or F phi phi coupling term is introduced.",
            "isolated_local_Ward_contribution_per_flavour_tensor": "+i sqrt(2)/(72*(16*pi^2)^2) times [phi^k(0) F^ell(p)+psi_plus^ell(p) psi_minus^k(0)]; this follows only after the displayed actual partner/lower/bulk bracket audit, and is not the full Q2."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = certificate()
    encoded = (json.dumps(result, indent=2)+"\n").encode()
    path = Path(__file__).with_suffix(".json.gz")
    if arguments.check:
        assert gzip.decompress(path.read_bytes()) == encoded, "Original fermion-edge certificate changed"
    else:
        path.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"all_checks_passed": True, "check_count": result["check_count"],
                      "original_open_flavour_classes": 4,
                      "labelled_original_matchings": 384,
                      "full_open_matrix_replays": len(result["literal_original_open_matrix_replays"]),
                      "prepared_pole_per_class": "-1/(12 epsilon)",
                      "ordinary_local_finite_per_class": "1/72"}), flush=True)
