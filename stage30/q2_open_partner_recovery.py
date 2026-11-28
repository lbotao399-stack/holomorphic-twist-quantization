#!/usr/bin/env python3
"""Open coloured-partner tensors and the new source-pole variation.

The original external hatted spinor indices remain open.  Transpose
zeros are applied only to paths whose BOTH ends are original constant
spinors.  The remaining Gaussian metric matching is checked literally.
This packet does not identify the finite open breaking amplitude or Q2.
"""
from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
from chiral_mixed_source_matching import ACTION, graphs
from chiral_open_selfenergy import hats
from q2_coloured_partner import proper_cycles
import conventions as CV


@lru_cache(None)
def metric_pairings(owners):
    """All isotropic pairings avoiding an internal antisymmetric trace."""
    if not owners:
        return ((),)
    if len(owners) % 2:
        return ()
    first, rest = owners[0], owners[1:]
    out = []
    for index, second in enumerate(rest):
        if first[0] == second[0]:
            continue
        for tail in metric_pairings(rest[:index] + rest[index+1:]):
            out.append(((first, second),) + tail)
    return tuple(out)


def sew_count(ranks):
    owners = tuple((owner, index) for owner, rank in enumerate(ranks)
                   for index in range(rank))
    return len(metric_pairings(owners))


def original_paths(vertices, names, external, lines, split_mixing=False):
    """Original fermion paths, after only the complete mixing cancellation."""
    fields = {(i, j): value for i, row in enumerate(vertices)
              for j, value in enumerate(row)}
    neighbours, terminals = {}, {}
    mixing = names.index("mixing")

    def edge(a, b, kind, gamma_count):
        row = {"kind": kind, "gamma_count": gamma_count}
        neighbours.setdefault(a, []).append((b, row))
        neighbours.setdefault(b, []).append((a, row))

    for index, (a, b) in enumerate(lines):
        if fields[a] == "L":
            cancelled = mixing in (a[0], b[0]) and not split_mixing
            edge(a, b, ["propagator", index], int(not cancelled))
    for vertex, row in enumerate(vertices):
        if names[vertex] in ("gg", "quadratic_gaugino"):
            slots = [(vertex, j) for j, f in enumerate(row) if f == "L"]
            edge(*slots, [names[vertex], vertex], 1)
        elif names[vertex] == "mixing":
            slot = (vertex, row.index("L"))
            terminal = ("rigid",)
            edge(terminal, slot, ["rigid", vertex], int(split_mixing))
            terminals[terminal] = {"kind": "rigid", "slot": slot,
                                   "barred_chirality": 1, "constant": True}
    for slot, field in fields.items():
        if field != "L":
            continue
        if slot[0] == 0:
            terminal = ("source", slot[1])
            edge(terminal, slot, ["source", slot[1]], 0)
            terminals[terminal] = {"kind": "source", "slot": slot,
                                   "barred_chirality": -1, "constant": True}
        if slot in external:
            terminal = ("open_output", slot[0], slot[1])
            edge(terminal, slot, ["open_output", slot], 0)
            terminals[terminal] = {"kind": "open_output", "slot": slot,
                                   "constant": False}
    for node, adjacent in neighbours.items():
        assert len(adjacent) == (1 if node in terminals else 2), (node, adjacent)
    seen, paths = set(), []
    for start in sorted(terminals, key=repr):
        if start in seen:
            continue
        current, previous = start, None
        nodes, links = [start], []
        while True:
            available = [row for row in neighbours[current] if row[0] != previous]
            assert len(available) == 1
            other, label = available[0]
            links.append(label)
            previous, current = current, other
            nodes.append(current)
            if current in terminals:
                break
        seen.update(nodes)
        endpoints = [terminals[start], terminals[current]]
        paths.append({"endpoints": endpoints, "original_path": nodes,
                      "original_path_links": links,
                      "gamma_count": sum(row["gamma_count"] for row in links),
                      "closed_constant_path": all(row["constant"] for row in endpoints)})
    # A closed fermion loop cannot furnish a free antisymmetric blade.
    # Its matrices are nevertheless included in the GLOBAL upper bound.
    unused = [node for node in neighbours if node not in seen]
    total_gamma = sum(row["gamma_count"] for rows in neighbours.values()
                      for other, row in rows) // 2
    return paths, total_gamma, unused


def rank_records(paths, output_chiralities):
    all_ranks = []
    for path in paths:
        chiralities = [row.get("barred_chirality", output_chiralities.get(tuple(row["slot"])))
                       for row in path["endpoints"]]
        bar_parity = int(chiralities[0] != chiralities[1])
        hat_parity = (path["gamma_count"] - bar_parity) % 2
        ranks = [rank for rank in range(path["gamma_count"] + 1)
                 if rank % 2 == hat_parity]
        if path["closed_constant_path"]:
            # C_hat Gamma_[r] has transpose sign (-1)^(r(r+1)/2).
            ranks = [rank for rank in ranks if (rank*(rank+1)//2) % 2 == 0]
        all_ranks.append(ranks)
    return all_ranks


def certificate():
    checks, records, counterterms = {}, [], []
    classes, path_classes, proper_counts = Counter(), Counter(), Counter()
    graph_number, proper_number = 0, 0

    def check(name, value):
        checks[name] = bool(value)
        assert value, name

    def verify_graph(label, vertices, names, external, lines, split=False):
        paths, bound, unused = original_paths(vertices, names, external, lines, split)
        open_slots = sorted(row["slot"] for path in paths for row in path["endpoints"]
                            if not row["constant"])
        fixed_paths = [path for path in paths if path["closed_constant_path"]]
        check(label + "_both_open_outputs_retained", len(open_slots) == 2)
        check(label + "_at_least_one_TRUE_constant_to_constant_path", bool(fixed_paths))
        check(label + "_global_original_Clifford_budget_at_most_four", bound <= 4)
        check(label + "_all_path_matrices_within_global_budget",
              sum(path["gamma_count"] for path in paths) <= bound)
        for index, path in enumerate(fixed_paths):
            first, second = path["endpoints"]
            hat_parity = (path["gamma_count"] - int(first["barred_chirality"] != second["barred_chirality"])) % 2
            check(label + f"_closed_path_{index}_requires_ODD_hat_rank", hat_parity == 1)
            path_classes[(first["kind"], second["kind"], path["gamma_count"])] += 1
        surviving_rank_records = []
        for chirality in product((-1, 1), repeat=2):
            ranks = rank_records(paths, dict(zip(open_slots, chirality)))
            viable = []
            for selected in product(*ranks):
                check(label + f"_rank_budget_{chirality}_{selected}", sum(selected) <= bound)
                count = sew_count(selected)
                check(label + f"_isotropic_metric_zero_{chirality}_{selected}", count == 0)
                viable.append({"ranks": selected, "isotropic_pairings": count})
            surviving_rank_records.append({"open_barred_chiralities": chirality,
                                           "allowed_path_ranks": ranks,
                                           "uncontracted_surviving_rank_choices": viable})
        return {"external_slots": external, "original_propagator_pairs": lines,
                "actual_open_fermion_paths": paths,
                "global_original_Clifford_bound": bound,
                "closed_fermion_loop_nodes": unused,
                "open_chirality_and_Gaussian_records": surviving_rank_records}

    pure = [row for row in ACTION if row[0] in ("gg", "VVV", "ghost", "VVVV")]
    for length in range(3):
        for indices in combinations_with_replacement(range(len(pure)), length):
            action = [pure[index] for index in indices]
            if sum(row[2] for row in action) != 2:
                continue
            vertices = [("c", "L", "L", "L")] + [row[1] for row in action] + [("cb", "L")]
            names = ["source"] + [row[0] for row in action] + ["mixing"]
            family = []
            for fields, external, lines in graphs(vertices, 2, loops=2):
                if sorted(fields[slot] for slot in external) != ["L", "L"]:
                    continue
                graph_number += 1
                record = verify_graph(f"original_graph_{graph_number}", vertices, names, external, lines)
                boundaries = []
                for selected in proper_cycles(lines):
                    proper_number += 1
                    mixing = len(vertices)-1
                    mix_edges = [index for index, line in enumerate(lines)
                                 if any(slot[0] == mixing for slot in line)]
                    selected_mix = sum(index in selected for index in mix_edges)
                    check(f"proper_boundary_{proper_number}_complete_mixing_pair",
                          len(mix_edges) == 2 and selected_mix in (0, 2))
                    # Store each open path's actual inner/outside matrix
                    # allocation. Local Taylor/pole operations change
                    # momenta, never add a new matrix or endpoint.
                    ownership = []
                    inside = {slot[0] for index in selected for slot in lines[index]}
                    for path in record["actual_open_fermion_paths"]:
                        counts = [0, 0]
                        for link in path["original_path_links"]:
                            kind, index = link["kind"]
                            is_inside = index in selected if kind == "propagator" else (
                                index in inside if kind in ("gg", "quadratic_gaugino", "rigid") else False)
                            counts[int(is_inside)] += link["gamma_count"]
                        check(f"proper_boundary_{proper_number}_path_{len(ownership)}_matrix_budget_preserved",
                              sum(counts) == path["gamma_count"])
                        ownership.append({"outside_matrices": counts[0], "inside_matrices": counts[1]})
                    boundaries.append({"cycle_edges": selected, "original_vertices_inside": sorted(inside),
                                       "mixing_inside": selected_mix == 2,
                                       "matrix_allocation_on_every_open_path": ownership})
                    proper_counts["mixing inside" if selected_mix == 2 else "mixing outside"] += 1
                record["all_proper_one_loop_cycles"] = boundaries
                family.append(record)
                classes[tuple(names[1:-1])] += 1
            records.append({"original_vertices": names, "graphs": family})
    check("complete_original_open_partner_census_168", graph_number == 168)
    check("complete_original_proper_boundary_census_456", proper_number == 456)

    for name, slots in (("quadratic_gaugino", ("L", "L")),
                        ("quadratic_ghost", ("cb", "c")),
                        ("quadratic_vector", ("V", "V")),
                        ("quadratic_auxiliary", ("D", "D")),
                        ("split_mixing", None)):
        vertices = [("c", "L", "L", "L")] + ([slots] if slots else []) + [("cb", "L")]
        names = ["source"] + ([name] if slots else []) + ["mixing"]
        rows = []
        for fields, external, lines in graphs(vertices, 2, loops=1):
            if sorted(fields[slot] for slot in external) != ["L", "L"]:
                continue
            rows.append(verify_graph(f"counterterm_{name}_{len(rows)}", vertices, names, external, lines,
                                     split=name == "split_mixing"))
        expected = {"quadratic_gaugino": 6, "quadratic_ghost": 3, "quadratic_vector": 0,
                    "quadratic_auxiliary": 0, "split_mixing": 3}[name]
        check(f"counterterm_original_remaining_graphs_{name}", len(rows) == expected)
        counterterms.append({"counterterm": name, "graphs": rows})

    # Crucial controls: a nonzero rank-one or rank-two OPEN row must
    # survive. Neither control makes a choice of the constant spinor.
    gamma = hats(3)
    state = sp.Matrix(sp.symbols("state0:4"))
    for index, word in enumerate((gamma[0], gamma[0]*gamma[1]), 1):
        check(f"rank_{index}_closed_constant_bilinear_zero", sp.expand((state.T*word*state)[0]) == 0)
        check(f"rank_{index}_OPEN_row_NONZERO", state.T*word != sp.zeros(1, 4))
    check("three_blades_rank_3_2_1_genuine_negative_control", sew_count((3, 2, 1)) == 6)
    check("three_blades_rank_3_1_0_zero", sew_count((3, 1, 0)) == 0)
    check("three_blades_rank_3_0_1_zero", sew_count((3, 0, 1)) == 0)
    check("two_blades_rank_3_1_zero", sew_count((3, 1)) == 0)
    check("ordinary_vector_rigid_spinor_is_i_Xi", CV.XIV == sp.I*CV.XI4)
    check("new_open_hat_vector_variation_barred_row", CV.XI4.T*CV.C4*CV.G5 == sp.Matrix([[0, -1, 0, 0]]))
    check("negative_of_SOURCE_pole_times_hat_vector_variation_sign", (-(-1))*(-sp.I) == -sp.I)
    source_certificate=json.loads(gzip.decompress((HERE/"q2_outer_source_pole.json.gz").read_bytes()))
    check("source_counterterm_sign_uses_the_corrected_original_vector_propagator",
          source_certificate["pole_formula"].startswith("-g^3") and
          source_certificate["original_vector_propagator"].startswith("+g_MN/q^2"))

    # Original source endpoints are constant, so the direct supersymmetry
    # variation of a dotted source is indeed zero with every auxiliary,
    # barred curvature, mixed curvature and hatted curvature component.
    full_gamma = [sp.kronecker_product(value, sp.eye(4)) for value in CV.GAMMA]
    full_gamma += [sp.kronecker_product(CV.G5, value) for value in gamma]
    rigid = sp.kronecker_product(CV.XI4, state)
    for dotted in range(2):
        source_row = sp.kronecker_product(sp.eye(4)[2+dotted, :], state.T)
        check(f"direct_original_dotted_source_auxiliary_{dotted}",
              sp.expand((source_row*rigid)[0]) == 0)
        for first, second in product(range(7), repeat=2):
            original_sigma = (full_gamma[first]*full_gamma[second]-full_gamma[second]*full_gamma[first])/4
            check(f"direct_original_dotted_source_every_curvature_{dotted}_{first}_{second}",
                  sp.expand((source_row*original_sigma*rigid)[0]) == 0)

    # Full rank3-open2-open1 array produced by the new source pole.
    tensor = sp.zeros(4, 4)
    for m, n, r in product(range(3), repeat=3):
        if len({m, n, r}) < 3:
            continue
        rank3 = sp.expand((state.T*gamma[m]*gamma[n]*gamma[r]*state)[0])
        row2 = state.T*(gamma[n]*gamma[r]-gamma[r]*gamma[n])/2
        row1 = state.T*gamma[m]
        tensor += rank3*row2.T*row1
    tensor = tensor.applyfunc(sp.expand)
    check("source_pole_variation_FULL_open_tensor_NONZERO", tensor != sp.zeros(4, 4))
    check("source_pole_variation_is_zero_only_after_first_fixed_state_closure",
          (state.T*tensor).applyfunc(sp.expand) == sp.zeros(1, 4))
    check("source_pole_variation_is_zero_only_after_second_fixed_state_closure",
          (tensor*state).applyfunc(sp.expand) == sp.zeros(4, 1))
    check("source_pole_variation_full_open_tensor_is_symmetric", tensor == tensor.T)
    norm = (state.T*state)[0]
    check("full_arbitrary_state_rank3_open2_open1_array_identity",
          (tensor+2*norm*(norm*sp.eye(4)-state*state.T)).applyfunc(sp.expand) == sp.zeros(4))

    ledger = {"bare_original_open_partner_graphs": records,
              "ordinary_bulk_and_split_mixing_remaining_graphs": counterterms}
    encoded = json.dumps(ledger, sort_keys=True, separators=(",", ":")) + "\n"
    report = {
        "scope": "Original pure-gauge g^3 two-loop coloured partner of barlambda^3, with both external original hatted spinor indices open and barred external momenta. Every colour rotation is independent. This is not the finite source-recovery coefficient or Q2.",
        "original_source": "barlambda^A_dot_a barlambda^B_dot_b barlambda^E_dot_e",
        "classical_partner": "-g c^x [F_Axy barlambda^y_dot_a barlambda^B_dot_b barlambda^E_dot_e + F_Bxy barlambda^A_dot_a barlambda^y_dot_b barlambda^E_dot_e + F_Exy barlambda^A_dot_a barlambda^B_dot_b barlambda^y_dot_e]",
        "complete_original_graph_count": graph_number,
        "complete_proper_cycle_count": proper_number,
        "original_action_families": {",".join(key): value for key, value in sorted(classes.items())},
        "TRUE_constant_to_constant_path_counts": {str(key): value for key, value in sorted(path_classes.items())},
        "proper_boundary_classes": dict(proper_counts),
        "matrix_budget": "At most four original matrices remain after the complete rigid-mixing cancellation. Each graph has a true constant-to-constant path with odd hatted rank. Its first allowed rank is three, requiring three further hatted blade indices elsewhere for a nonzero invariant Gaussian contraction; the original graph has at most one.",
        "open_output_rule": "No transpose filter is ever applied to an open output row. Every chirality-compatible open rank is retained; rank-one and rank-two open rows are checked nonzero with an arbitrary symbolic constant spinor.",
        "partner_result": "The complete integrated original open coloured-partner block, each proper-pole remainder, and all twelve ordinary bulk/split-mixing remainders vanish meromorphically. No pointwise unintegrated zero is inferred.",
        "source_pole_variation_barred_row": [str(value) for value in CV.XIV.T*CV.C4*CV.G5],
        "negative_source_pole_counterterm_variation_sign": "-i in the ordered output lambda_-^D(p) barlambda^C_dot_c(r); uses the corrected original vector propagator +1/q^2",
        "source_pole_variation_full_rank3_open2_open1_array": [[str(tensor[i,j]) for j in range(4)] for i in range(4)],
        "recovery_scope": "The new ordinary source pole gives a nonzero open supersymmetry variation. The action-breaking/contact pole and finite open recovery amplitude remain separate; the coloured-partner zero does not cancel that tensor.",
        "graph_ledger": "q2_open_partner_recovery_graphs.json.gz",
        "graph_ledger_decompressed_sha256": hashlib.sha256(encoded.encode()).hexdigest(),
        "checks": checks, "check_count": len(checks), "all_checks_passed": True,
    }
    return report, encoded


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report, ledger = certificate()
    encoded = json.dumps(report, indent=2, sort_keys=True) + "\n"
    target = Path(__file__).with_suffix(".json.gz")
    archive = HERE / "q2_open_partner_recovery_graphs.json.gz"
    if args.check:
        assert gzip.decompress(target.read_bytes()).decode() == encoded, "Open-partner certificate changed"
        assert gzip.decompress(archive.read_bytes()).decode() == ledger, "Open-partner graph ledger changed"
    else:
        target.write_bytes(gzip.compress(encoded.encode(), mtime=0))
        archive.write_bytes(gzip.compress(ledger.encode(), mtime=0))
    print(json.dumps({"all_checks_passed": True, "check_count": report["check_count"],
                      "original_graphs": report["complete_original_graph_count"],
                      "proper_cycles": report["complete_proper_cycle_count"]}), flush=True)


if __name__ == "__main__":
    main()
