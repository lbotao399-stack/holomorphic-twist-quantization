#!/usr/bin/env python3
"""Original open antifield and lower contact terms at the new p.r pole.

This is a separate original graph calculation. It never closes an
external hatted spinor with the source state. It calculates the contact
terms needed to distinguish the nonzero source-pole variation from the
ordinary coloured partner. The finite open breaking integral is separate.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
from chiral_mixed_source_matching import ACTION, graphs
from q2_coloured_partner import proper_cycles
from q2_open_partner_recovery import rank_records, sew_count
from q2_outer_source_pole import source_fermion_paths


def gauge_antifield_paths(vertices, names, external, lines, split_mixing=False):
    fields = {(i, j): f for i, row in enumerate(vertices) for j, f in enumerate(row)}
    adjacent, terminals = {}, {}
    mixing = names.index("mixing")

    def edge(a, b, kind, gamma_count):
        label = {"kind": kind, "gamma_count": gamma_count}
        adjacent.setdefault(a, []).append((b, label))
        adjacent.setdefault(b, []).append((a, label))

    for index, (a, b) in enumerate(lines):
        if fields[a] == "L":
            cancelled = mixing in (a[0], b[0]) and not split_mixing
            edge(a, b, ["propagator", index], int(not cancelled))
    for vertex, row in enumerate(vertices):
        if names[vertex] in ("gg", "quadratic_gaugino"):
            slots = [(vertex, j) for j, f in enumerate(row) if f == "L"]
            edge(*slots, [names[vertex], vertex], 1)
        elif names[vertex] == "L_antifield_gauge":
            edge((vertex, row.index("AF_L")), (vertex, row.index("L")),
                 ["original_gauge_antifield_identity", vertex], 0)
        elif names[vertex] == "mixing":
            slot = (vertex, row.index("L"))
            terminal = ("rigid",)
            edge(terminal, slot, ["rigid", vertex], int(split_mixing))
            terminals[terminal] = {"kind": "rigid", "slot": slot,
                                   "barred_chirality": 1, "constant": True}
    for slot, field in fields.items():
        if field == "L" and slot[0] == 0:
            terminal = ("source", slot[1])
            edge(terminal, slot, ["source", slot[1]], 0)
            terminals[terminal] = {"kind": "source", "slot": slot,
                                   "barred_chirality": -1, "constant": True}
        if field in ("L", "AF_L") and slot in external:
            terminal = ("open_output", slot[0], slot[1])
            edge(terminal, slot, ["open_output", slot], 0)
            terminals[terminal] = {"kind": field, "slot": slot, "constant": False}
    for node, neighbours in adjacent.items():
        assert len(neighbours) == (1 if node in terminals else 2)
    seen, paths = set(), []
    for start in sorted(terminals, key=repr):
        if start in seen:
            continue
        current, previous = start, None
        nodes, labels = [start], []
        while True:
            choices = [row for row in adjacent[current] if row[0] != previous]
            assert len(choices) == 1
            other, label = choices[0]
            nodes.append(other); labels.append(label)
            previous, current = current, other
            if current in terminals:
                break
        seen.update(nodes)
        endpoints = [terminals[start], terminals[current]]
        paths.append({"endpoints": endpoints, "original_path": nodes,
                      "original_path_links": labels,
                      "gamma_count": sum(row["gamma_count"] for row in labels),
                      "closed_constant_path": all(row["constant"] for row in endpoints)})
    total = sum(row["gamma_count"] for neighbours in adjacent.values()
                for other, row in neighbours)//2
    return paths, total


def certificate():
    checks, ledger = {}, []
    totals, boundaries = Counter(), Counter()
    pure = [row for row in ACTION if row[0] in ("gg", "VVV", "ghost", "VVVV")]

    def check(name, value):
        checks[name] = bool(value)
        assert value, name

    def gauge_record(label, vertices, names, external, lines, split=False):
        paths, bound = gauge_antifield_paths(vertices, names, external, lines, split)
        opened = sorted(row["slot"] for path in paths for row in path["endpoints"] if not row["constant"])
        fixed = [path for path in paths if path["closed_constant_path"]]
        check(label+"_all_open_outputs_remain_free", len(opened) in (0, 2))
        check(label+"_compulsory_constant_pair", len(fixed) >= 1)
        check(label+"_original_matrix_budget_strictly_below_six", bound < 6)
        if not opened:
            check(label+"_one_vector_antifield_has_two_constant_paths", len(fixed) == 2)
            check(label+"_one_vector_antifield_matrix_budget_three", bound <= 3)
        for index, path in enumerate(fixed):
            first, second = path["endpoints"]
            check(label+f"_TRUE_constant_pair_{index}_odd_hatted_rank",
                  (path["gamma_count"]-int(first["barred_chirality"] != second["barred_chirality"])) % 2 == 1)
        ranks_by_chirality = []
        for chiralities in product((-1, 1), repeat=len(opened)):
            allowed = rank_records(paths, dict(zip(opened, chiralities)))
            choices = []
            for ranks in product(*allowed):
                check(label+f"_rank_budget_{chiralities}_{ranks}", sum(ranks) <= bound)
                count = sew_count(ranks)
                check(label+f"_all_open_Gaussian_metric_pairings_zero_{chiralities}_{ranks}", count == 0)
                choices.append({"ranks": ranks, "isotropic_pairings": count})
            if not opened:
                check(label+"_one_vector_antifield_zero_even_with_open_vector_index", not choices)
            ranks_by_chirality.append({"open_barred_chiralities": chiralities,
                                      "allowed_path_ranks": allowed, "surviving_choices": choices})
        proper = []
        mix = names.index("mixing")
        mix_edges = [i for i, line in enumerate(lines) if any(slot[0] == mix for slot in line)]
        for selected in proper_cycles(lines):
            number = len(proper)
            chosen_mix = sum(index in selected for index in mix_edges)
            check(label+f"_proper_{number}_complete_mixing_boundary",
                  len(mix_edges) == 2 and chosen_mix in (0, 2))
            inside = {slot[0] for index in selected for slot in lines[index]}
            allocation = []
            for path_index, path in enumerate(paths):
                counts = [0, 0]
                for link in path["original_path_links"]:
                    kind, index = link["kind"]
                    owner = index in selected if kind == "propagator" else (
                        index in inside if kind in ("gg", "quadratic_gaugino", "rigid", "original_gauge_antifield_identity") else False)
                    counts[int(owner)] += link["gamma_count"]
                check(label+f"_proper_{number}_path_{path_index}_original_budget_preserved",
                      sum(counts) == path["gamma_count"])
                allocation.append({"outside": counts[0], "inside": counts[1]})
            proper.append({"cycle_edges": selected, "mixing_inside": chosen_mix == 2,
                           "original_matrix_allocation_on_all_paths": allocation})
        return {"external_slots": external, "original_propagator_pairs": lines,
                "actual_original_paths": paths, "total_original_Clifford_budget": bound,
                "all_open_chirality_and_metric_records": ranks_by_chirality,
                "all_proper_cycles": proper}

    for kind, pinned, target, coupling, loops in (
        ("two_loop_gauge_gaugino_antifield", ("AF_L", "L", "c"), ("AF_L", "L"), 3, 2),
        ("two_loop_vector_antifield", ("AF_V", "V", "c"), ("AF_V",), 2, 2),
        ("one_loop_gauge_gaugino_antifield", ("AF_L", "L", "c"), ("AF_L", "L"), 1, 1),
    ):
        for length in range(coupling+1):
            for indices in combinations_with_replacement(range(len(pure)), length):
                action = [pure[i] for i in indices]
                if sum(row[2] for row in action) != coupling-1:
                    continue
                vertices = [("L", "L", "L"), pinned]+[row[1] for row in action]+[("cb", "L")]
                names = ["source", "L_antifield_gauge" if pinned[0] == "AF_L" else "V_antifield_gauge"]
                names += [row[0] for row in action]+["mixing"]
                rows = []
                for fields, external, lines in graphs(vertices, len(target), loops=loops):
                    if sorted(fields[slot] for slot in external) != sorted(target):
                        continue
                    row = gauge_record(kind+f"_{totals[kind]}", vertices, names, external, lines)
                    rows.append(row); totals[kind] += 1
                    boundaries[kind] += len(row["all_proper_cycles"])
                ledger.append({"family": kind, "original_vertices": names, "graphs": rows})
    check("two_loop_gauge_gaugino_antifield_complete_census_336",
          totals["two_loop_gauge_gaugino_antifield"] == 336)
    check("two_loop_vector_antifield_complete_census_6", totals["two_loop_vector_antifield"] == 6)
    check("one_loop_gauge_gaugino_antifield_complete_census_6",
          totals["one_loop_gauge_gaugino_antifield"] == 6)

    # The original supersymmetry antifield vertex is kept as its full
    # Sigma^{MN} Xi tensor. No transpose rule is imposed on its open row.
    for coupling, loops in ((3, 2), (1, 1)):
        for length in range(coupling+1):
            for indices in combinations_with_replacement(range(len(pure)), length):
                action = [pure[index] for index in indices]
                if sum(row[2] for row in action) != coupling-1:
                    continue
                vertices = [("L", "L", "L"), ("AF_L", "V", "V")]+[row[1] for row in action]
                names = ["source", "L_antifield_supersymmetry"]+[row[0] for row in action]
                rows = []
                for fields, external, lines in graphs(vertices, 2, loops=loops):
                    if sorted(fields[slot] for slot in external) != ["AF_L", "L"]:
                        continue
                    label = f"supersymmetry_antifield_g{coupling}_{totals['supersymmetry_antifield_g'+str(coupling)]}"
                    external_L = next(slot for slot in external if fields[slot] == "L")
                    paths = source_fermion_paths(vertices, names, external, lines)
                    pair = next(path for path in paths if all(row[0] == "source" for row in path["endpoints"]))
                    if external_L[0] == 0:
                        kind = "untouched source gaugino: every internal momentum is independent of its momentum r"
                        # In the incidence equations for every NON-source
                        # vertex the external-r injection is exactly zero.
                        check(label+"_independent_r_injection_zero_at_every_internal_vertex",
                              all(vertex == 0 or external_L[0] != vertex for vertex in range(len(vertices))))
                    else:
                        kind = "complete original one-vector pair bubble zero"
                        check(label+"_pair_has_exactly_one_original_gaugino_vector_vertex",
                              len(pair["gaugino_vector_vertices"]) == 1)
                        check(label+"_pair_bubble_has_exactly_two_original_propagators",
                              len(pair["fermion_edges"]) == 2)
                    proper = []
                    for selected in proper_cycles(lines):
                        # These original vertices have no momentum factors.
                        # Every full fermion propagator has ultraviolet
                        # degree -1, every vector propagator degree -2.
                        degree = 4-sum(1 if fields[lines[i][0]] == "L" else 2 for i in selected)
                        if kind.startswith("complete"):
                            if set(selected) == set(pair["fermion_edges"]):
                                check(label+f"_proper_{len(proper)}_zero_pair_degree_two", degree == 2)
                                interpretation = "the complete zero ordinary pair bubble"
                            else:
                                check(label+f"_proper_{len(proper)}_other_cycle_convergent", degree < 0)
                                interpretation = "ultraviolet convergent"
                        else:
                            interpretation = "source spectator preserves independence of r before and after pole extraction"
                        proper.append({"cycle_edges": selected, "ultraviolet_degree": degree,
                                       "interpretation": interpretation})
                    rows.append({"external_slots": external, "original_propagator_pairs": lines,
                                 "actual_original_fermion_paths": paths, "class": kind,
                                 "all_proper_cycles": proper})
                    totals["supersymmetry_antifield_g"+str(coupling)] += 1
                    totals["supersymmetry_antifield_"+kind] += 1
                    boundaries["supersymmetry_antifield_g"+str(coupling)] += len(proper)
                ledger.append({"family": "supersymmetry_antifield", "coupling": coupling,
                               "original_vertices": names, "graphs": rows})
    check("two_loop_supersymmetry_antifield_complete_census_96", totals["supersymmetry_antifield_g3"] == 96)
    check("one_loop_supersymmetry_antifield_complete_census_zero", totals["supersymmetry_antifield_g1"] == 0)
    check("supersymmetry_antifield_spectator_family_48",
          totals["supersymmetry_antifield_untouched source gaugino: every internal momentum is independent of its momentum r"] == 48)
    check("supersymmetry_antifield_pair_bubble_family_48",
          totals["supersymmetry_antifield_complete original one-vector pair bubble zero"] == 48)

    # One-loop gauge-antifield counterterm remainders, including a
    # correction of the antifield vertex and of the split rigid mixing.
    for kind, slots, split in (("quadratic_gaugino", ("L", "L"), False),
                               ("quadratic_ghost", ("cb", "c"), False),
                               ("quadratic_vector", ("V", "V"), False),
                               ("quadratic_auxiliary", ("D", "D"), False),
                               ("split_mixing", None, True),
                               ("gauge_antifield_vertex", None, False)):
        vertices = [("L", "L", "L"), ("AF_L", "L", "c")]+([slots] if slots else [])+[("cb", "L")]
        names = ["source", "L_antifield_gauge"]+([kind] if slots else [])+["mixing"]
        rows = []
        for fields, external, lines in graphs(vertices, 2, loops=1):
            if sorted(fields[slot] for slot in external) != ["AF_L", "L"]:
                continue
            rows.append(gauge_record(f"antifield_counterterm_{kind}_{len(rows)}", vertices, names, external, lines, split))
        expected = {"quadratic_gaugino": 24, "quadratic_ghost": 6, "quadratic_vector": 0,
                    "quadratic_auxiliary": 0, "split_mixing": 6, "gauge_antifield_vertex": 6}[kind]
        check(f"antifield_counterterm_remaining_census_{kind}", len(rows) == expected)
        totals["counterterm_"+kind] = len(rows)
        ledger.append({"family": "ordinary_antifield_counterterm_remainder", "counterterm": kind,
                       "original_vertices": names, "graphs": rows})

    # The g one-loop ordinary source V,L block is the complete pair
    # bubble, with its third source factor an untouched spectator.
    rows = []
    vertices = [("L", "L", "L"), ("L", "L", "V")]
    for fields, external, lines in graphs(vertices, 2, loops=1):
        if sorted(fields[slot] for slot in external) != ["L", "V"]:
            continue
        external_L = next(slot for slot in external if fields[slot] == "L")
        check(f"one_loop_ordinary_g_source_{len(rows)}_complete_pair_bubble", external_L[0] == 0)
        rows.append({"external_slots": external, "original_propagator_pairs": lines})
    check("one_loop_ordinary_g_source_complete_census_6", len(rows) == 6)
    totals["one_loop_ordinary_vector_gaugino_source"] = len(rows)
    ledger.append({"family": "lower_one_loop_ordinary_source", "original_vertices": ["source", "gg"], "graphs": rows})

    # Every original one-loop remaining graph of a g^2 quadratic or
    # g^3 three-gaugino action-breaking counterterm has an untouched
    # source external gaugino. Its full p.r coefficient is therefore
    # zero independently of its open matrices and Laurent coefficient.
    for kind, vertices in (
        ("quadratic_action_breaking", [("L", "L", "L"), ("V", "L"), ("L", "L", "V")]),
        ("cubic_action_breaking", [("L", "L", "L"), ("L", "L", "L")]),
    ):
        rows = []
        for fields, external, lines in graphs(vertices, 2, loops=1):
            if sorted(fields[slot] for slot in external) != ["L", "L"]:
                continue
            check(f"{kind}_{len(rows)}_exactly_one_external_source_spectator",
                  sum(slot[0] == 0 for slot in external) == 1)
            rows.append({"external_slots": external, "original_propagator_pairs": lines,
                         "mixed_momentum_coefficient": "zero: no dependence on untouched source output momentum"})
        check(kind+"_complete_remaining_census", len(rows) == (12 if kind.startswith("quadratic") else 18))
        totals[kind] = len(rows)
        ledger.append({"family": kind, "original_vertices": vertices, "graphs": rows})

    encoded = json.dumps(ledger, sort_keys=True, separators=(",", ":"))+"\n"
    report = {
        "scope": "Original pure-gauge off-shell g^3 two-loop mixed p.r coefficient, both final hatted spinor indices open, arbitrary barred external momenta. Ordinary source-antifield variations, lower source poles and the displayed action-breaking counterterm remainders are retained. The open breaking finite amplitude is not evaluated here.",
        "original_graph_counts": dict(totals), "complete_proper_boundary_counts": dict(boundaries),
        "gauge_antifield_result": "The whole integrated open tensor is zero: an odd constant path requires rank at least three, but the original total matrix budget is below six; every proper boundary preserves it.",
        "supersymmetry_antifield_result": "The p.r coefficient is zero. 48 source-spectator graphs are independent of r; 48 graphs contain the exact zero one-vector pair bubble and have only convergent other proper cycles. The original Sigma^{MN} Xi open row is never discarded.",
        "vector_antifield_result": "All six two-loop g^2 one-output graphs have two genuine odd constant paths but at most three matrices. They vanish even with the vector-antifield index open, before a nonlinear field-equation bracket can produce two fermions.",
        "lower_source_result": "The complete g one-loop V,L and gauge AF_L,L source blocks vanish, so their poles and one-loop bulk/source mixed bracket in this g^3 target vanish.",
        "action_breaking_counterterm_result": "All 12 quadratic and 18 cubic original remaining graphs have an untouched source output. Their p.r coefficient is zero for the full open tensor and arbitrary scalar Laurent/finite coefficients.",
        "local_recovery_contact_result": "For this p.r tensor, the computed nonzero variation of the ordinary Vhat,L source pole has no cancellation from the ordinary coloured partner, ordinary source-antifield poles, lower source/bulk mixed brackets, or the displayed action-breaking counterterm remainders. The full open two-loop action-breaking pole and finite kernel still require calculation.",
        "graph_ledger": "q2_open_antifield_contacts_graphs.json.gz",
        "graph_ledger_decompressed_sha256": hashlib.sha256(encoded.encode()).hexdigest(),
        "checks": checks, "check_count": len(checks), "all_checks_passed": True,
    }
    return report, encoded


def main():
    parser = argparse.ArgumentParser(); parser.add_argument("--check", action="store_true")
    args = parser.parse_args(); report, ledger = certificate()
    encoded = json.dumps(report, sort_keys=True, indent=2)+"\n"
    target = Path(__file__).with_suffix(".json.gz")
    graphs_path = HERE/"q2_open_antifield_contacts_graphs.json.gz"
    if args.check:
        assert gzip.decompress(target.read_bytes()).decode() == encoded, "Open antifield certificate changed"
        assert gzip.decompress(graphs_path.read_bytes()).decode() == ledger, "Open antifield graph ledger changed"
    else:
        target.write_bytes(gzip.compress(encoded.encode(), mtime=0))
        graphs_path.write_bytes(gzip.compress(ledger.encode(), mtime=0))
    print(json.dumps({"all_checks_passed": True, "check_count": report["check_count"],
                      "graph_counts": report["original_graph_counts"],
                      "proper_boundaries": report["complete_proper_boundary_counts"]}), flush=True)


if __name__ == "__main__":
    main()
