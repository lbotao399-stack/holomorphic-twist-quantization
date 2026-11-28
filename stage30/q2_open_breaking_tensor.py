#!/usr/bin/env python3
"""Original action-breaking rank3/open2/open1 coefficient.

The original Majorana graph engine and scalar two-loop moments are reused.
Every terminal endpoint is classified before reducing its hatted word.
The two final spinor rows stay open; only the true constant pair has a
constant-spinor transpose rule. All inner proper-pole segments stay open,
including segments separated by an outer hatted identity edge.

This file is an explicit calculation of one open tensor coefficient,
not a claim about all open tensor sectors or the recovered Q2/current.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/"stage28"))
sys.path.insert(0, str(ROOT/"stage29"))
import high_rank_sum as PREVIOUS
import high_rank_forests as FORESTS
import high_rank_forests_boundary as BOUNDARY
import recovery_clifford as OPEN

ORIGINAL = PREVIOUS.ORIGINAL
BASE = PREVIOUS.BASE
TARGET_RANK = {"constant": 3, "open0": 1, "open1": 2}


def role(path, assignment):
    if path["closed"]:
        return "trace"
    first, second = path["endpoints"]
    if first[0] == second[0] == "c":
        return "constant"
    if first[0] == "c" and second[0] == "s":
        return "open"+str(assignment[tuple(second[1:])])
    if first[0] == "s" and second[0] == "c":
        raise AssertionError("Original ordering starts every constant path at its constant endpoint")
    return "open_matrix"


def capable(paths, assignment):
    roles = [role(path, assignment) for path in paths]
    if sorted(roles) != sorted(TARGET_RANK):
        return False
    return all((sum(edge["hat_word_length"] for edge in path["edges"]) >= TARGET_RANK[kind]
                and (sum(edge["hat_word_length"] for edge in path["edges"])-TARGET_RANK[kind]) % 2 == 0)
               for path, kind in zip(paths, roles))


def screened_graphs(dots):
    data = ORIGINAL.original_data("barlambda3", dots)
    external = [("L", 0, "D"), ("L", 1, "C")]
    tasks, contractions, jobs = ORIGINAL.RUN.canonical_graphs(data, externals=external)
    records, counts, patterns = [], Counter(), Counter()
    for key, multiplicity in tasks:
        reason = ORIGINAL.RUN.zero_reason(data, key)
        if reason:
            counts[reason] += 1
            continue
        terms = ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        raw, loops = BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, topology = BASE.OLD.theta_basis(list(lines), raw, 2, loops)
        possible = [index for index, (first, second) in enumerate(lines)
                    if terms[first[0]].slots[first[1]].f == "L" and any(momenta[first][:2])]
        candidates = []
        for bits in itertools.product((0, 1), repeat=len(possible)):
            hatted = {line for line, bit in zip(possible, bits) if bit}
            paths = BOUNDARY.original_spinor_paths(terms, lines, assignment, hatted)
            counts["complete_original_propagator_branches"] += 1
            roles = tuple(role(path, dict(assignment)) for path in paths)
            lengths = tuple(sum(edge["hat_word_length"] for edge in path["edges"]) for path in paths)
            patterns[roles, lengths] += 1
            if capable(paths, dict(assignment)):
                assert topology == "theta", (key, topology)
                candidates.append({"hatted_propagators": sorted(hatted), "original_paths": paths})
                counts["open_rank3_rank2_rank1_capable_branches"] += 1
        if candidates:
            records.append((key, multiplicity, candidates))
    census = {"canonical_original_graphs": len(tasks), "literal_original_contractions": contractions,
              "original_vertex_jobs": jobs, "capable_canonical_graphs": len(records),
              "counts": dict(counts), "complete_endpoint_word_patterns": [
                  {"endpoint_roles": roles, "original_word_lengths": lengths, "branches": number}
                  for (roles, lengths), number in sorted(patterns.items())]}
    return data, external, records, census


def concatenate_blade(expression, blade):
    answer = defaultdict(Fraction)
    for (metrics, left), coefficient in expression.items():
        for (extra, result), factor in OPEN.multiply_blades(left, blade).items():
            answer[OPEN._metrics(metrics+extra), result] += coefficient*factor
    return {key: value for key, value in answer.items() if value}


def selected_terminal(blades, roles, edges, number_labels):
    """Coefficient of S_[mnr] (s C Gamma_[nr])_u (s C Gamma_m)_v."""
    parent = list(range(number_labels))

    def find(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    for first, second in edges:
        first, second = find(first), find(second)
        if first != second:
            parent[max(first, second)] = min(first, second)
    actual = {}
    for blade, kind in zip(blades, roles):
        values = tuple(find(index) for index in blade)
        if len(values) != TARGET_RANK[kind] or len(set(values)) != len(values):
            return None
        actual[kind] = values
    # The open rank-one row supplies m. The open rank-two row fixes
    # the displayed n,r ordering; a simultaneous dummy swap is even.
    m = actual["open0"][0]
    n, r = actual["open1"]
    if len({m, n, r}) != 3 or set(actual["constant"]) != {m, n, r}:
        return None
    order = {m: 0, n: 1, r: 2}
    values = tuple(order[index] for index in actual["constant"])
    sign = (-1)**sum(values[i] > values[j] for i in range(3) for j in range(i+1, 3))
    loops = len({find(index) for index in range(number_labels)}-{m, n, r})
    return loops, sign


@lru_cache(None)
def open_segment_contraction(segments, roles, base_edges, inside, number_labels):
    """Strict open inner pole, then original outer sewing and terminal rows."""
    inside = frozenset(inside)
    inner_words = [word for path in segments for internal, word in path if internal]
    expansions = [tuple(OPEN.expand_word(word).items()) for word in inner_words]
    answer = defaultdict(Fraction)
    for selected in itertools.product(*expansions):
        iterator = iter(selected)
        prepared, open_words, inner_edges = [], [], []
        coefficient = Fraction(1)
        for path in segments:
            prepared_path, still_open = [], []
            for internal, word in path:
                if internal:
                    (metrics, blade), value = next(iterator)
                    coefficient *= value
                    inner_edges.extend(metrics)
                    prepared_path.append((True, blade))
                    still_open.extend(blade)
                else:
                    prepared_path.append((False, word))
                    still_open.extend(word)
            prepared.append(prepared_path)
            open_words.append(tuple(still_open))
        internal_power = FORESTS.internal_metric_cycles(
            tuple(open_words), base_edges+tuple((a, b, False) for a, b in inner_edges), inside)
        sewn = []
        for path, kind in zip(prepared, roles):
            expression = {((), ()): Fraction(1)}
            for internal, word in path:
                if internal:
                    expression = concatenate_blade(expression, word)
                else:
                    for index in word:
                        expression = OPEN.gamma_right(expression, index)
            # This extracts the explicitly stated tensor coefficient.
            # In particular rank 1 and rank 2 OPEN rows are RETAINED.
            sewn.append(tuple((key, value) for key, value in expression.items()
                              if len(key[1]) == TARGET_RANK[kind]))
        for selected_sewn in itertools.product(*sewn):
            edges = tuple((a, b) for a, b, outer in base_edges)+tuple(inner_edges)+tuple(
                edge for (metrics, blade), value in selected_sewn for edge in metrics)
            blades = tuple(blade for (metrics, blade), value in selected_sewn)
            terminal = selected_terminal(blades, roles, edges, number_labels)
            if terminal is None:
                continue
            dimension, sign = terminal
            assert dimension >= internal_power
            answer[internal_power, dimension-internal_power] += (
                coefficient*sign*math.prod(value for key, value in selected_sewn))
    return tuple((key, value) for key, value in sorted(answer.items()) if value)


def normalized_contraction(structure, pairs, inner_lines, inner_vertices):
    def node_in(node):
        if inner_lines is None:
            return False
        kind, index = structure["owner"][node]
        return index in (inner_vertices if kind == "v" else inner_lines)

    segment_paths = []
    for path in structure["original_open_paths"]:
        groups = []
        for edge in path["edges"]:
            internal = bool(inner_lines is not None and BOUNDARY.is_inner(edge["owner"], inner_lines, inner_vertices))
            if groups and groups[-1][0] == internal:
                groups[-1][1].extend(edge["original_word_nodes"])
            else:
                groups.append([internal, list(edge["original_word_nodes"])])
        segment_paths.append(tuple((flag, tuple(word)) for flag, word in groups))
    base_edges = []
    for index, (a, b) in enumerate(structure["label_edges"]):
        if index < len(structure["original_label_line_owners"]):
            lines = structure["original_label_line_owners"][index]
            outer = bool(inner_lines is not None and any(line not in inner_lines for line in lines))
        else:
            # Added scalar denominator-dot-product edges retain the
            # original line owner. Their outer Gaussian tags are also
            # retained separately on the matching edges below.
            outer = False
        base_edges.append((a, b, outer))
    base_edges.extend(pairs)
    labels = {node for path in segment_paths for internal, word in path for node in word}
    labels.update(node for a, b, outer in base_edges for node in (a, b))
    names = {node: index for index, node in enumerate(sorted(labels, key=str))}
    segments = tuple(tuple((internal, tuple(names[node] for node in word)) for internal, word in path)
                     for path in segment_paths)
    edges = tuple(sorted((min(names[a], names[b]), max(names[a], names[b]), outer)
                         for a, b, outer in base_edges))
    inside = tuple(names[node] for node in sorted(labels, key=str) if node_in(node))
    return dict(open_segment_contraction(segments, tuple(structure["endpoint_roles"]), edges, inside, len(names)))


class OpenBreakingEngine(ORIGINAL.ORDER.OrderedExactTwoLoop):
    def hat_struct(self, terms, line_pairs, words, assign, knodes, node_label, merges, glab):
        original = super().hat_struct(terms, line_pairs, words, assign, knodes, node_label, merges, glab)
        paths = BOUNDARY.original_spinor_paths(terms, line_pairs, tuple(assign.items()), set(words))
        assert len(paths) == len(original["words"])
        for path, word in zip(paths, original["words"]):
            cursor = 0
            for edge in path["edges"]:
                count = edge["hat_word_length"]
                nodes = tuple(word[cursor:cursor+count]); cursor += count
                assert all(original["owner"][node] == edge["owner"] for node in nodes)
                edge["original_word_nodes"] = nodes
            assert cursor == len(word)
        original["original_open_paths"] = paths
        original["endpoint_roles"] = [role(path, assign) for path in paths]
        original["target_capable"] = capable(paths, assign)
        # Recover each original vector-line ownership of a metric edge.
        # This prevents an outer vector between two inner vertices from
        # becoming an artificial internal dimension factor.
        labels = dict(node_label)
        counter = itertools.count()
        for vi, term in enumerate(terms):
            for first, second, word in term.bilinears:
                for local in word:
                    labels["W", next(counter)] = glab(vi, local)
        parent = {}
        def find(label):
            while parent.get(label, label) != label:
                label = parent[label]
            return label
        for a, b, line in merges:
            a, b = find(a), find(b)
            if a != b:
                parent[a] = b
        line_owners = defaultdict(set)
        for a, b, line in merges:
            line_owners[find(a)].add(line)
        original["original_label_line_owners"] = []
        for a, b in original["label_edges"]:
            assert find(labels[a]) == find(labels[b])
            original["original_label_line_owners"].append(tuple(sorted(line_owners[find(labels[a])])))
        return original

    def numerator(self, *arguments, **keywords):
        answer = super().numerator(*arguments, **keywords)
        if answer is None:
            return None
        branches = [(polynomial, structure) for polynomial, structure in answer[-1]
                    if structure["target_capable"]]
        self.statistics["retained_open_rank3_rank2_rank1_branches"] += len(branches)
        return (*answer[:-1], branches)

    def hat_pairs(self, structure, scheme, substitution, inner_lines, inner_vertices):
        momenta = [(node, substitution(*vector), owner) for node, vector, owner in structure["K"]]
        nodes = [node for node, vector, owner in momenta]
        vectors = {node: vector for node, vector, owner in momenta}
        empty_inside = sum(inner_lines is not None and lines <= inner_lines for lines in structure["empty"])
        empty_outside = len(structure["empty"])-empty_inside
        answer = defaultdict(lambda: defaultdict(Fraction))
        for matching, unused in BASE.OLD.matchings(nodes):
            options = []
            for a, b in matching:
                ua, ub = vectors[a], vectors[b]
                if scheme in ("G", "L1"):
                    weights = (ua[0]*ub[0], ua[0]*ub[1]+ua[1]*ub[0], ua[1]*ub[1])
                    choices = [(tuple(int(i == position) for i in range(3)), weight, False)
                               for position, weight in enumerate(weights) if weight]
                else:
                    choices = []
                    if ua[0]*ub[0]: choices.append(((1, 0), ua[0]*ub[0], False))
                    if ua[1]*ub[1]: choices.append(((0, 1), ua[1]*ub[1], True))
                if not choices:
                    break
                options.append(choices)
            else:
                for choices in itertools.product(*options):
                    size = 3 if scheme in ("G", "L1") else 2
                    power = tuple(sum(choice[0][i] for choice in choices) for i in range(size))
                    coefficient = math.prod(choice[1] for choice in choices)*structure["sign"]
                    pairs = tuple((a, b, choice[2]) for (a, b), choice in zip(matching, choices))
                    values = normalized_contraction(structure, pairs, inner_lines, inner_vertices)
                    for (internal, outer), value in values.items():
                        answer[power][internal+empty_inside, outer+empty_outside] += coefficient*value
        return {power: {key: value for key, value in rows.items() if value}
                for power, rows in answer.items() if any(rows.values())}


def algebra_checks():
    checks = {}
    roles = ("constant", "open0", "open1")
    segments = (((False, (0, 1, 2)),), ((False, (0,)),), ((False, (1, 2)),))
    checks["full_open_rank3_rank1_rank2_tensor_coefficient_one"] = (
        dict(open_segment_contraction(segments, roles, (), (), 3)) == {(0, 0): Fraction(1)})
    reversed_open = (segments[0], segments[1], ((False, (2, 1)),))
    checks["open_rank_two_orientation_sign_retained"] = (
        dict(open_segment_contraction(reversed_open, roles, (), (), 3)) == {(0, 0): Fraction(-1)})
    # One repeated gamma pair on the open row gives -n. It may be
    # internal only if the ORIGINAL matrix connection is internal.
    closed_inside = (segments[0], ((True, (3, 3)), (False, (0,))), segments[2])
    checks["true_inner_metric_cycle_is_internal"] = (
        dict(open_segment_contraction(closed_inside, roles, (), (3,), 4)) == {(1, 0): Fraction(-1)})
    separated_inside = (segments[0], ((True, (3,)), (False, ()), (True, (3,)), (False, (0,))), segments[2])
    checks["outer_identity_preserves_open_inner_segments"] = (
        dict(open_segment_contraction(separated_inside, roles, (), (3,), 4)) == {(0, 1): Fraction(-1)})
    for name, value in checks.items():
        assert value, name
    return checks


def run(dots=(0, 0, 1), limit=None, check=False, census_only=False):
    started = time.monotonic()
    checks = algebra_checks()
    data, external, tasks, census = screened_graphs(dots)
    print(json.dumps({"algebra_checks": checks, "census_summary": {key: value for key, value in census.items()
                                                                  if key != "complete_endpoint_word_patterns"}}), flush=True)
    if census_only:
        return census
    momenta = tuple(tuple(int(index == component) for index in range(4)) for component in range(4))*2
    engine = OpenBreakingEngine(momenta, external_degree=2)
    evaluate, forest_captures = FORESTS.forest_evaluator(True, include_raw=True, prescription="strict_ms")
    total, records = {}, []
    for number, (key, multiplicity, candidates) in enumerate(tasks[:limit]):
        family, multiset, source_index, indices, lines, assignment = key
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data["family_signs"][family]*multiplicity, denominator)
        result = {}; forest_captures.clear()
        evaluate(engine, ORIGINAL.RUN.terms_for_key(data, key), list(lines), dict(assignment), external, weight, result)
        BASE.merge(total.setdefault(family, {}), result)
        records.append({"original_graph_key": key, "original_multiplicity": multiplicity,
                        "target_capable_branches": candidates, "result": BASE.encode(result)})
        print(json.dumps({"graph": number+1, "of": len(tasks), "nonzero_result_rows": FORESTS.nonzero_rows(BASE.encode(result)),
                          "elapsed_seconds": round(time.monotonic()-started, 2),
                          "statistics": dict(engine.statistics)}), flush=True)
    report = {"scope": "Original two-loop g^3 action-breaking coefficient of the explicit rank3/open2/open1 tensor, with the complete quadratic barred momentum polynomial and all barred output entries. Raw and strict open proper forests retained. No final constant-spinor closure and no finite Q2/current matching.",
              "source_dots": dots, "external_labels": external, "algebra_checks": checks,
              "complete_graph_set": limit is None, "census": census,
              "target_tensor": "sum_mnr (s0^T Chat Gamma_[mnr] s0) (s0^T Chat Gamma_[nr])_u (s0^T Chat Gamma_m)_v; output0 index v, output1 index u",
              "original_graph_records": records,
              "family_totals": {family: BASE.encode(rows) for family, rows in total.items()},
              "statistics": dict(engine.statistics)}
    name = "q2_open_breaking_tensor_"+"".join(map(str, dots))+("_limited" if limit is not None else "")+".json.gz"
    target = HERE/name
    encoded = json.dumps(report, sort_keys=True, indent=2)+"\n"
    if check:
        assert gzip.decompress(target.read_bytes()).decode() == encoded, "Original open breaking ledger changed"
    else:
        target.write_bytes(gzip.compress(encoded.encode(), mtime=0))
    print(json.dumps({"output": str(target), "complete_graph_set": limit is None,
                      "nonzero_family_rows": {family: FORESTS.nonzero_rows(rows) for family, rows in report["family_totals"].items()},
                      "elapsed_seconds": round(time.monotonic()-started, 2)}), flush=True)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dots", default="001")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--census-only", action="store_true")
    args = parser.parse_args()
    assert len(args.dots) == 3 and set(args.dots) <= {"0", "1"}
    run(tuple(map(int, args.dots)), args.limit, args.check, args.census_only)


if __name__ == "__main__":
    main()
