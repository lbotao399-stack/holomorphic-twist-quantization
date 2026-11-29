#!/usr/bin/env python3
"""Complete raw rank-three family, with all momentum components symbolic.

This keeps the coefficient of the explicitly retained rank-three state
invariant. It evaluates the raw massive-Taylor local coefficient, not a
restored source differential. The complete original graph census proves
the rank-capacity exclusions. No existing engine is modified.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import itertools
import gzip
import json
import math
from pathlib import Path
import sys
from types import FunctionType

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
import two_loop_remaining_obstruction as ORIGINAL
import chiral_many_chains as MANY
import recovery_two_chains as TWO

BASE = ORIGINAL.ENGINE
STATE = TWO.state_invariant(3)


class OriginalProxy:
    """Only the raw scheme and a full component indeterminate routing."""
    def __init__(self, component_momenta):
        self.component_momenta = component_momenta

    def __getattr__(self, name):
        return getattr(BASE.OLD, name)

    @staticmethod
    def scheme_maps(kind):
        return [row for row in BASE.OLD.scheme_maps(kind) if row[0] in ("G", "L1")]

    def route(self, terms, lines, assign, number_external):
        if not self.component_momenta:
            return BASE.OLD.route(terms, lines, assign, number_external)
        assert number_external == 8
        momenta, loops = BASE.OLD.route(terms, lines, assign, 2)
        expanded = {slot: (first, second, tuple([physical[0]] * 4 + [physical[1]] * 4))
                    for slot, (first, second, physical) in momenta.items()}
        return expanded, loops


def raw_evaluator(component_momenta):
    namespace = dict(BASE.evaluate.__globals__)
    namespace["OLD"] = OriginalProxy(component_momenta)
    return FunctionType(BASE.evaluate.__code__, namespace, "raw_rank_three_evaluate")


@lru_cache(None)
def terminal_rank_three(words, edges):
    full = MANY.many_chains(words, edges)
    selected = sp.expand(full).coeff(STATE, 1)
    assert selected.free_symbols <= {MANY.OPEN.HAT_DIM}, full
    # In the retained odd-word branches, rank-one bilinears vanish and
    # there is no other state invariant. Even (4,4) capacity is reported
    # separately by the complete census and is not a claim about B3.
    assert sp.expand(full - selected * STATE) == 0, full
    polynomial = sp.Poly(selected, MANY.OPEN.HAT_DIM)
    assert sp.diff(full, STATE, 2) == 0
    return tuple((power[0], Fraction(coefficient))
                 for power, coefficient in polynomial.terms() if coefficient)


class RankThreeEngine(ORIGINAL.ORDER.OrderedExactTwoLoop):
    def numerator(self, *arguments, **keywords):
        answer = super().numerator(*arguments, **keywords)
        if answer is None:
            return None
        branches = []
        for polynomial, structure in answer[-1]:
            lengths = tuple(sorted(len(word) for word in structure["words"] if word))
            if (sum(lengths) % 2 == 0
                    and sum(length >= 3 and length % 2 == 1 for length in lengths) >= 2):
                branches.append((polynomial, structure))
        self.statistics["retained_rank_three_branches"] += len(branches)
        return (*answer[:-1], branches)

    def hat_pairs(self, structure, scheme, substitution, inner_lines, inner_vertices):
        assert scheme in ("G", "L1")
        assert inner_lines is None and inner_vertices is None
        momenta = [(node, substitution(*vector), owner)
                   for node, vector, owner in structure["K"]]
        nodes = [node for node, vector, owner in momenta]
        vectors = {node: vector for node, vector, owner in momenta}
        output = defaultdict(lambda: defaultdict(Fraction))
        for matching, unused_sign in BASE.OLD.matchings(nodes):
            options = []
            for first, second in matching:
                left, right = vectors[first], vectors[second]
                weights = (left[0]*right[0], left[0]*right[1]+left[1]*right[0], left[1]*right[1])
                choices = [(tuple(int(index == position) for index in range(3)), weight)
                           for position, weight in enumerate(weights) if weight]
                if not choices:
                    break
                options.append(choices)
            else:
                edges = tuple(structure["label_edges"]) + tuple(matching)
                contractions = terminal_rank_three(tuple(tuple(word) for word in structure["words"]), edges)
                if not contractions:
                    continue
                for choices in itertools.product(*options):
                    power = tuple(sum(choice[0][index] for choice in choices) for index in range(3))
                    weight = math.prod(choice[1] for choice in choices) * structure["sign"]
                    for dimension_power, coefficient in contractions:
                        output[power][(0, dimension_power + len(structure["empty"]))] += weight * coefficient
        return {power: {degree: coefficient for degree, coefficient in dimension.items() if coefficient}
                for power, dimension in output.items() if any(dimension.values())}


def screened_graphs(kind, dots, output):
    data = ORIGINAL.original_data(kind, dots)
    external = [("L", 0, "C"), ("V", 1, "D")] if output == "LV" else [("L", 0, "C"), ("L", 1, "D")]
    tasks, original, jobs = ORIGINAL.RUN.canonical_graphs(data, externals=external)
    kept = []
    counts = Counter()
    patterns = Counter()
    for key, multiplicity in tasks:
        reason = ORIGINAL.RUN.zero_reason(data, key)
        if reason:
            counts[reason] += 1
            continue
        terms = ORIGINAL.RUN.terms_for_key(data, key)
        lines, assignment = key[-2:]
        momenta, loops = BASE.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, mode = BASE.OLD.theta_basis(list(lines), momenta, 2, loops)
        possible = [line for line, (first, second) in enumerate(lines)
                    if terms[first[0]].slots[first[1]].f == "L" and any(momenta[first][:2])]
        candidates = []
        for bits in itertools.product((0, 1), repeat=len(possible)):
            hatted = {line for line, bit in zip(possible, bits) if bit}
            paths, nodes, constants, external_nodes = ORIGINAL.HAT.chains(terms, lines, assignment, hatted)
            opened = [path for path in paths if not path["closed"]]
            lengths = tuple(sorted(len(path["word"]) for path in opened if path["word"]))
            counts["all_original_propagator_branches"] += 1
            patterns[key[0], lengths] += 1
            if (sum(lengths) % 2 == 0
                    and sum(length >= 3 and length % 2 == 1 for length in lengths) >= 2):
                assert lengths in ((3, 3), (3, 5)), (key, lengths)
                assert all(not path["word"] for path in paths if path["closed"])
                candidates.append(tuple(sorted(hatted)))
                counts["rank_three_capable_branches"] += 1
                counts["rank_three_capable_" + key[0]] += 1
            else:
                counts["no_rank_three_pair_by_exact_word_capacity"] += 1
        if candidates:
            kept.append((key, multiplicity, candidates))
    return data, external, kept, {"original_contractions": original,
                                 "original_vertex_jobs": jobs,
                                 "canonical_graphs": len(tasks),
                                 "capable_canonical_graphs": len(kept),
                                 "counts": dict(counts),
                                 "all_open_word_length_patterns": [{"family": family, "lengths": lengths, "count": count}
                                                                    for (family, lengths), count in sorted(patterns.items())]}


def run(kind="fbarlambda2", output="LV", dots=(0, 0, 1), component_momenta=False, limit=None, check=False):
    data, external, tasks, census = screened_graphs(kind, dots, output)
    print(json.dumps({"census": census}, sort_keys=True), flush=True)
    momenta = (tuple(tuple(int(index == component) for index in range(4))
                     for component in range(4)) * 2
               if component_momenta else ORIGINAL.POINT)
    engine = RankThreeEngine(momenta, external_degree=3 if kind == "fbarlambda2" else 2)
    evaluate = raw_evaluator(component_momenta)
    total = {}
    records = []
    for number, (key, multiplicity, candidates) in enumerate(tasks[:limit]):
        family, multiset, source_index, indices, lines, assignment = key
        # The raw E family and raw action-breaking family are stored
        # separately; no assumed cancellation across them is introduced.
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data["family_signs"][family] * multiplicity, denominator)
        result = {}
        evaluate(engine, ORIGINAL.RUN.terms_for_key(data, key), list(lines), dict(assignment),
                 external, weight, result)
        BASE.merge(total.setdefault(family, {}), result)
        records.append({"key": key, "multiplicity": multiplicity, "hatted_branch_capacity": candidates,
                        "result": BASE.encode(result)})
        print(json.dumps({"graph": number + 1, "of": len(tasks), "nonzero_raw_rows": len(BASE.encode(result)),
                          "statistics": dict(engine.statistics)}, sort_keys=True), flush=True)
    result = {"scope": "complete raw original source-family mass-independent cubic local Taylor rank-three coefficient" if limit is None and kind == "fbarlambda2" else "complete raw original source-family mass-independent quadratic local Taylor rank-three coefficient" if limit is None else "limited exploratory raw graph subset",
              "proper_forests_included": False,
              "full_momentum_polynomial": component_momenta,
              "source_kind": kind, "source_dots": dots, "output": output,
              "factor_kept_explicit": str(STATE),
              "census": census, "original_graph_records": records,
              "raw_family_totals": {family: BASE.encode(value) for family, value in total.items()},
              "statistics": dict(engine.statistics)}
    path = HERE / ("high_rank_sum_" + kind + "_" + "".join(map(str, dots))
                   + ("_polynomial" if component_momenta else "_fixture")
                   + ("_limited" if limit is not None else "") + ".json")
    encoded = (json.dumps(result, indent=2, sort_keys=True) + "\n").encode()
    if limit is None:
        path = path.with_suffix(".json.gz")
        if check:
            assert gzip.decompress(path.read_bytes()) == encoded
        else:
            path.write_bytes(gzip.compress(encoded, mtime=0))
    elif check:
        assert path.read_bytes() == encoded
    else:
        path.write_bytes(encoded)
    print(json.dumps({"output": str(path), "family_rows": {family: len(rows) for family, rows in result["raw_family_totals"].items()}, "byte_identical_check": check}, sort_keys=True), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--kind", choices=("fbarlambda2", "barlambda3"), default="fbarlambda2")
    parser.add_argument("--dots", default="001")
    parser.add_argument("--polynomial", action="store_true")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    run(arguments.kind, "LV" if arguments.kind == "fbarlambda2" else "LL",
        tuple(map(int, arguments.dots)), arguments.polynomial, arguments.limit, arguments.check)
