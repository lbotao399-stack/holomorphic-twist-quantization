#!/usr/bin/env python3
"""Independent open-Clifford and isotropic-metric matching controls.

This review rejects the incorrect use of a terminal constant-spinor
transpose zero on an open output row.  It checks admissible metric
contractions independently, including three-path negative controls.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import product
import json
from math import factorial
from pathlib import Path

import sympy as sp


@lru_cache(None)
def matchings(slots):
    if not slots:
        return ((),)
    first, *remaining = slots
    rows = []
    for index, second in enumerate(remaining):
        tail = tuple(remaining[:index]+remaining[index+1:])
        for matching in matchings(tail):
            rows.append(((first, second),)+matching)
    return tuple(rows)


def literal_metric_count(ranks):
    owners = tuple(owner for owner, rank in enumerate(ranks)
                   for _ in range(rank))
    if len(owners) % 2:
        return 0
    # A metric internal to an antisymmetric blade gives its zero trace.
    return sum(all(owners[a] != owners[b] for a, b in matching)
               for matching in matchings(tuple(range(len(owners)))))


def three_blade_count(a, b, c):
    doubled_edges = (a+b-c, a+c-b, b+c-a)
    if any(number < 0 or number % 2 for number in doubled_edges):
        return 0
    edge_counts = [number//2 for number in doubled_edges]
    return factorial(a)*factorial(b)*factorial(c)//sp.prod(factorial(number) for number in edge_counts)


def run():
    checks = {}
    def check(name, value):
        checks[name] = bool(value)
        assert value, name
    gamma1 = sp.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    gamma2 = sp.Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    gamma3 = gamma1*gamma2
    gamma = (gamma1, gamma2, gamma3)
    state = sp.eye(4)[:, 0]
    for a, b in product(range(3), repeat=2):
        check(f"original_hat_Clifford_{a}_{b}",
              gamma[a]*gamma[b]+gamma[b]*gamma[a] == -2*int(a == b)*sp.eye(4))
    for rank, word in ((1, gamma1), (2, gamma1*gamma2)):
        check(f"terminal_rank_{rank}_bilinear_is_zero", (state.T*word*state)[0] == 0)
        check(f"open_rank_{rank}_row_is_NONZERO", state.T*word != sp.zeros(1, 4))
    check("terminal_rank_three_negative_control_is_nonzero",
          (state.T*gamma1*gamma2*gamma3*state)[0] != 0)

    rows = []
    for paths in (1, 2, 3):
        for ranks in product(range(5), repeat=paths):
            if sum(ranks) > 10:
                continue
            actual = literal_metric_count(ranks)
            if paths == 1:
                expected = int(ranks[0] == 0)
            elif paths == 2:
                expected = factorial(ranks[0]) if ranks[0] == ranks[1] else 0
            else:
                expected = three_blade_count(*ranks)
            check("literal_metric_matchings_"+"_".join(map(str, ranks)),
                  actual == expected)
            if actual:
                rows.append({"blade_ranks": list(ranks),
                             "admissible_metric_pairings": int(actual)})
    check("three_path_rank3_rank1_rank2_must_be_retained",
          literal_metric_count((3, 1, 2)) == 6)
    check("two_path_rank3_rank1_is_zero",
          literal_metric_count((3, 1)) == 0)
    check("single_open_rank_two_is_zero_after_complete_isotropic_contraction",
          literal_metric_count((2,)) == 0)
    check("rank_three_pair_has_six_allowed_metric_pairings",
          literal_metric_count((3, 3)) == 6)
    return {
        "schema": "stage30-independent-open-output-metric-review-v1",
        "critical_correction": "Transpose zeros apply only after both ends are the original identical constant spinor. Open rank-one and rank-two rows are explicitly nonzero.",
        "full_isotropic_metric_rule": "A metric pairing within an antisymmetric blade gives zero. Two positive blades must have equal rank. For three blades, all three cross-edge counts (r1+r2-r3)/2, (r1+r3-r2)/2, (r2+r3-r1)/2 must be nonnegative integers.",
        "three_path_negative_control": {"ranks": [3, 1, 2], "admissible_pairings": 6},
        "nonzero_metric_census": rows,
        "scope": "An independent tensor-matching control, not a substitute for the original graph census, its momentum routings, or proper-forest boundaries. Applies with no external hatted vector and the original metric/Clifford tensor basis.",
        "checks": checks, "check_count": len(checks), "all_checks_passed": True,
    }


def main():
    parser = argparse.ArgumentParser(); parser.add_argument("--check", action="store_true")
    args = parser.parse_args(); report = run()
    encoded = json.dumps(report, indent=2)+"\n"; target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "Independent tensor certificate changed"
    else:
        target.write_text(encoded)
    print(json.dumps({"all_checks_passed": True, "check_count": report["check_count"],
                      "three_path_rank3_rank1_rank2_pairings": 6}), flush=True)


if __name__ == "__main__":
    main()
