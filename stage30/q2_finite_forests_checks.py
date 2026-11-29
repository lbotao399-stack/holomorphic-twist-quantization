#!/usr/bin/env python3
"""Independent reaggregation of every finite source-tail moment ledger."""
from __future__ import annotations

import argparse
from collections import defaultdict
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


def certificate():
    checks, files = {}, []

    def check(name, truth):
        checks[name] = bool(truth)
        assert truth, name

    @lru_cache(None)
    def parse(value):
        expression = sp.sympify(value)
        assert not expression.atoms(sp.Float)
        return expression

    paths = sorted(HERE.glob("q2_finite_forests_*.json.gz"))
    check("all_twelve_full_assignments", len(paths) == 12)
    for path in paths:
        raw = gzip.decompress(path.read_bytes())
        data = json.loads(raw)
        name = path.stem
        dots = "".join(map(str, data["source_dots"]))
        if data["source"] == "fbarlambda2":
            previous_path = HERE.parent / "stage29" / ("high_rank_forests_" + dots + "_strict_ms_polynomial.json.gz")
            previous_key = "key"
            expected_graphs = 51
        else:
            previous_path = HERE.parent / "stage29" / ("high_rank_gaugino_" + dots + "_polynomial.json.gz")
            previous_key = "original_graph_key"
            expected_graphs = 216
        previous = json.loads(gzip.decompress(previous_path.read_bytes()))
        check(name + "_complete_graph_set", data["complete_graph_set"])
        check(name + "_all_momenta", data["all_eight_barred_momenta_symbolic"])
        check(name + "_graph_count", len(data["original_graph_records"]) == expected_graphs)
        old_keys = {json.dumps(row[previous_key], sort_keys=True) for row in previous["original_graph_records"]}
        new_keys = {json.dumps(row["original_graph_key"], sort_keys=True) for row in data["original_graph_records"]}
        check(name + "_same_original_graphs_as_strict_poles", old_keys == new_keys)
        totals = defaultdict(lambda: defaultdict(lambda: sp.S.Zero))
        count = 0
        for graph in data["original_graph_records"]:
            for row in graph["nonzero_finite_inner_outer_moments"]:
                key = json.dumps(row["moment_key"], sort_keys=True)
                tensor = row["complete_tensor"]
                count += 1
                for i, vector in enumerate(tensor):
                    for j, value in enumerate(vector):
                        totals[key][i, j] += parse(value)
                # The inner scalar coefficient is epsilon degree zero;
                # its outer dimension power is a separate retained label.
                check(name + "_finite_inner_degree_" + str(count), row["moment_key"][-1][2] == 0)
        check(name + "_individual_nonzero_count", count == data["individually_nonzero_outer_moment_tensors"])
        check(name + "_moment_slot_count", len(totals) == data["summed_outer_moment_slots"])
        for number, (key, values) in enumerate(sorted(totals.items())):
            check(name + "_independent_complete_tensor_sum_" + str(number),
                  all(sp.expand(value) == 0 for value in values.values()))
        check(name + "_reported_complete_cancellation", data["cancellation_before_outer_scalar_integration"]
              and not data["nonzero_summed_outer_moments"]
              and not any(data["nonzero_family_rows"].values()))
        files.append({"file": path.name, "uncompressed_sha256": hashlib.sha256(raw).hexdigest(),
                      "original_graphs": expected_graphs, "individually_nonzero_moments": count,
                      "summed_moment_slots": len(totals), "remaining_nonzero_moments": 0})
    return {"scope": "independent exact reaggregation of all complete finite internal-dimension source tails, retaining original graph identity, colour, spinor, outer integral, dimension and mass-power slots",
            "files": files, "total_individually_nonzero_moments": sum(row["individually_nonzero_moments"] for row in files),
            "total_summed_moment_slots": sum(row["summed_moment_slots"] for row in files),
            "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    value = certificate()
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(value, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(json.dumps({key: value[key] for key in ("total_individually_nonzero_moments", "total_summed_moment_slots", "check_count", "all_checks_pass")}))
