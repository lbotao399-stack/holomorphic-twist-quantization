#!/usr/bin/env python3
"""Independent reaggregation of the complete pre-integration moment audits."""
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


@lru_cache(None)
def number(text):
    value = sp.sympify(text)
    assert not value.has(sp.Float)
    assert value.is_number
    return value


def certificate():
    results = {}
    for dots in ("000", "001", "010", "011"):
        summary_path = HERE / ("high_rank_sum_moments_" + dots + ".json")
        summary = json.loads(summary_path.read_text())
        compressed = (HERE / summary["full_moment_audit"]).read_bytes()
        raw = gzip.decompress(compressed)
        assert hashlib.sha256(compressed).hexdigest() == summary["compressed_sha256"]
        assert hashlib.sha256(raw).hexdigest() == summary["uncompressed_sha256"]
        audit = json.loads(raw)
        raw_polynomial = json.loads(gzip.decompress((HERE / (
            "high_rank_sum_fbarlambda2_" + dots + "_polynomial.json.gz")).read_bytes()))
        graph_keys = {(json.dumps(graph["key"], sort_keys=True), graph["multiplicity"])
                      for graph in raw_polynomial["original_graph_records"]}
        moment_keys = {(json.dumps(graph["original_graph_key"], sort_keys=True), graph["original_multiplicity"])
                       for graph in audit["original_graph_moment_records"]}
        assert graph_keys == moment_keys and len(graph_keys) == 51
        summed = defaultdict(lambda: sp.S.Zero)
        tensor_slots = set()
        input_tensors = 0
        nonzero_inputs = defaultdict(int)
        for graph in audit["original_graph_moment_records"]:
            for moment in graph["nonzero_moment_tensors"]:
                input_tensors += 1
                family = moment["moment_key"][0]
                assert family in ("E", "Delta0")
                key = json.dumps(moment["moment_key"], separators=(",", ":"))
                tensor_slots.add(key)
                present = False
                for row, values in enumerate(moment["complete_tensor"]):
                    for column, text in enumerate(values):
                        value = number(text)
                        if value:
                            present = True
                            nonzero_inputs[family] += 1
                            summed[(family, key, row, column)] += value
                assert present
        assert input_tensors == summary["individually_nonzero_graph_moment_tensors"]
        assert len(tensor_slots) == summary["summed_moment_slots"]
        zero = {family: all(value == 0 for key, value in summed.items() if key[0] == family)
                for family in ("E", "Delta0")}
        assert zero == {"E": True, "Delta0": True}
        assert nonzero_inputs["Delta0"] > 0
        assert not summary["proper_forests_included"]
        results[dots] = {"original_graphs_reassembled": len(graph_keys),
                         "nonzero_input_moment_tensors": input_tensors,
                         "summed_moment_slots": len(tensor_slots),
                         "separate_zero_families": zero,
                         "nonzero_individual_scalar_inputs_by_family": dict(nonzero_inputs),
                         "uncompressed_sha256": summary["uncompressed_sha256"]}
    return {"scope": "independent coefficientwise reaggregation of all original graph-moment records, prior to scalar integration, for the cubic mass-independent rank-three coefficient",
            "proper_forests_included": False,
            "all_four_dotted_assignments": results, "all_checks_pass": True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = certificate()
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if arguments.check:
        assert path.read_text() == output
    else:
        path.write_text(output)
    print(json.dumps({"all_checks_pass": True, "dotted_assignments": 4,
                      "each_raw_family_separately_zero": True}, sort_keys=True))
