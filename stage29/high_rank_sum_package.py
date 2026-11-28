#!/usr/bin/env python3
"""Deterministic full raw audit compression and a small exact summary."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCOPE = "complete raw original source-family mass-independent cubic local Taylor rank-three coefficient"


def package(check=False):
    packets = {}
    for dots in ("000", "001", "010", "011"):
        plain = HERE / ("high_rank_sum_fbarlambda2_" + dots + "_polynomial.json")
        zipped = plain.with_suffix(".json.gz")
        if plain.exists():
            result = json.loads(plain.read_text())
        else:
            result = json.loads(gzip.decompress(zipped.read_bytes()))
        result["scope"] = SCOPE
        encoded = (json.dumps(result, indent=2, sort_keys=True) + "\n").encode()
        compressed = gzip.compress(encoded, mtime=0)
        if check:
            assert zipped.read_bytes() == compressed
        else:
            zipped.write_bytes(compressed)
        assert gzip.decompress(compressed) == encoded
        total_nonzero = {family: sum(value != "0" for row in rows
                                    for coefficient in row["coefficients"]
                                    for tensor_row in coefficient["tensor"] for value in tensor_row)
                         for family, rows in result["raw_family_totals"].items()}
        assert total_nonzero == {"Delta0": 0, "E": 0}
        nonzero_graph_entries = sum(value != "0" for graph in result["original_graph_records"]
                                    for row in graph["result"] for coefficient in row["coefficients"]
                                    for tensor_row in coefficient["tensor"] for value in tensor_row)
        assert nonzero_graph_entries > 0
        other_state_capacity = sum(row["count"] for row in result["census"]["all_open_word_length_patterns"]
                                   if row["lengths"] == [4, 4])
        assert other_state_capacity == 8
        packets[dots] = {"compressed_full_audit": zipped.name,
                         "uncompressed_sha256": hashlib.sha256(encoded).hexdigest(),
                         "compressed_sha256": hashlib.sha256(compressed).hexdigest(),
                         "uncompressed_bytes": len(encoded), "compressed_bytes": len(compressed),
                         "exact_census": result["census"],
                         "nonzero_individual_graph_scalar_entries": nonzero_graph_entries,
                         "nonzero_summed_scalar_entries": total_nonzero,
                         "rank_four_capacity_outside_selected_rank_three_coefficient": other_state_capacity}
    summary = {"scope": SCOPE,
               "source": "f^A barlambda^B_dot_b barlambda^E_dot_e",
               "output": "original Lambda^C(p), V^D(v), every four-dimensional spinor/vector entry",
               "external_momentum_scope": "all eight independent barred components of p and v; original external hatted momenta are zero",
               "polynomial_degree": 3,
               "retained_auxiliary_mass_power": 0,
               "raw_separate_family_result": {"E": "0", "Delta0": "0"},
               "state_invariant_coefficient": "sum_(a,b,m)(s0^T C_hat Gamma_[a b m] s0)^2",
               "Laurent_scope": "every coefficient through epsilon^0, including double/simple poles, mass logarithms and zeta monomials",
               "proper_forests_included": False,
               "not_claimed": ["the full nonexceptional or nonlocal raw amplitude",
                               "lower Taylor degrees multiplied by auxiliary-mass powers",
                               "rank-four state-invariant coefficients",
                               "the prepared source result or the complete restored physical Q_2"],
               "all_four_dotted_assignments": packets,
               "all_checks_pass": True}
    path = HERE / "high_rank_sum_summary.json"
    text = json.dumps(summary, indent=2, sort_keys=True) + "\n"
    if check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = package(arguments.check)
    print(json.dumps({"all_checks_pass": True,
                      "full_audit_count": len(result["all_four_dotted_assignments"]),
                      "raw_family_zero": result["raw_separate_family_result"]}, sort_keys=True))
