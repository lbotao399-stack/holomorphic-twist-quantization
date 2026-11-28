#!/usr/bin/env python3
"""Regenerate Stage28 exact certificates in fresh Python interpreters.

--check compares every generated certificate byte for byte with the recorded
version and restores the recorded files even when a calculation fails.
The derivative lane has its own complete raw-graph reproduction driver.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LANES = {
    "recovery": ["recovery_clifford.py", "recovery_recursion.py", "finite_normalization.py",
                 "chiral_hat_state.py", "recovery_two_chains.py", "chiral_regular_module.py",
                 "chiral_many_chains.py"],
    "chiral": ["chiral_konishi.py", "chiral_recovery.py", "chiral_scope.py",
               "chiral_open_colour.py", "chiral_generalized.py", "chiral_generalized_source_review.py"],
    "two-loop": ["two_loop_masters.py", "two_loop_census.py", "two_loop_delta.py",
                 "two_loop_primitive.py", "two_loop_source_forest.py", "chiral_open_selfenergy.py",
                 "chiral_open_gauge.py", "chiral_forest_audit.py", "forest_taylor.py",
                 "derivative_q2_ansatz.py", "two_loop_bulk_forests.py",
                 "chiral_source_forest_review.py", "chiral_finite_bulk.py",
                 "two_loop_delta_counterterms.py", "chiral_delta_review.py",
                 "two_loop_source_low_order.py", "chiral_source_matching.py",
                 "two_loop_remaining_obstruction.py", "two_loop_barlambda_pair_source.py"],
    "exact-two-loop": ["two_loop_exact_denominator.py", "two_loop_exact_canonical_review.py",
                       "two_loop_exact_one_loop.py", "two_loop_exact_run.py",
                       "two_loop_exact_symmetry", "two_loop_exact_orbits.py",
                       "two_loop_exact_reconstruct.py"],
    "mixed-two-loop": ["two_loop_mixed_run.py", "two_loop_mixed_canonical.py",
                       "two_loop_mixed_basis.py", "two_loop_mixed_hat_certificate.py",
                       "two_loop_mixed_chirality.py", "two_loop_mixed_one_loop.py",
                       "chiral_mixed_open_pole.py", "chiral_mixed_source_matching.py",
                       "two_loop_mixed_bulk_counterterms.py",
                       "two_loop_mixed_ordered_reproduce.py",
                       "two_loop_mixed_reconstruct.py",
                       "two_loop_mixed_reconstruction_review.py"],
    "derivatives": ["derivative_reproduce.py"],
}
SPECIAL_RUNS = {
    "two_loop_exact_run.py": {"output": "two_loop_exact_regression.json"},
    "two_loop_exact_symmetry": {"script": "two_loop_exact_run.py", "args": ["--symmetry"],
                                "output": "two_loop_exact_symmetry.json"},
    "two_loop_exact_orbits.py": {"args": ["--workers", "4"],
                                 "output": "two_loop_exact_all.json.gz", "delegated": True},
    "two_loop_exact_reconstruct.py": {"output": "two_loop_exact_coefficients.json"},
    "two_loop_mixed_run.py": {"output": "two_loop_mixed_census.json"},
    "two_loop_mixed_ordered_reproduce.py": {"args": ["--workers", "4"],
                                           "output": "two_loop_mixed_all.json.gz",
                                           "delegated": True},
    "two_loop_mixed_reconstruct.py": {"output": "two_loop_mixed_coefficients.json"},
}


def run_one(script, check):
    options = SPECIAL_RUNS.get(script, {})
    expected = HERE / options.get("output", str(Path(script).with_suffix(".json")))
    old = expected.read_bytes() if expected.exists() else None
    command = [sys.executable, str(HERE / options.get("script", script)), *options.get("args", [])]
    delegated = script == "derivative_reproduce.py" or options.get("delegated", False)
    if delegated and check:
        command.append("--check")
    print("RUN " + " ".join(command[1:]), flush=True)
    try:
        result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
        if result.returncode:
            print(result.stdout, end="", flush=True)
            print(result.stderr, end="", file=sys.stderr, flush=True)
            raise RuntimeError(f"{script} exited with status {result.returncode}")
        if not delegated:
            if not expected.exists():
                raise AssertionError(f"{script} did not create {expected.name}")
            if check and old is None:
                raise AssertionError(f"No recorded certificate: {expected.name}")
            if check and expected.read_bytes() != old:
                raise AssertionError(f"Certificate differs: {expected.name}")
        print("PASS " + script + (" (byte-identical)" if check else ""), flush=True)
        if delegated:
            print(result.stdout, end="", flush=True)
    finally:
        if check and not delegated and old is not None:
            expected.write_bytes(old)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--lane", choices=["all", *LANES], default="all")
    args = parser.parse_args()
    lanes = list(LANES) if args.lane == "all" else [args.lane]
    count = 0
    for lane in lanes:
        for script in LANES[lane]:
            run_one(script, args.check)
            count += 1
    print(f"Stage28: {count} programs/drivers passed across {len(lanes)} lanes.", flush=True)


if __name__ == "__main__":
    main()
