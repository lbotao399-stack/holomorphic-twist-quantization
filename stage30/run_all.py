#!/usr/bin/env python3
"""Reproduce Stage 30 calculations in separate Python interpreters."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LANES = {
    "chiral-quadratic": ("chiral_quadratic.py",),
    "chiral-quartic": ("chiral_quartic.py",),
    "chiral-bulk-review": ("q3_chiral_review.py",),
    "chiral-massive-bulk": ("q3_massive_superpotential.py",),
    "auxiliary-two-loop": ("auxiliary_two_loop.py",),
    "auxiliary-two-loop-review": ("q3_auxiliary_review.py",),
    "chiral-two-loop-original-scalar-edge": ("chiral_two_loop_source.py",),
    "chiral-two-loop-fermion-edge-integral-review": ("chiral_fermion_edge_integral_review.py",),
    "chiral-two-loop-original-fermion-edges": ("chiral_two_loop_fermion_edges.py",),
    "source-pure-yukawa": ("chiral_source_yukawa.py",),
    "source-mixed-yukawa": ("chiral_source_mixed.py",),
    "source-mass-linear": ("q3_massive_source.py",),
    "source-local-output-census": ("chiral_source_scope.py",),
    "source-open-flavour": ("chiral_source_open.py",),
    "source-mixed-scalar-pair": ("chiral_scalar_pairs_mixed.py",),
    "source-chiral-scalar-pairs": ("chiral_scalar_pairs_chiral.py",),
    "source-completed-fermion-pair": ("chiral_completed_pair.py",),
    "source-completed-pair-mass-all-words": ("chiral_completed_pair_derivatives.py",),
    "source-chiral-auxiliary-pairs": ("chiral_auxiliary_pairs.py",),
    "source-chiral-auxiliary-all-words": ("chiral_auxiliary_derivatives.py",),
    "source-chiral-one-yukawa-derivative": ("q3_chiral_pair_derivative.py",),
    "source-chiral-laplacian-all-words": ("chiral_derivative_laplacian.py",),
    "source-chiral-remaining-bilinears": ("chiral_remaining_pairs.py",),
    "source-chiral-remaining-independent-review": ("chiral_remaining_pairs_review.py",),
    "source-gauge-auxiliary": ("q1_gauge_matter_source.py",),
    "source-gauge-brst": ("q1_gauge_matter_brst.py",),
    "bulk-gauge-auxiliary-ward": ("q1_gauge_matter_bulk.py",),
    "gauge-matter-generator-restoration": ("q1_gauge_matter_generator.py",),
    "gauge-matter-auxiliary-source-completion": ("q1_gauge_matter_auxiliary_completion.py",),
    "gauge-matter-bulk-normalization": ("q1_gauge_matter_bulk_normalization.py",),
    "gauge-matter-interacting-ward": ("q1_gauge_matter_interacting_ward.py",),
    "gauge-matter-abelian-interacting-brst": ("q1_gauge_matter_interacting_brst.py",),
    "source-yukawa-all-words": ("chiral_derivative_yukawa.py",),
    "source-mixed-mass-all-words": ("chiral_derivative_mixed_mass.py",),
    "source-derivative-independent-review": ("q3_derivative_source_review.py",),
    "two-loop-bulk-matching": ("q2_bulk_matching.py",),
    "two-loop-rigid-source-poles": ("q2_pair_rigid_poles.py",),
    "two-loop-derivative-pair-gate": ("q2_derivative_pair_gate.py",),
    "two-loop-finite-forests": ("q2_finite_forests_checks.py",),
    "two-loop-coloured-partner": ("q2_coloured_partner.py",),
    "open-output-metric-review": ("open_tensor_matching_review.py",),
    "finite-source-triangle-review": ("ordered_triangle_review.py",),
    "finite-source-triangle": ("q2_pair_triangle_finite.py",),
    "two-loop-open-source-pole": ("q2_outer_source_pole.py",),
    "two-loop-open-source-pole-review": ("q2_outer_source_pole_review.py",),
    "two-loop-open-partner-recovery": ("q2_open_partner_recovery.py",),
    "two-loop-open-antifield-contacts": ("q2_open_antifield_contacts.py",),
    "two-loop-open-breaking-verification": ("q2_open_breaking_checks.py",),
    "two-loop-open-tensor-independent-review": ("q3_q2_open_tensor_review.py",),
    "two-loop-massless-outer-independent-review": ("q3_q2_outer_integral.py",),
    "two-loop-source-cograph-independent-review": ("q3_q2_source_cograph.py",),
    "two-loop-open-massless-source": ("q2_open_physical_finite.py",),
    "two-loop-open-massless-source-p2-review": ("q3_q2_p2_finite.py",),
    "two-loop-open-massless-breaking": ("q2_open_massless_breaking_checks.py",),
    "two-loop-general-barred-ward": ("q2_general_barred_ward.py",),
    "two-loop-massless-boundary-review": ("q2_massless_boundary_review.py",),
    "three-loop-original-source": ("q3_source_selfenergy.py",),
    "three-loop-independent-review": ("q3_source_selfenergy_review.py",),
    "three-loop-original-matter-source": ("q3_matter_source_selfenergy.py",),
    "three-loop-original-mixed-source": ("q3_mixed_source_selfenergy.py",),
    "three-loop-matter-mixed-independent-review": ("q3_selfenergy_extension_review.py",),
}
FULL_LANES = {
    **{f"open-breaking-barlambda3-{dots}":
       ("q2_open_breaking_tensor.py", "--dots", dots)
       for dots in ("000", "001", "010", "011", "100", "101", "110", "111")},
    **{f"finite-forest-fbarlambda2-{dots}":
       ("q2_finite_forests.py", "--source", "fbarlambda2", "--dots", dots)
       for dots in ("000", "001", "010", "011")},
    **{f"finite-forest-barlambda3-{dots}":
       ("q2_finite_forests.py", "--source", "barlambda3", "--dots", dots)
       for dots in ("000", "001", "010", "011", "100", "101", "110", "111")},
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--lane", action="append",
                        choices=tuple(LANES)+tuple(FULL_LANES))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--report", type=Path,
                        help="write execution outcomes; not a physics certificate")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    selected = args.lane or list(LANES)+(list(FULL_LANES) if args.full else [])
    commands = {**LANES, **FULL_LANES}

    def run(lane):
        script, *parameters = commands[lane]
        command = [sys.executable, str(HERE/script), *parameters]
        if args.check:
            command.append("--check")
        result = subprocess.run(command, cwd=ROOT, text=True,
                                capture_output=True)
        return lane, command, result

    outcomes = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = {}
        for lane in selected:
            print(f"RUN {lane}", flush=True)
            futures[executor.submit(run, lane)] = lane
        for future in as_completed(futures):
            lane, command, result = future.result()
            print(f"{'PASS' if result.returncode == 0 else 'FAIL'} {lane}",
                  flush=True)
            if result.stdout:
                print(result.stdout, end="", flush=True)
            if result.stderr:
                print(result.stderr, end="", file=sys.stderr, flush=True)
            outcomes[lane] = {
                "command": [Path(command[0]).name, *[str(Path(x).relative_to(ROOT)) if x.startswith(str(ROOT)+"/") else x for x in command[1:]]],
                "exit_code": result.returncode,
                "stdout": result.stdout,
                "stderr": result.stderr,
            }
    report = {"stage": 30, "checked_recorded_certificates": args.check,
              "lanes": {lane: outcomes[lane] for lane in selected},
              "all_passed": all(outcomes[lane]["exit_code"] == 0 for lane in selected)}
    if args.report:
        args.report.write_text(json.dumps(report, indent=2)+"\n")
    print(f"{'PASS' if report['all_passed'] else 'FAIL'} {len(selected)} Stage 30 calculation lanes", flush=True)
    raise SystemExit(0 if report["all_passed"] else 1)


if __name__ == "__main__":
    main()
