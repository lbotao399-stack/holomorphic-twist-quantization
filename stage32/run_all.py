#!/usr/bin/env python3
"""Verify the five Stage 32 calculation packets in fresh interpreters."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LANES = {
    "linear-antifield-normalization": "chiral_antifield_normalization.py",
    "auxiliary-source-current": "physical_current_source_audit.py",
    "first-covariant-connection": "covariant_derivative_connection.py",
    "connection-bubble-moments": "connection_bubble_moments.py",
    "all-ordered-connection-words": "covariant_derivative_connection_words.py",
}


def execute(item):
    name, script = item
    result = subprocess.run([sys.executable, str(HERE / script), "--check"],
                            cwd=HERE.parent, text=True, capture_output=True)
    return {"lane": name, "script": script, "exit_code": result.returncode,
            "stdout": result.stdout, "stderr": result.stderr}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true",
                        help="All lanes compare existing certificates without regeneration.")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--lane", choices=tuple(LANES))
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    items = [(args.lane, LANES[args.lane])] if args.lane else list(LANES.items())
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        results = list(executor.map(execute, items))
    for result in results:
        print(json.dumps(result), flush=True)
    failures = [result["lane"] for result in results if result["exit_code"]]
    print(json.dumps({"all_pass": not failures, "lanes_checked": len(results),
                      "failed_lanes": failures}), flush=True)
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
