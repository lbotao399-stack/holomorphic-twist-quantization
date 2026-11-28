#!/usr/bin/env python3
"""Replay every Stage 26 certificate in an isolated interpreter.

--check additionally requires byte-identical committed outputs.
The scripts assert their mathematical conclusions; this runner does not
replace those assertions by output-string matching.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SCRIPTS = (
    "source_contact_jets",
    "superpotential_charge",
    "audit_contact_chains",
    "dr_matter_current",
    "superpotential_current_allocation",
    "dr_g3_tensors",
    "dr_g3_scope",
    "dr_g3_f_vertices",
    "dr_g3_f_scope",
    "audit_dr_g3",
    "audit_dr_g3_f",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    before = {}
    if args.check:
        for name in SCRIPTS:
            path = HERE / (name + ".json")
            if not path.is_file():
                raise SystemExit(f"Missing recorded output: {path.relative_to(ROOT)}")
            before[name] = path.read_bytes()
    for name in SCRIPTS:
        start = time.monotonic()
        print(f"\nRunning stage26/{name}.py", flush=True)
        subprocess.run([sys.executable, str(HERE / (name + ".py"))],
                       cwd=ROOT, check=True)
        path = HERE / (name + ".json")
        json.loads(path.read_text())
        if args.check and path.read_bytes() != before[name]:
            raise SystemExit(f"Non-reproducible recorded output: {path.relative_to(ROOT)}")
        print(f"Passed in {time.monotonic()-start:.1f} seconds", flush=True)
    print("\nAll Stage 26 certificates passed.", flush=True)
    if args.check:
        print("Every recorded JSON output reproduced byte for byte.", flush=True)
    for name in SCRIPTS:
        path = HERE / (name + ".json")
        print(hashlib.sha256(path.read_bytes()).hexdigest(), path.relative_to(ROOT))


if __name__ == "__main__":
    main()
