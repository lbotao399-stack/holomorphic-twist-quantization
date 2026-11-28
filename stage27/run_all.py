#!/usr/bin/env python3
"""Replay all Stage 27 certificates in isolated Python interpreters.

With --check, require each complete recorded JSON output to reproduce
byte for byte.  Every script also runs its own exact mathematical gates.
The conditional N=4 certificate is included without awarding F2 credit.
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
    "flavour_matching",
    "all_source_homotopy",
    "all_source_contacts",
    "all_source_coherence",
    "matter_konishi_residue",
    "matter_wick_replay",
    "matter_konishi_scope",
    "matter_konishi_compare",
    "adjoint_reflection",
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
        print(f"\nRunning stage27/{name}.py", flush=True)
        subprocess.run([sys.executable, str(HERE / (name + ".py"))],
                       cwd=ROOT, check=True)
        path = HERE / (name + ".json")
        json.loads(path.read_text())
        if args.check and path.read_bytes() != before[name]:
            raise SystemExit(f"Non-reproducible recorded output: {path.relative_to(ROOT)}")
        print(f"Passed in {time.monotonic()-start:.1f} seconds", flush=True)
    print("\nAll nine Stage 27 certificates passed.", flush=True)
    if args.check:
        print("Every complete JSON output reproduced byte for byte.", flush=True)
    for name in SCRIPTS:
        path = HERE / (name + ".json")
        print(hashlib.sha256(path.read_bytes()).hexdigest(), path.relative_to(ROOT))


if __name__ == "__main__":
    main()
