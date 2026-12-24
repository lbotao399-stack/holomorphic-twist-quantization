#!/usr/bin/env python3
"""Materialize the pinned calculation layout in a separate directory."""
import argparse
import json
from pathlib import Path
from shutil import copyfile
here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("destination", type=Path, help="new, empty directory for the replay")
args=parser.parse_args()
dest=args.destination.resolve()
root=here.parents[1]
sources=json.loads((here/"bmhv-g2-fields-replay-map.json").read_text())
if dest.exists() and (not dest.is_dir() or any(dest.iterdir())):
    raise SystemExit("The destination must be new or empty.")
for dst, src in sources.items():
    a, b=root/src, dest/dst
    b.parent.mkdir(parents=True,exist_ok=True)
    copyfile(a,b)
print(dest/"stage36/ch3_2_3_5/check-bb-g2-fields-angular.py")
