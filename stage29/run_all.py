#!/usr/bin/env python3
"""Reproduce the Stage 29 dimensional calculations in fresh interpreters."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
LANES={
    "chiral-derivatives":("chiral_derivative.py",),
    "chiral-source-matching":("chiral_derivative_matching.py",),
    "ordinary-source":("source_pole.py",),
    "original-rank-three":("high_rank_kite.py",),
    "nested-forests":("nested_forests.py",),
    "rank-three-packaging":("high_rank_sum_package.py",),
    "rank-three-graph-review":("high_rank_sum_review.py",),
    "rank-three-moment-review":("high_rank_sum_moments_audit.py",),
    "chiral-higher-matching":("chiral_derivative_higher.py",),
    "chiral-higher-formula-review":("chiral_derivative_higher_review.py",),
    "chiral-all-word-density":("chiral_derivative_higher_density.py",),
    "chiral-all-word-review":("chiral_derivative_higher_density_review.py",),
    "strict-forest-boundaries":("high_rank_forests_boundary.py",),
    "strict-forest-checks":("high_rank_forests_checks.py",),
    "strict-forest-review":("high_rank_forests_review.py",),
    "rank-four-chirality":("high_rank_four.py",),
    "three-gaugino-boundaries":("high_rank_gaugino.py","--boundary"),
    "three-gaugino-forests":("high_rank_gaugino_checks.py",),
    "three-gaugino-chirality":("high_rank_gaugino_census.py",),
}
FULL_LANES={
    **{f"rank-three-polynomial-{dots}":("high_rank_sum.py","--polynomial","--dots",dots)
       for dots in ("000","001","010","011")},
    **{f"rank-three-moments-{dots}":("high_rank_sum_moments.py","--dots",dots)
       for dots in ("000","001","010","011")},
    **{f"strict-forest-polynomial-{dots}":("high_rank_forests.py","--polynomial","--dots",dots)
       for dots in ("000","001","010","011")},
    **{f"three-gaugino-polynomial-{dots}":("high_rank_gaugino.py","--dots",dots)
       for dots in ("000","001","010","011","100","101","110","111")},
}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--full",action="store_true",help="also regenerate every complete raw graph and moment audit")
    parser.add_argument("--lane",choices=tuple(LANES)+tuple(FULL_LANES))
    args=parser.parse_args()
    selected=[args.lane] if args.lane else list(LANES)+(list(FULL_LANES) if args.full else [])
    commands={**LANES,**FULL_LANES}
    for lane in selected:
        script,*parameters=commands[lane]
        command=[sys.executable,str(HERE/script),*parameters]
        if args.check:
            command.append("--check")
        print(f"RUN {lane}",flush=True)
        result=subprocess.run(command,cwd=ROOT,text=True,capture_output=True)
        if result.returncode:
            print(result.stdout,end="")
            print(result.stderr,end="",file=sys.stderr)
            raise SystemExit(result.returncode)
        print(result.stdout,end="",flush=True)
        print(f"PASS {lane}"+("; recorded certificate reproduced" if args.check else ""),flush=True)
    print(f"PASS {len(selected)} Stage 29 calculation lanes",flush=True)


if __name__=="__main__":
    main()
