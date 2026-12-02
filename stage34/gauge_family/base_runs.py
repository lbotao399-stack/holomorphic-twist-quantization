#!/usr/bin/env python3
"""Standard-gauge (sigma = 1) base runs for derivative patterns not computed in stage31 (gaugino pairs
lambdabar = -1/2 D_+ c), with the unchanged stage31 scripts; outputs are redirected to stage34/gauge_family/out
with the stage31 file names (op_*.json, s0ct_*.json).
Usage: python3 base_runs.py op|s0 X dX Y dY theory"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "stage31" / "oneloop"))
import ol_engine  # noqa: E402
import step13_operator, step13_s0ct  # noqa: E402

OUT = HERE / "out" / "base"
OUT.mkdir(parents=True, exist_ok=True)
step13_operator.OUT = OUT
step13_s0ct.OUT = OUT

if __name__ == "__main__":
    which, X, dX, Y, dY, theory = sys.argv[1:7]
    dX = "" if dX == "-" else dX
    dY = "" if dY == "-" else dY
    if which == "op":
        step13_operator.run(X, dX, Y, dY, theory, True)
    else:
        step13_s0ct.run(X, dX, Y, dY, theory)
