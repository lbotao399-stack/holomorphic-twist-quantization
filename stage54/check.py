"""Run the cut identities, and the unchanged Stage 42 and 43 operator tests."""

import difflib
import os
from pathlib import Path
import subprocess
import sys

if sys.flags.optimize:
    raise SystemExit("Run without -O to execute all assertions")
here = Path(__file__).resolve().parent
root = here.parent
env = dict(
    os.environ,
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONOPTIMIZE="0",
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    PYTHONHASHSEED="0",
)
env.pop("PYTHONPATH", None)
for loc, stem in (
    (root / "stage42" / "eft", "check_period"),
    (root / "stage42" / "eft", "check_charge"),
    (root / "stage43" / "tests", "check_derivative"),
    (here, "network"),
    (here, "moments"),
    (here, "lines"),
):
    expected = (loc / (stem.removeprefix("check_") + ".log")).read_text()
    actual = subprocess.check_output(
        [sys.executable, "-Werror", stem + ".py"], cwd=loc, text=True, env=env
    )
    if actual != expected:
        print(
            "".join(
                difflib.unified_diff(expected.splitlines(True), actual.splitlines(True))
            )
        )
        raise SystemExit(1)
    print(stem, "verified", flush=True)
