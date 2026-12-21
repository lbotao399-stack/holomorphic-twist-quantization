"""Recompute the homogeneous ordinary BMHV projection from the original BMHV action."""

from pathlib import Path
import difflib
import os
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled")
here = Path(__file__).resolve().parent
env = dict(os.environ, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
env.pop("PYTHONPATH", None)
env.pop("PYTHONOPTIMIZE", None)
for stem in ("selection", "compare", "square"):
    got = subprocess.check_output(
        [sys.executable, "-Werror", stem + ".py"], cwd=here, env=env, text=True
    )
    saved = (here / (stem + ".log")).read_text()
    if got != saved:
        print(
            "".join(difflib.unified_diff(saved.splitlines(True), got.splitlines(True)))
        )
        raise SystemExit(1)
    print(stem, len(got.splitlines()), "lines matched", flush=True)
