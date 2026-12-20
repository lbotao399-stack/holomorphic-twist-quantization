"""Rebuild the lifts and both certificates from the Stage 50 BMHV tensors."""

import difflib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
if sys.flags.optimize:
    raise SystemExit("Run without -O to execute all assertions")


def check(stem, *args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONOPTIMIZE="0")
    env.pop("PYTHONPATH", None)
    actual = subprocess.check_output(
        [sys.executable, "-Werror", str(here / (stem + ".py")), *args],
        text=True,
        env=env,
        cwd=here,
    )
    expected = (here / (stem + ".log")).read_text()
    if actual != expected:
        print(
            "".join(
                difflib.unified_diff(expected.splitlines(True), actual.splitlines(True))
            )
        )
        raise SystemExit(1)
    print(stem, "verified", flush=True)


with TemporaryDirectory() as directory:
    temp = Path(directory) / "answers.json"
    check("paired")
    check("exception", temp)
    check("certificate", temp)
    check("rank")
