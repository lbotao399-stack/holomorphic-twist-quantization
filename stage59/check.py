"""Rerun the full-physical-component graphs and the source comparisons."""

from pathlib import Path
import os
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    PYTHONHASHSEED="5",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
)
for k in ("PYTHONOPTIMIZE", "PYTHONPATH"):
    env.pop(k, None)
for name in ("jets", "sector", "paired", "identity", "bulk", "matter", "source_map"):
    log = subprocess.check_output(
        [sys.executable, name + ".py"], cwd=here, env=env, text=True
    )
    if log != (here / (name + ".log")).read_text():
        raise RuntimeError((name, "changed stdout", log[-500:]))
    print(name, "ok", flush=True)
