"""Chiral Majorana Ward identities before choosing a representation."""

import os
from pathlib import Path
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
for name in ("chiral", "defect", "transport", "pairing"):
    log = subprocess.check_output(
        [sys.executable, name + ".py"], text=True, env=env, cwd=here
    )
    assert log == (here / (name + ".log")).read_text(), (name, log)
    print(name, "ok", flush=True)
