"""Check the recorded outputs, with --graphs for the uncached W2 run."""
import argparse
import difflib
import os
import subprocess
import sys
from pathlib import Path
base=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument("--graphs",action="store_true")
opts=ap.parse_args()
env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
for stem in ("algebra","clifford","scalar","mixed_k","gram"):
    if stem=="mixed_k" and not opts.graphs:
        print("mixed_k.log used as input. Add --graphs to recompute it.")
        continue
    data=subprocess.check_output([sys.executable,str(base/(stem+".py"))],cwd=base,env=env,text=True)
    ref=(base/(stem+".log")).read_text()
    if data!=ref:
        print("".join(difflib.unified_diff(ref.splitlines(True),data.splitlines(True))))
        raise SystemExit(1)
    print(stem,"verified",flush=True)
