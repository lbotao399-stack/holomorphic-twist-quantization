"""Run each verification in a clean interpreter. No graph pickle is loaded."""
from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions for this calculation")
env = dict(os.environ,PYTHONHASHSEED="5",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
for k in ("PYTHONOPTIMIZE","PYTHONPATH"):
    env.pop(k,None)
for name,cmd in [
        ("vertices",["vertices.py"]),("angular",["angular.py"]),
        ("legacy",["compare.py"]),("all",["compare.py","--all"]),
        ("endpoints",["endpoints.py"])]:
    result = subprocess.check_output([sys.executable,*cmd],cwd=here,env=env,text=True)
    if result != (here/(name+".log")).read_text():
        raise RuntimeError((name,"stdout changed",result[-900:]))
    print(name,"ok",flush=True)
