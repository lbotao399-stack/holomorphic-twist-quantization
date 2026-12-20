"""Regenerate all exact logs. No network, cache, or external project required."""
from pathlib import Path
import difflib
import os
import subprocess
import sys

here=Path(__file__).resolve().parent
if sys.flags.optimize: raise SystemExit("Run without -O to execute all assertions")
env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",PYTHONOPTIMIZE="0",OMP_NUM_THREADS="1",
         OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1")
for name in ("spin","jets","null","symbols","torsion","cut_signs","triangle","check_fans","pages","all_powers"):
    expect=(here/(name+".log")).read_text()
    result=subprocess.check_output([sys.executable,"-Werror",str(here/(name+".py"))],
                                   env=env,cwd=here,text=True)
    if result!=expect:
        print(''.join(difflib.unified_diff(expect.splitlines(True),result.splitlines(True))))
        raise SystemExit(1)
    print(name,"verified",flush=True)
