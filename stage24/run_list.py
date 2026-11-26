#!/usr/bin/env python3
"""Run q1_pairs patterns given on the command line as X:Y:dX:dY (empty dX/dY allowed), in parallel."""
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_all import job

if __name__ == "__main__":
    tasks = [tuple(a.split(":")) for a in sys.argv[1:]]
    with ProcessPoolExecutor(max_workers=len(tasks)) as ex:
        futs = {ex.submit(job, t): t for t in tasks}
        for f in as_completed(futs):
            try:
                print(*f.result(), flush=True)
            except Exception as e:
                print("FAILED", futs[f], repr(e), flush=True)
