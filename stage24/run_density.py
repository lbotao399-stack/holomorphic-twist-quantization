#!/usr/bin/env python3
"""Run q1_density.run on ordered letter pairs and derivative patterns of total order <= MAXORD.
Usage: python3 stage24/run_density.py MAXORD WORKERS PAIRS   (PAIRS: comma list like g-be,be-g or 'light' / 'heavy' / 'all')"""
from pathlib import Path
import json, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "stage24" / "out"
sys.path.insert(0, str(ROOT / "stage24"))
from run_all import patterns
LET = ["c", "b", "g", "be"]


def job(args):
    X, Y, dX, dY = args
    sys.path.insert(0, str(ROOT / "stage24"))
    import q1_density as QD
    name = OUT / f"dens_{X}{dX}_{Y}{dY}.json"
    if name.exists():
        return str(name.name), "cached"
    r = QD.run(X, Y, dX, dY)
    json.dump(r, open(name, "w"), indent=1)
    return str(name.name), r["seconds"]


if __name__ == "__main__":
    maxord, workers, sel = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    allp = [(X, Y) for X in LET for Y in LET]
    if sel == "light":
        pairs = [p for p in allp if "b" not in p]
    elif sel == "heavy":
        pairs = [p for p in allp if "b" in p]
    elif sel == "all":
        pairs = allp
    else:
        pairs = [tuple(s.split("-")) for s in sel.split(",")]
    tasks = [(X, Y, dX, dY) for (X, Y) in pairs for (dX, dY) in patterns(maxord)]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(job, t): t for t in tasks}
        for k, f in enumerate(as_completed(futs)):
            try:
                print(k + 1, len(tasks), *f.result(), round(time.time() - t0), flush=True)
            except Exception as e:
                print("FAILED", futs[f], repr(e), flush=True)
