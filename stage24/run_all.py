#!/usr/bin/env python3
"""Run q1_pairs.run on all unordered letter pairs and all holomorphic derivative patterns of total order <= MAXORD.
Usage: python3 stage24/run_all.py [MAXORD] [WORKERS] [pair filter, e.g. g-be]"""
from pathlib import Path
import itertools, json, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "stage24" / "out"
LET = ["c", "b", "g", "be"]


def patterns(maxord):
    def words(n):
        return ["".join(w) for w in itertools.combinations_with_replacement("12", n)]
    out = []
    for total in range(maxord + 1):
        for nx in range(total + 1):
            for wx in words(nx):
                for wy in words(total - nx):
                    out.append((wx, wy))
    return out


def job(args):
    X, Y, dX, dY = args
    sys.path.insert(0, str(ROOT / "stage24"))
    import q1_pairs as QP
    name = OUT / f"q1_{X}{dX}_{Y}{dY}.json"
    if name.exists():
        return str(name), "cached"
    res = QP.run(X, Y, dX, dY)
    json.dump(res, open(name, "w"), indent=1)
    return str(name), res["seconds"]


if __name__ == "__main__":
    maxord = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    filt = sys.argv[3] if len(sys.argv) > 3 else None
    pairs = [(X, Y) for i, X in enumerate(LET) for Y in LET[i:]]
    if filt:
        pairs = [tuple(filt.split("-"))]
    tasks = [(X, Y, dX, dY) for (X, Y) in pairs for (dX, dY) in patterns(maxord)]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(job, t): t for t in tasks}
        for k, f in enumerate(as_completed(futs)):
            try:
                print(k + 1, len(tasks), *f.result(), round(time.time() - t0), flush=True)
            except Exception as e:
                print("FAILED", futs[f], repr(e), flush=True)
