#!/usr/bin/env python3
"""Run q2_fan.py on all words in parallel; one JSON per word in stage24/out/q2fan_<word>.json (n = 2, 64 words) or
stage24/out/q2fan1_<word>.json (n = 1, 16 pairs: the normalization).   Usage: python3 stage24/run_q2_fan.py [n]"""
import itertools, json, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
OUT = ROOT / "stage24" / "out"


N = int(sys.argv[1]) if len(sys.argv) > 1 else 2
PREFIX = "q2fan" if N == 2 else f"q2fan{N}"


def job(word, fans=None):
    import q2_fan as F
    t0 = time.time()
    r = F.run_word(N, word, fans=fans)
    rec = {"word": r["word"], "odd_source_eta": r["odd_source_eta"], "seconds": None, "per_config": []}
    for pc in r["per_config"]:
        rec["per_config"].append({f"{key} {marked}": {" ".join(k): str(v) for k, v in C.items()} for (key, marked), C in pc.items()})
    rec["seconds"] = round(time.time() - t0, 1)
    json.dump(rec, open(OUT / f"{PREFIX}_{'_'.join(word)}.json", "w"), indent=1)
    return r["word"], rec["seconds"]


if __name__ == "__main__":
    words = [w for w in itertools.product(["c", "b", "g", "be"], repeat=N + 1)
             if not (OUT / f"{PREFIX}_{'_'.join(w)}.json").exists()]
    with ProcessPoolExecutor(max_workers=12) as ex:
        for w, s in ex.map(job, words):
            print(w, s, flush=True)
