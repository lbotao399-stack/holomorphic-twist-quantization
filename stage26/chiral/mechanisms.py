#!/usr/bin/env python3
"""Stage 26 (chiral): which mechanism carries the class of each family (general model, sterile scheme).
For each family and part (E = [E_O], DS = [Delta_SUSY x O], DB = [Delta_BRST x O], *_mix with one Feynman mixing),
the size of that part's contribution (summed over output channels, ghost and gaugino representatives) relative to the
full class, network by network, at one random point.  Output: mechanisms_gen.json."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import ntaylor as NT
import nall as NA

PARTS = ("E", "DS", "DB", "DB_mix", "E_mix", "DS_mix")
orig = NT.load_channel
rng = np.random.default_rng(21)
mom = [complex(*rng.normal(size=2)) for _ in range(4)]
th = [complex(*rng.normal(size=2)) for _ in range(4)]
out = {}
for name, (X, Y, chans) in NT.fams("P").items():
    chans = NT.with_ghost_channels(chans)
    per = {}
    for part in PARTS:
        def only(model, X_, Y_, code, part=part):
            d = orig(model, X_, Y_, code)
            return dict(d, results={part: d["results"][part]})
        NA.NT.load_channel = only
        acc = NA.dr_side("gen", X, Y, chans, th, mom)
        per[part] = {f"{bk}|{lk}": v for bk, d in acc.items() for lk, v in d.items() if abs(v) > 1e-12}
    NA.NT.load_channel = orig
    keys = set().union(*[set(p) for p in per.values()])
    tot = {k: sum(per[p].get(k, 0) for p in PARTS) for k in keys}
    share = {p: max([abs(per[p].get(k, 0)) / abs(tot[k]) for k in keys if abs(tot[k]) > 1e-12] or [0.0]) for p in PARTS}
    out[name] = {p: round(float(s), 6) for p, s in share.items()}
    print(f"{name:16s}", "  ".join(f"{p}:{s:.3f}" for p, s in out[name].items()), flush=True)
json.dump(out, open(HERE / "mechanisms_gen.json", "w"), indent=1)
