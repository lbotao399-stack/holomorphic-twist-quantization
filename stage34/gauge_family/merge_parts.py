#!/usr/bin/env python3
"""Sum the outputs of op_sigma.py run on disjoint sets of colour configurations (OPSIG_CONFIGS, OPSIG_TAG).
Every delta / 2to1 / per_variant entry is a sum over colour configurations, so the parts add.
Usage: python3 merge_parts.py out/bb_parts/opsig_b_b_matter_cfg*.json  -> out/opsig_b_b_matter.json"""
import json, sys
import sympy as sp
from sigma_engine import OUT, dump

LOC = {"I": sp.I, "sqrt": sp.sqrt}


def add_lists(lists):
    acc = {}
    for lst in lists:
        for e in lst:
            k = tuple(e["fields"])
            acc[k] = acc.get(k, 0) + sp.sympify(e["coefficient"], locals=LOC)
    return [{"fields": list(k), "coefficient": str(sp.expand(v))} for k, v in acc.items() if sp.expand(v) != 0]


parts = [json.load(open(p)) for p in sys.argv[1:]]
out = {k: v for k, v in parts[0].items() if not isinstance(v, list)}
keys = sorted({k for p in parts for k, v in p.items() if isinstance(v, list) and k not in ("pair", "sectors")})
for k in keys:
    out[k] = add_lists([p.get(k, []) for p in parts])
out["pair"], out["sectors"] = parts[0]["pair"], parts[0]["sectors"]
pv = {}
for p in parts:
    for k, d in p.get("per_variant", {}).items():
        for f, lst in d.items():
            pv.setdefault(k, {}).setdefault(f, []).append(lst)
out["per_variant"] = {k: {f: add_lists(ls) for f, ls in d.items()} for k, d in pv.items()}
nt = {}
for p in parts:
    for k, n in p.get("numerator_terms", {}).items():
        nt[k] = nt.get(k, 0) + n
out["numerator_terms"] = nt
out["seconds"] = sum(p.get("seconds", 0) for p in parts)
out["merged_from"] = sys.argv[1:]
X, dX, Y, dY = out["pair"]
dump(OUT / f"opsig_{X}{dX}_{Y}{dY}_{out['theory']}.json", out)
print("merged", len(parts), "parts;", {k: len(out[k]) for k in keys if out[k]})
