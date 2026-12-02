#!/usr/bin/env python3
"""Stage 36: merge the chunked (s_0 O)^CT runs (ch62_s0ct.py --spec S --ca K) into one s0ct_<G>_<tag>.json."""
import json, sys, glob
from pathlib import Path
import sympy as sp
HERE = Path(__file__).resolve().parent
gk, tag = sys.argv[1], sys.argv[2]
files = sorted(glob.glob(str(HERE / "out" / f"s0ct_{gk}_{tag}_chunk_*.json")))
assert len(files) == 8, files
LOC = {"I": sp.I, "sqrt": sp.sqrt, "g": sp.Symbol("g")}
out = None
acc = {}
for f in files:
    r = json.load(open(f))
    if out is None:
        out = {k: v for k, v in r.items()}
    for key in ("(s0O)_log(L/eps)_A_P", "(s0O)_1/eps_B_P", "(s0O)_1/eps^2_B2_P"):
        for e in r[key]:
            k = (key, tuple(e["fields"]))
            acc[k] = sp.expand(acc.get(k, 0) + sp.sympify(e["coefficient"], locals=LOC))
for key in ("(s0O)_log(L/eps)_A_P", "(s0O)_1/eps_B_P", "(s0O)_1/eps^2_B2_P"):
    out[key] = [{"fields": list(f), "coefficient": str(v)} for (k, f), v in acc.items() if k == key and v != 0]
out["merged from chunks"] = [Path(f).name for f in files]
(HERE / "out" / f"s0ct_{gk}_{tag}.json").write_text(json.dumps(out, indent=1) + "\n")
print("merged", len(files), {k: len(out[k]) for k in ("(s0O)_log(L/eps)_A_P", "(s0O)_1/eps_B_P", "(s0O)_1/eps^2_B2_P")})
