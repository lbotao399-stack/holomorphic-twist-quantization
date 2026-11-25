"""Stage 21: control for w_loops3.py -- the same triangle contraction with the W vertex at w1 replaced by the
terms of the full vertex that contain phib_1^+ (the BRST vertex phib^+[phib, c] of flavour 1): must be non-zero."""
from common3 import *
import json, time
t0 = time.time()
cp, ok = solve_couplings()
ds = split3()
e1, e2, a = MOM[0], MOM[1], MOM[2]
e3 = neg4(add4(e1, e2)); c = neg4(add4(e1, a)); b = add4(a, neg4(e2))
md, S = make({e1: (1, 2), e2: (2, 3), e3: (3, 1), a: (2, 4), b: (3, 4), c: (4, 1)})
PB = ALLNAMES.index("phib_1^+")
w1 = {mo: cf for mo, cf in vertex(md, S, [e1, a, c], cp, Fr(1), Fr(1)).items() if any(g % NP == PB for g in mo)}
w2 = vertex(md, S, [e2, neg4(a), b], cp, Fr(1), Fr(1))
w3 = vertex(md, S, [e3, neg4(b), neg4(c)], cp, Fr(1), Fr(1))
Ls = {"split": lambda q: line_op(md, S, ds, q, "Gsplit"), "heat": lambda q: heat_line(md, S, q)}
out = {}
for ltag, (la, lb, lc) in {"split x3": ("split",) * 3, "heat on a": ("heat", "split", "split")}.items():
    P12 = clean(Ls[la](a)(S.mul(w1, w2)))
    r = clean(Ls[lb](b)(Ls[lc](c)(S.mul(P12, w3)))) if P12 else {}
    out[ltag] = {"w1 terms": len(w1), "output terms": len(r), "charges": sorted({charge(mo) for mo in r}), "leg types": names(md, r)[:5]}
    print(ltag, out[ltag], f"[{time.time() - t0:.0f}s]", flush=True)
json.dump(out, open(os.path.join(OUTDIR, "w_loops3_control.json"), "w"), indent=1, default=str)
