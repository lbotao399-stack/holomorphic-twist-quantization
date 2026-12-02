#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- one-vertex cut bubbles (2 -> 1 on X Y; f_{++}^{(2)} bubbles) for all 16 ordered pairs along
QGF_{t,0} and QGF_{1,t'}: numerators summed per output and colour component (su(2), R = 2+2+1).  A census entry
'graphs' counts the nonzero component numerators before summation; 'nonzero_after_sum' those surviving the sum.
Writes out/bubbles_census.json."""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_bubbles import *          # noqa
from c135_twosite import ColourData

CD = ColourData("su2_2+2+1")
ops = gauge_family_ops(1)
out = {}
for fam in ("t", "tp"):
    E = BubbleEngine(family_op(fam, ops))
    for X in BPS:
        for Y in BPS:
            r = two_to_one(E, X, Y)
            out[f"{fam} 2->1 ({X},{Y})"] = {"graphs": len(r), "nonzero_after_sum": len(numeric_sum(r, CD, None))}
    for X in BPS:
        for slot in ("Y", "X"):
            r = f2_bubbles(E, X, slot)
            out[f"{fam} f2 bubbles, X={X}, f^(2) in slot {slot}"] = {"graphs": len(r),
                                                                    "nonzero_after_sum": len(numeric_sum(r, CD, None))}
tot = sum(v["graphs"] for v in out.values())
# positive control: the non-BPS bilinear phibar phi has two 2->1 bubbles (cut at phibar / at phi) that cancel
Ec = BubbleEngine(QGF_cov(1))
rc = Ec.bubble(["phib", "phi"], Poly.const(1), ["x", "y"], None, 0, 1)
out["_control phibar phi (Q_std)"] = {"graphs": len(rc), "nonzero_after_sum": len(numeric_sum(rc, CD, None)),
                                     "values": {str(k[0]) + " " + k[3]: str(list(v.values())[0]) for k, v in rc.items()}}
out["_summary"] = f"{tot} nonzero bubble numerators in all {len(out)} classes"
print(out["_summary"])
(HERE / "out" / "bubbles_census.json").write_text(json.dumps(out, indent=1))
