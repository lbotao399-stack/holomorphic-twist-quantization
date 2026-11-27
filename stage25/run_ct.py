#!/usr/bin/env python3
"""Stage 25: MS-bar singular counterterms of the composite operators in BMHV DR (one loop),
    delta O_sing = - pole part of [O].Gamma^(1),   O at Phi^dd = 0 (field part),
in every channel allowed by power counting at order g^2 (two external fields) and g (one field).
The pole is the n^0 coefficient of R(n) (units 1/(16 pi^2 eps)); BMHV: the hat parts give no pole (n^0 only).
Writes stage25/out/ct_<op>_<channel>.json in the run_s1 format (part "O").
"""
import itertools, json, sys, time
from pathlib import Path
import bmhv as B
import model as MD
import run_s1 as RS

OUT = Path(__file__).resolve().parent / "out"
CH = {
    "ff": [("g2_VV", [("V", 0, "C"), ("V", 1, "D")], 2), ("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2),
           ("g2_ccb", [("c", 0, "C"), ("cb", 1, "D")], 2), ("g1_V", [("V", 0, "C")], 1)],
    "flb": [("g2_VL", [("V", 0, "C"), ("L", 1, "D")], 2), ("g1_L", [("L", 0, "C")], 1)],
}


def run(op):
    spec = RS.operators()[op]
    chans = CH["ff"] if op == "ff" else CH["flb"]
    for cname, ext, order in chans:
        t0 = time.time()
        eng = B.Engine(n_ext=len(ext), emax=3 if order == 1 else 2)
        ring = B.Ring(MD.Model, eng)
        acc = {}
        for seq in RS.sequences(order, False):
            res = ring.run(spec["O"], seq, ext, order=order)
            for ck, d in res.items():
                for ee, dd in d.items():
                    for npow, arr in dd.items():
                        slot = acc.setdefault(ck, {}).setdefault(ee, {})
                        slot[npow] = slot.get(npow, 0) + arr
        js = RS.tojson(acc)
        json.dump(dict(op=op, channel=cname, externals=ext, order=order, results={"O": js}),
                  open(OUT / f"ct_{op}_{cname}.json", "w"), indent=0)
        print(op, cname, "%.1fs" % (time.time() - t0), len(js), "colour structures", flush=True)


if __name__ == "__main__":
    for op in sys.argv[1:] or ["ff", "flb0", "flb1"]:
        run(op)
