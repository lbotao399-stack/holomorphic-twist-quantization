#!/usr/bin/env python3
"""Stage 31, two loops: scan every planar diagram (graphs.py) on the holomorphic plane at numerical momenta.

All momenta (loop and external) lie in the holomorphic plane spanned by b, c (p_{-a} = 0); the loop momenta are
generic points of that plane.  For each diagram, word, gauge and cut line the projected numerator class is computed
at the point and at the point scaled by 2 (all momenta): the ratio 16 = 2^4 checks that the numerator has total
momentum degree 4 (then the (2,2) part of the loop integral is the numerator at the saddle momenta, integ.py).
A diagram whose class vanishes at a generic holomorphic point for every cut contributes nothing to the 3 -> 2
projection.

Usage: python3 scan.py diagram_index[,..] word[;word..] [keys]    -> out/scan_d<i>.json
"""
from pathlib import Path
import json, sys, time
import sympy as sp
import graphs as GR
import covd_check as CV

OUT = Path(__file__).resolve().parent / "out"
OUT.mkdir(exist_ok=True)
B = CV.holo(sp.Rational(2, 3), sp.Rational(-5, 7))
C = CV.holo(sp.Rational(3, 4), sp.Rational(1, 5))
EPS_BC = sp.expand(CV.plus(B)[0] * CV.plus(C)[1] - CV.plus(B)[1] * CV.plus(C)[0])
SCALES = (1, 2)
TAG = ""
DOTS = None      # optional derivative patterns per letter, e.g. ('1', '', '12')
KAP = [(sp.Rational(3, 7), sp.Rational(-2, 5)), (sp.Rational(5, 11), sp.Rational(1, 3))]


def vec(x, y, s=1):
    return tuple(sp.expand(s * (x * b + y * c)) for b, c in zip(B, C))


def free_names(G):
    """two O-lines whose momenta are independent (the letters X0, X1 unless they share a vertex)"""
    tgt = {a[1]: b[0] for a, b in G["matching"] if a[0] == "O"} | {b[1]: a[0] for a, b in G["matching"] if b[0] == "O"}
    for pair in (("X0", "X1"), ("X0", "X2"), ("X1", "X2")):
        try:
            GR.route(G, {pair[0]: vec(*KAP[0]), pair[1]: vec(*KAP[1])}, vec(1, 0), vec(0, 1))
            return pair
        except Exception:
            continue
    raise RuntimeError("no free pair")


def run(idx, words, keys):
    diags = GR.all_diagrams()
    G, emb = diags[idx]
    pair = free_names(G)
    rec = {"diagram": GR.name(G), "index": idx, "free": pair, "eps(b,c)": str(EPS_BC), "rows": {}}
    t0 = time.time()
    grs = {}
    for s in SCALES:
        grs[s] = GR.Graph(G, emb, {pair[0]: vec(*KAP[0], s), pair[1]: vec(*KAP[1], s)}, vec(1, 0, s), vec(0, 1, s), keys=keys)
    print(GR.name(G), "setup", round(time.time() - t0), "s", flush=True)
    for word in words:
        for key in keys:
            for cut in grs[1].labels:
                t1 = time.time()
                vals = {}
                for s in SCALES:
                    gr = grs[s]
                    O, odd = gr.operator(word)
                    vals[s] = gr.cls(gr.amplitude(O, cut, key))
                ks = set(vals[1]) | set(vals[2])
                ratio = {}
                for pair in sorted(ks):
                    base, doubled = (sp.expand(vals[s].get(pair, 0)) for s in SCALES)
                    assert sp.expand(doubled-16*base) == 0, (idx,word,key,cut,pair,base,doubled)
                    ratio[" ".join(pair)] = str(sp.cancel(doubled/base)) if base else "0/0"
                row = {"class / eps(b,c)^2 (s=1)": {f"{a} {b}": str(sp.nsimplify(sp.expand(v / EPS_BC ** 2))) for (a, b), v in vals[1].items()},
                       "ratio s=2 / s=1": ratio, "seconds": round(time.time() - t1, 1), "odd": odd,
                       "sign (quartic: -1)": gr.sign}
                rec["rows"][f"{' '.join(word)} | {key} | cut {cut}"] = row
                print(" ".join(word), key, cut, row["class / eps(b,c)^2 (s=1)"], ratio, row["seconds"], "s", flush=True)
    json.dump(rec, open(OUT / f"scan{TAG}_d{idx}.json", "w"), indent=1)
    return rec


if __name__ == "__main__":
    idxs = [int(x) for x in sys.argv[1].split(",")]
    words = [tuple(w.split(",")) for w in sys.argv[2].split(";")]
    keys = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ("G0", "GS")
    for a in sys.argv:
        if a.startswith("--tag="):
            TAG = "_" + a.split("=", 1)[1]
    for i in idxs:
        run(i, words, keys)
