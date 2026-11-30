#!/usr/bin/env python3
"""Stage 31, two loops: momentum degree of the full numerator, off the holomorphic plane.

At generic real momenta (q2_fan configuration 0: k0, k1 on two O-lines, p1 generic, p2 fixed by k2) the projected
class W is computed at the point and with every momentum scaled by 2; W(2.) = 16 W(.) for every entry means the
numerator (all components, G0 included) is homogeneous of degree 4 in the momenta, so that on the holomorphic plane
the (2,2) part of the loop integral is the numerator at the saddle (integ.py, no Wick pairings survive).
Usage: python3 scan_generic.py diagram_index[,..] word[;word..] [keys]   -> out/generic_d<i>.json
"""
from pathlib import Path
from fractions import Fraction as Fr
import json, sys, time
import sympy as sp
import graphs as GR
import scan as SC
import q2_fan as Q2F

OUT = Path(__file__).resolve().parent / "out"


def run(idx, words, keys):
    G, emb = GR.all_diagrams()[idx]
    pair = SC.free_names(G)
    k0, k1, k2, p1 = Q2F.CONFIGS[0]
    p2 = tuple(-a + b + c + d for a, b, c, d in zip(p1, k0, k1, k2))
    grs = {}
    for s in (1, 2):
        sc = lambda v: tuple(Fr(s) * x for x in v)
        grs[s] = GR.Graph(G, emb, {pair[0]: sc(k0), pair[1]: sc(k1)}, sc(p1), sc(p2), keys=keys)
    rec = {"diagram": GR.name(G), "index": idx, "rows": {}}
    for word in words:
        for key in keys:
            for cut in grs[1].labels:
                t1 = time.time()
                W = {}
                for s in (1, 2):
                    O, odd = grs[s].operator(word)
                    W[s] = grs[s].cls(grs[s].amplitude(O, cut, key))
                ks = set(W[1]) | set(W[2])
                ratio = {f"{a} {b}": (str(sp.nsimplify(sp.expand(W[2].get((a, b), 0) / W[1][(a, b)]))) if W[1].get((a, b), 0) != 0
                                      else ("0/0" if W[2].get((a, b), 0) == 0 else "x/0")) for (a, b) in ks}
                rec["rows"][f"{' '.join(word)} | {key} | cut {cut}"] = {"ratio W(2p)/W(p)": ratio, "nonzero": bool(W[1]),
                                                                       "seconds": round(time.time() - t1, 1)}
                print(" ".join(word), key, cut, ratio, round(time.time() - t1, 1), "s", flush=True)
                json.dump(rec, open(OUT / f"generic_d{idx}.json", "w"), indent=1)


if __name__ == "__main__":
    idxs = [int(x) for x in sys.argv[1].split(",")]
    words = [tuple(w.split(",")) for w in sys.argv[2].split(";")]
    keys = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ("G0",)
    for i in idxs:
        run(i, words, keys)
