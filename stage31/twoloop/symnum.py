#!/usr/bin/env python3
"""Stage 31, two loops: the projected numerator of a diagram on the holomorphic plane as an exact polynomial in the
loop-momentum coordinates.

p1 = b, p2 = c (holomorphic, scan.B, scan.C); the two prescribed O-lines carry k = kap1 b + kap2 c and
l = ell1 b + ell2 c with kap, ell exact ring variables (slots q0..q3).  The engine (graphs.py) then returns the class
as a polynomial in kap, ell; on the holomorphic plane it is proportional to eps(b,c)^2 (SU(2) invariance), and the
quotient is stored.  Usage: python3 symnum.py diagram_index word[;word..] [keys] [cuts]  -> out/sym_d<i>.json
"""
from pathlib import Path
import json, sys, time
import sympy as sp
import graphs as GR
import scan as SC
import ring

OUT = Path(__file__).resolve().parent / "out"
K1, K2, L1, L2 = ring.BASE[0:4]


def vsym(x, y):
    return tuple(sp.expand(x * b + y * c) for b, c in zip(SC.B, SC.C))


def run(idx, words, keys, cuts=None):
    G, emb = GR.all_diagrams()[idx]
    pair = SC.free_names(G)
    t0 = time.time()
    gr = GR.Graph(G, emb, {pair[0]: vsym(K1, K2), pair[1]: vsym(L1, L2)}, SC.vec(1, 0), SC.vec(0, 1), keys=keys)
    print(GR.name(G), "symbolic setup", round(time.time() - t0), "s", flush=True)
    path = OUT / f"sym_d{idx}.json"
    rec = json.load(open(path)) if path.exists() else {"diagram": GR.name(G), "index": idx, "free": pair,
                                                         "lines": [[lab, list(a), list(b)] for lab, a, b in gr.md.lines],
                                                         "rows": {}}
    for word in words:
        for key in keys:
            for cut in (cuts or gr.labels):
                tag = f"{' '.join(word)} | {key} | cut {cut}"
                if tag in rec["rows"]:
                    continue
                t1 = time.time()
                O, odd = gr.operator(word)
                W = gr.cls(gr.amplitude(O, cut, key))
                Nq = {f"{a} {b}": str(sp.expand(v / SC.EPS_BC ** 2)) for (a, b), v in W.items()}
                rec["rows"][tag] = {"N / eps(b,c)^2": Nq, "odd": odd, "sign (quartic: -1)": gr.sign,
                                    "seconds": round(time.time() - t1, 1)}
                print(tag, {k: v[:120] for k, v in Nq.items()}, round(time.time() - t1, 1), "s", flush=True)
                json.dump(rec, open(path, "w"), indent=1)
    return rec


if __name__ == "__main__":
    idx = int(sys.argv[1])
    words = [tuple(w.split(",")) for w in sys.argv[2].split(";")]
    keys = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ("G0",)
    cuts = sys.argv[4].split(",") if len(sys.argv) > 4 else None
    run(idx, words, keys, cuts)
