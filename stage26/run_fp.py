#!/usr/bin/env python3
"""Stage 26: s_1 of tr(e^{alpha.D} X  e^{beta.D} Y) in BMHV DR, Feynman-parameter engine, order g^2, two outputs.
Parts as in Stage 25: E ([E_O].Gamma), Delta0 ([Delta_0 (x) O].Gamma, sign flipped for odd O), and with --xi2 the
O(xi^2) parts with one Feynman-gauge mixing vertex.  Output: stage26/out/fp_<X>_<Y>_<channel>.pkl
Usage: python3 run_fp.py [--xi2] X Y        (X, Y in f, lb0, lb1, c)
"""
import itertools, pickle, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dmodel as DM
import fp as FP
import bmhv as B
import model as MD

OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
gg, g3, gh, D0, MIX = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), MD.delta0(), MD.mixing()
ORD = [gg, g3, gh]

CH = {
    ("f", "f"): [("g2_LV", [("L", 0, "C"), ("V", 1, "D")], 2), ("g2_VV", [("V", 0, "C"), ("V", 1, "D")], 2),
                 ("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2)],
    "fodd": [("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2), ("g2_VV", [("V", 0, "C"), ("V", 1, "D")], 2),
             ("g2_Lc", [("L", 0, "C"), ("c", 1, "D")], 2), ("g2_LV", [("L", 0, "C"), ("V", 1, "D")], 2)],
    "oddodd": [("g2_LV", [("L", 0, "C"), ("V", 1, "D")], 2), ("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2),
               ("g2_Lc", [("L", 0, "C"), ("c", 1, "D")], 2), ("g2_VV", [("V", 0, "C"), ("V", 1, "D")], 2)],
}


def channels(X, Y):
    if (X, Y) == ("f", "f"):
        return CH[("f", "f")]
    if "f" in (X, Y):
        return CH["fodd"]
    return CH["oddodd"]


def sequences(order, with_delta, xi2=False):
    seqs = []
    for L in range(0, order + 1):
        for s in itertools.product(ORD, repeat=L):
            seqs.append(list(s))
    if xi2:
        seqs = [s[:p] + [MIX] + s[p:] for s in seqs for p in range(len(s) + 1)]
    if with_delta:
        seqs = [s[:p] + [D0] + s[p:] for s in seqs for p in range(len(s) + 1)]
    return seqs


def run(X, Y, xi2):
    fam = DM.family(X, Y)
    for cname, ext, order in channels(X, Y):
        t0 = time.time()
        eng = FP.FPEngine(n_ext=len(ext), nx=4)
        ring = FP.FPRing(MD.Model, eng, ldeg=2)
        total = {}
        parts = [("E", fam["E"], False, False), ("Delta0", fam["O"], True, False)]
        if xi2:
            parts += [("E_xi2", fam["E"], False, True), ("Delta0_xi2", fam["O"], True, True)]
        for part, Xv, wd, x2 in parts:
            acc = {}
            if not Xv.terms:
                total[part] = acc
                continue
            for seq in sequences(order, wd, x2):
                if sum(v.order for v in seq) > order:
                    continue
                res = ring.run(Xv, seq, ext, order=order)
                for key, d in res.items():
                    for ee, dd in d.items():
                        for npow, arr in dd.items():
                            slot = acc.setdefault(key, {}).setdefault(ee, {})
                            slot[npow] = slot.get(npow, 0) + arr
            if part.startswith("Delta0") and fam["odd"]:
                acc = {k: {ee: {p: -v for p, v in dd.items()} for ee, dd in d.items()} for k, d in acc.items()}
            # drop zeros
            clean = {}
            for k, d in acc.items():
                for ee, dd in d.items():
                    for p, v in dd.items():
                        if np.abs(v).max() > 1e-12:
                            clean.setdefault(k, {}).setdefault(ee, {})[p] = v
            total[part] = clean
        pickle.dump(dict(X=X, Y=Y, channel=cname, externals=ext, order=order, results=total,
                         mons=FP.gen_monomials(FP.FPRing.NZ, 2)), open(OUT / f"fp_{X}_{Y}_{cname}.pkl", "wb"))
        print(X, Y, cname, "%.1fs" % (time.time() - t0), {p: len(v) for p, v in total.items()}, flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    xi2 = "--xi2" in args
    args = [a for a in args if a != "--xi2"]
    run(args[0], args[1], xi2)
