#!/usr/bin/env python3
"""Stage 26: s_1 of tr(e^{al.D}X e^{be.D}Y) with the adjoint chiral multiplet, BMHV DR, Feynman-parameter engine.
Couplings: 'g2' (order g^2, no superpotential) or 'gyb' (one ybar vertex: Wbar or Delta_ybar, one gauge-order vertex).
Parts: E ([E_O].Gamma), Delta ([Delta (x) O].Gamma, sign flipped for odd O), with --xi2 the O(xi^2) mixing parts.
Output: stage26/out/fpm_<X>_<Y>_<channel>_<coupling>.pkl
Usage: python3 run_mfp.py [--xi2] X Y coupling channel ...   (channel codes like Sb.L, LP.L, Sb.Sb, L.L, Sb.LP)
"""
import itertools, pickle, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dmodel as DM
import fp as FP
import mring as MR
import mvertices as MV
import model as MD

OUT = HERE / "out"


def sequences(coupling, with_delta, xi2):
    """vertex sequences with total order 2: g2 -> gauge-order vertices only; gyb -> exactly one ybar vertex"""
    pool_g = MV.ORD_G
    out = []
    for L in range(0, 3):
        for s in itertools.product(pool_g + ([MV.WB] if coupling == "gyb" else []), repeat=L):
            s = list(s)
            nyb = sum(1 for v in s if v is MV.WB)
            if coupling == "g2" and nyb:
                continue
            if xi2:
                variants = [s[:p] + [MV.MIX] + s[p:] for p in range(len(s) + 1)]
            else:
                variants = [s]
            for s2 in variants:
                if with_delta:
                    deltas = [MV.DELTA_G] + ([MV.DELTA_YB] if coupling == "gyb" else [])
                    for D in deltas:
                        for p in range(len(s2) + 1):
                            q = s2[:p] + [D] + s2[p:]
                            nyq = sum(1 for v in q if v is MV.WB or v is MV.DELTA_YB)
                            if coupling == "gyb" and nyq != 1:
                                continue
                            if coupling == "g2" and nyq:
                                continue
                            if sum(v.order for v in q) <= 2:
                                out.append(q)
                else:
                    nyq = sum(1 for v in s2 if v is MV.WB)
                    if coupling == "gyb" and nyq != 1:
                        continue
                    if sum(v.order for v in s2) <= 2:
                        out.append(s2)
    return out


def parse_channel(code):
    a, b = code.split(".")
    return [(a, 0, "C"), (b, 1, "D")]


def run(X, Y, coupling, channels, xi2):
    fam = DM.family(X, Y)
    for code in channels:
        ext = parse_channel(code)
        t0 = time.time()
        eng = FP.FPEngine(n_ext=2, nx=4)
        ring = MR.MRing(MD.Model, eng, ldeg=2)
        total = {}
        parts = [("E", fam["E"], False, False), ("Delta", fam["O"], True, False)]
        if xi2:
            parts += [("E_xi2", fam["E"], False, True), ("Delta_xi2", fam["O"], True, True)]
        for part, Xv, wd, x2 in parts:
            acc = {}
            if not Xv.terms:
                total[part] = acc
                continue
            for seq in sequences(coupling, wd, x2):
                res = ring.run(Xv, seq, ext, order=2)
                for key, d in res.items():
                    for ee, dd in d.items():
                        for npow, arr in dd.items():
                            slot = acc.setdefault(key, {}).setdefault(ee, {})
                            slot[npow] = slot.get(npow, 0) + arr
            if part.startswith("Delta") and fam["odd"]:
                acc = {k: {ee: {p: -v for p, v in dd.items()} for ee, dd in d.items()} for k, d in acc.items()}
            clean = {}
            for k, d in acc.items():
                for ee, dd in d.items():
                    for p, v in dd.items():
                        if np.abs(v).max() > 1e-12:
                            clean.setdefault(k, {}).setdefault(ee, {})[p] = v
            total[part] = clean
        pickle.dump(dict(X=X, Y=Y, channel=code, coupling=coupling, externals=ext, order=2, results=total,
                         mons=FP.gen_monomials(FP.FPRing.NZ, 2)),
                    open(OUT / f"fpm_{X}_{Y}_{code}_{coupling}.pkl", "wb"))
        print(X, Y, code, coupling, "%.1fs" % (time.time() - t0), {p: len(v) for p, v in total.items()}, flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    xi2 = "--xi2" in args
    args = [a for a in args if a != "--xi2"]
    run(args[0], args[1], args[2], args[3:], xi2)
