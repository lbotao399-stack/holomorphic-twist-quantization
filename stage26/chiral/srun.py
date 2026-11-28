#!/usr/bin/env python3
"""Stage 26 (chiral, sterile scheme): s_1 of tr(e^{th1.D}X e^{th2.D}Y) in the general renormalizable N=1 theory.
One matter species P in an arbitrary representation (colour symbolic), sterile partners ZP, superpotentials y, ybar.
Usage: python3 srun.py X Y channel part      e.g.  python3 srun.py f Psi:P LP.L DB_mix
Output: stage26/chiral/out/gen_<X>_<Y>_<channel>_<part>.pkl
"""
import pickle, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import bmhv as B
import fp as FP
import model as MD
import smodel as SM
import crun as CRN

OUT = HERE / "out"
SPECIES = ["P"]


def run(X, Y, code, part, with_w=True):
    V = SM.build(SPECIES, with_w=with_w)
    fam = CRN.family(X, Y)
    ext = CRN.parse_channel(code)
    t0 = time.time()
    eng = FP.FPEngine(n_ext=2, nx=5)
    ring = SM.SRing(MD.Model, eng, ldeg=2)
    spec = {"E": (fam["E"], None, False), "DS": (fam["O"], [V["DS2"], V["DS3"]], False),
            "DB": (fam["O"], [V["DB"]], False), "DB_mix": (fam["O"], [V["DB"]], True),
            "E_mix": (fam["E"], None, True), "DS_mix": (fam["O"], [V["DS2"], V["DS3"]], True)}
    Xv, ins, mix = spec[part]
    acc = {}
    TINY = 1e-13

    def sweep():
        """drop entries that have cancelled (memory: most Delta pieces cancel between terms)"""
        for k in list(acc):
            d = acc[k]
            for ee in list(d):
                dd = d[ee]
                for p in list(dd):
                    if np.abs(dd[p]).max() < TINY:
                        del dd[p]
                if not dd:
                    del d[ee]
            if not d:
                del acc[k]
    if Xv.terms:
        for i, seq in enumerate(CRN.sequences(V, ins, mix)):
            res = ring.run(Xv, seq, ext, order=2)
            for key, d in res.items():
                for ee, dd in d.items():
                    for npow, arr in dd.items():
                        if np.abs(arr).max() < TINY:
                            continue
                        slot = acc.setdefault(key, {}).setdefault(ee, {})
                        slot[npow] = slot.get(npow, 0) + arr
            del res
            if i % 5 == 4:
                sweep()
        sweep()
    if part.startswith("D") and fam["odd"]:
        acc = {k: {ee: {p: -v for p, v in dd.items()} for ee, dd in d.items()} for k, d in acc.items()}
    clean = {}
    for k, d in acc.items():
        for ee, dd in d.items():
            for p, v in dd.items():
                if np.abs(v).max() > 1e-12:
                    clean.setdefault(k, {}).setdefault(ee, {})[p] = v
    fn = OUT / f"gen_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}_{part}.pkl"
    pickle.dump(dict(model="gen", X=X, Y=Y, channel=code, part=part, externals=ext, results={part: clean},
                     mons=ring.mons), open(fn, "wb"))
    print("gen", X, Y, code, part, "%.1fs" % (time.time() - t0), len(clean), flush=True)


if __name__ == "__main__":
    run(*sys.argv[1:5])
