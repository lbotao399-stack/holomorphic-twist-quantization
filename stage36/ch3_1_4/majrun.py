#!/usr/bin/env python3
"""Stage 36 / Ch3-1: one engine job in the author's single-Majorana chiral-gamma_5 BMHV scheme, results kept per
vertex sequence (= per diagram class).
Usage: python3 majrun.py VARIANT X Y channel part [k K]
  VARIANT  A: author's Definition (no hat gluon coupling of Psi, d-dimensional O(xi) continuation)
           H: A + the antisymmetric hat-gluon coupling of lem:bmhv-general(b)
  part     E, DS, DB, E_mix, DS_mix, DB_mix   (as stage26/chiral/srun.py; DS has no quadratic part in this scheme)
  k K      optional: only sequences with index = k mod K (memory chunking), written to out/chunks/
Output: out/<VARIANT>_<X>_<Y>_<channel>_<part>.pkl  with results={part: merged} and per_tag={sequence: results}
"""
import pickle, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
import majmodel as MJ  # noqa: sets sys.path to stage25, stage26, stage26/chiral
import crun as CRN
import fp as FP
import model as MD

OUT = HERE / "out"
(OUT / "chunks").mkdir(parents=True, exist_ok=True)
TINY = 1e-13


def add_into(acc, res):
    for key, d in res.items():
        for ee, dd in d.items():
            for npow, arr in dd.items():
                if np.abs(arr).max() < TINY:
                    continue
                slot = acc.setdefault(key, {}).setdefault(ee, {})
                slot[npow] = slot.get(npow, 0) + arr


def sweep(acc):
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


def run(variant, X, Y, code, part, k=None, K=None):
    hg = variant == "H"
    V = MJ.build(hat_gluon=hg, with_w=True, keep_ds=(3,))
    DS, DB = MJ.insertion_vertices(V, hat_gluon=hg)
    fam = CRN.family(X, Y)
    ext = CRN.parse_channel(code)
    t0 = time.time()
    eng = FP.FPEngine(n_ext=2, nx=5)
    ring = MJ.MajRing(MD.Model, eng, ldeg=2)
    spec = {"E": (fam["E"], None, False), "DS": (fam["O"], DS, False), "DB": (fam["O"], DB, False),
            "E_mix": (fam["E"], None, True), "DS_mix": (fam["O"], DS, True), "DB_mix": (fam["O"], DB, True)}
    Xv, ins, mix = spec[part]
    per_tag = {}
    nseq = 0
    if Xv.terms:
        for i, seq in enumerate(CRN.sequences(V, ins, mix)):
            if K is not None and i % K != k:
                continue
            nseq += 1
            res = ring.run(Xv, seq, ext, order=2)
            if res:
                tag = tuple(v.name for v in seq)
                add_into(per_tag.setdefault(tag, {}), res)
            del res
            if i % 5 == 4:
                for a in per_tag.values():
                    sweep(a)
        for a in per_tag.values():
            sweep(a)
    sgn = -1 if (part.startswith("D") and fam["odd"]) else 1
    clean_tags = {}
    for tag, acc in per_tag.items():
        c = {}
        for kk, d in acc.items():
            for ee, dd in d.items():
                for p, v in dd.items():
                    if np.abs(v).max() > 1e-12:
                        c.setdefault(kk, {}).setdefault(ee, {})[p] = sgn * v
        if c:
            clean_tags[tag] = c
    merged = {}
    for c in clean_tags.values():
        add_into(merged, c)
    stem = f"{variant}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}_{part}"
    fn = OUT / (f"{stem}.pkl" if K is None else f"chunks/{stem}__{k}of{K}.pkl")
    pickle.dump(dict(model=variant, X=X, Y=Y, channel=code, part=part, externals=ext, results={part: merged},
                     per_tag=clean_tags, mons=ring.mons), open(fn, "wb"))
    print(variant, X, Y, code, part, "" if K is None else f"chunk {k}/{K}", "%.1fs" % (time.time() - t0),
          "seq", nseq, "tags", len(clean_tags), "keys", len(merged), flush=True)


def merge_chunks(variant, X, Y, code, part, K):
    stem = f"{variant}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}_{part}"
    base = None
    for k in range(K):
        d = pickle.load(open(OUT / f"chunks/{stem}__{k}of{K}.pkl", "rb"))
        if base is None:
            base = dict(d, results={part: {}}, per_tag={})
        for tag, c in d["per_tag"].items():
            add_into(base["per_tag"].setdefault(tag, {}), c)
        add_into(base["results"][part], d["results"][part])
    pickle.dump(base, open(OUT / f"{stem}.pkl", "wb"))
    print("merged", stem, K, "chunks", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "merge":
        merge_chunks(a[1], a[2], a[3], a[4], a[5], int(a[6]))
    elif len(a) == 7:
        run(a[0], a[1], a[2], a[3], a[4], int(a[5]), int(a[6]))
    else:
        run(*a[:5])
