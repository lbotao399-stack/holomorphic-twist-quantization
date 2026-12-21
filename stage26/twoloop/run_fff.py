#!/usr/bin/env python3
"""Two-loop BMHV run: s_2 of tr(f f f) -> (lambdabar, V), order g^3, parts [E_O].Gamma^(2) and [Delta_0 (x) O].Gamma^(2)
(each with its counterterm graphs), at a numeric holomorphic point (b0, c0) of the external momenta.
Usage: python3 run_fff.py <point index> [workers]      -> out/fff_p<k>.pkl
"""
import itertools, pickle, sys, time
from math import factorial
from multiprocessing import Pool
from fractions import Fraction as Fr
import numpy as np
import eng2, ops3, model2
import model as MD

POINTS = [((Fr(3, 10), Fr(-7, 10)), (Fr(11, 10), Fr(2, 5))),
          ((Fr(-5, 7), Fr(2, 3)), (Fr(4, 9), Fr(9, 8)))]
EXT = [("L", 0, "C"), ("V", 1, "D")]
ORDER = 3
_TL = None
_DATA = None


def init(k):
    global _TL, _DATA
    h0 = POINTS[k]
    P0 = [eng2.MH @ np.array([float(x) for x in h]) for h in h0]
    _TL = eng2.TwoLoop(NE=2, emax=4, maxt=4, P0=P0)
    _TL.project = True
    E_O, O = ops3.fff()
    pool = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), model2.four_gluon()]
    _DATA = dict(E=(E_O, ()), Delta0=(O, (MD.delta0(),)), pool=pool)


def items():
    out = []
    init(0)
    pool = _DATA["pool"]
    for part in ("E", "Delta0"):
        X, pinned = _DATA[part]
        for m in range(0, 4):
            for ms in itertools.combinations_with_replacement(range(len(pool)), m):
                verts = list(pinned) + [pool[i] for i in ms]
                vo = sum(v.order for v in verts)
                for xi, xt in enumerate(X.terms):
                    if xt.order + vo != ORDER:
                        continue
                    for vt in itertools.product(*[range(len(v.terms)) for v in verts]):
                        out.append((part, ms, xi, vt))
    return out


def work(item):
    part, ms, xi, vt = item
    X, pinned = _DATA[part]
    pool = _DATA["pool"]
    verts = list(pinned) + [pool[i] for i in ms]
    w = 1.0
    for i in set(ms):
        w /= factorial(ms.count(i))
    terms = [X.terms[xi]] + [v.terms[j] for v, j in zip(verts, vt)]
    res = {}
    n = 0
    for lines, assign in eng2.contractions(terms, EXT, 2):
        n += 1
        eng2.evaluate(_TL, terms, lines, assign, EXT, w, res)
    if len(_TL.dcache) > 4000:
        _TL.dcache.clear()
    return part, n, res


def merge(acc, part, res):
    for grp, d in res.items():
        for ck, dd in d.items():
            for he, ser in dd.items():
                slot = acc.setdefault(part, {}).setdefault(grp, {}).setdefault(ck, {}).setdefault(he, {})
                for k, arr in ser.items():
                    slot[k] = slot.get(k, 0) + arr


def results(k, nw, its):
    if nw == 1:
        init(k)
        yield from map(work, its)
        return
    with Pool(nw, initializer=init, initargs=(k,)) as pool:
        yield from pool.imap(work, its, chunksize=4)


if __name__ == "__main__":
    k = int(sys.argv[1])
    nw = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    its = items()
    its.sort(key=lambda it: -len(it[1]))           # big multisets first
    print("work items:", len(its), flush=True)
    t0 = time.time()
    acc, ncon, done = {}, 0, 0
    for part, n, res in results(k, nw, its):
        merge(acc, part, res)
        ncon += n
        done += 1
        if done % 50 == 0 or n >= 100:
            print("items %d/%d  contractions %d  %.0fs" % (done, len(its), ncon, time.time() - t0), flush=True)
    assert ncon == 26544
    pickle.dump(dict(point=POINTS[k], results=acc, contractions=ncon), open(f"out/fff_p{k}.pkl", "wb"))
    print("done: contractions", ncon, "%.0fs" % (time.time() - t0), flush=True)
