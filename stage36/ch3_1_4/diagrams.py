#!/usr/bin/env python3
"""Stage 36 / Ch3-1: per-diagram Feynman-simplex densities on R_1 in the single-Majorana scheme.

Every engine job keeps its results per vertex sequence (out/<V>_<X>_<Y>_<channel>_<part>.pkl, per_tag).  A diagram is
labelled  channel | part | sequence  (e.g.  'c.c | DB | DB[S]>Y2_P'  = Delta_BRST (B_S part) and the Yukawa Y2 vertex
with ghost outputs).  Each is pushed forward to the fan cell T1 (= R_1: corner (b,c)) or T2 (= mirror R_1-bar) exactly as
in stage26/chiral/ncell.py and written as a polynomial in the author's coordinates
    T1:  r1 = yZ = 1 - yC - yW,  r2 = yC    (x1 = x' + r1 (x''-x'), x2 = x' + (r1+r2)(x''-x'); leg 0 at x1)
    T2:  the same with the two output legs exchanged.
Densities are divided by the heat-kernel density of a reference network (the first covariant network of
eq:all-16-general for those letters and cell), so a covariant graph that reproduces the kernel by itself has weight 1.
Usage: python3 diagrams.py VARIANT "X Y" ...  -> out/diagrams_<VARIANT>.json
"""
import gc, json, pickle, sys
from collections import defaultdict
from math import factorial
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
import majmodel as MJ  # noqa: F401
import ntaylor as NT
import ncell as NC
import gcompare as GC
import dpost as DP
import majcompare as MC

NT.HERE = HERE
R1, R2 = sp.symbols("r1 r2")


def densities(data):
    """NC.dr_densities for one loaded data object"""
    acc = defaultdict(int)
    ext = data["externals"]
    pre = DP.prefactors(data, list(data["results"].keys()))
    for (ck, sig), P in pre.items():
        if P == 0 or (ck[1] and any(set(p) & {"A", "B"} for p in ck[1])):
            continue
        n = sig[0]
        nets = []
        for c0, facl in GC.from_engine_key(ck):
            c = GC.canon(facl)
            if c is None:
                continue
            for bk, coef in GC.reduce(*c).items():
                nets.append((bk, c0 * coef))
        if not nets:
            continue
        labels = [NC.corner_of(L) for L in DP.nodes(sig)]
        cells = {t for t, _ in labels if t}
        cell = cells.pop()
        groups = defaultdict(list)
        for i, (_, k) in enumerate(labels):
            groups[k].append(i)
        e = GC._onshell(P, ext)
        e = DP.s_integral(e) if e.has(DP.s_) else e
        poly = sp.Poly(e, *DP.xs[:n])
        yv = {"C": NC.YC, "Z": NC.YZ, "W": NC.YW}
        dens = 0
        for a, coef in poly.terms():
            f = sp.Integer(1)
            for k, idx in groups.items():
                ak = sum(a[i] for i in idx)
                num = 1
                for i in idx:
                    num *= factorial(a[i])
                f *= yv[k] ** (ak + len(idx) - 1) * sp.Rational(num, factorial(ak + len(idx) - 1))
            dens += coef * f
        if set(groups) == {"C"}:
            cell = "P1" if cell == "T1" else "P2"
        dens = sp.expand(dens.subs(NC.YZ, 1 - NC.YC - NC.YW))
        for lk, cv in NC.lettermono(dens).items():
            for bk, cf in nets:
                acc[(bk, lk, cell)] += cf * cv
    return acc


def to_r(expr):
    return sp.expand(expr.subs({NC.YC: R2, NC.YW: 1 - R1 - R2}, simultaneous=True))


def family(variant, X, Y, chans):
    hk_chans = sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans})
    hk = NC.hk_densities(X, Y, hk_chans, ["P"])
    ref = {}
    for (bk, lk, cell), h in sorted(hk.items(), key=lambda kv: str(kv[0])):
        h = sp.expand(h)
        if h != 0 and (lk, cell) not in ref:
            ref[(lk, cell)] = (bk, h)
    rows = defaultdict(dict)
    total = defaultdict(int)
    for code in chans:
        for part in ("E", "DS", "DB", "E_mix", "DS_mix", "DB_mix"):
            fn = HERE / "out" / f"{variant}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}_{part}.pkl"
            data = pickle.load(open(fn, "rb"))
            for tag, res in data.get("per_tag", {}).items():
                d2 = dict(data, results={part: res})
                for key, dens in densities(d2).items():
                    dens = sp.expand(dens)
                    if dens == 0:
                        continue
                    bk, lk, cell = key
                    lab = f"{code} | {part} | {'>'.join(tag)}"
                    rf = ref.get((lk, cell))
                    w = sp.simplify(dens / rf[1]) if rf else dens
                    rows[(str(bk), str(lk), cell)][lab] = str(to_r(sp.expand(w)) if cell in ("T1", "T2") else w)
                    total[key] += dens
            del data
            gc.collect()
    out = {}
    for (bk, lk, cell), h in list(hk.items()) + [(k, 0) for k in total if k not in hk]:
        rf = ref.get((lk, cell))
        hw = sp.simplify(sp.expand(h) / rf[1]) if rf else h
        tw = sp.simplify(sp.expand(total.get((bk, lk, cell), 0)) / rf[1]) if rf else total.get((bk, lk, cell), 0)
        k = (str(bk), str(lk), cell)
        out[" || ".join(k)] = dict(noncovariant=MC.noncovariant(bk, X, Y, lk), HK_weight=str(hw),
                                   DR_total_weight=str(to_r(sp.expand(tw)) if cell in ("T1", "T2") else tw),
                                   reference=str(rf[0]) if rf else None, diagrams=rows.get(k, {}))
    return out


if __name__ == "__main__":
    variant = sys.argv[1]
    FAMS = NT.fams("P")
    names = sys.argv[2:] or [n for n in FAMS if "lb" not in n]
    p = HERE / "out" / f"diagrams_{variant}.json"
    old = json.load(open(p)) if p.exists() else {}
    for name in names:
        X, Y, chans = FAMS[name]
        res = family(variant, X, Y, NT.with_ghost_channels(chans))
        old[name] = res
        print("==", variant, name, flush=True)
        for k, v in res.items():
            if v["diagrams"] or v["HK_weight"] != "0":
                print("  ", "NONCOV" if v["noncovariant"] else "cov   ", k[:120], " HK", v["HK_weight"], " DR", v["DR_total_weight"])
                for lab, w in v["diagrams"].items():
                    print("        ", lab, ":", w)
        json.dump(old, open(p, "w"), indent=1)
