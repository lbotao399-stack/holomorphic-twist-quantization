#!/usr/bin/env python3
"""Analysis of out/fff_p<k>.pkl: s_2 tr(f f f) -> (c, f) letters at the numeric holomorphic point, against Stage 24.

Per colour structure: the eps^0 coefficient (finite LIM part) at bidegree (i, j) in (t0, t1), external momenta
p1 = t0 b0 (lambdabar leg, colour C), p2 = t1 c0 (V leg, colour D).
  on shell: lambdabar_a(p1) = u b0_a;  V_{+a}(p2) through f(p2) = -1/2 (c0_1 V_2 - c0_2 V_1)  (gauge invariance checked);
  letters (Stage 25): u -> (i/2) c;  planar colour: sum_{A,B,E} T t_A t_B t_E = N^2 (a t_C t_D + b t_D t_C) + ...
Target (stage24/s2_results.json, units (N/16pi^2)^2 per face, momentum form):
  b b b -> c b : +g^3 eps(b,c)^2/24   (site 1 = c at momentum b, site 2 = f at c)   <- the a (C D) part
  b b b -> b c : -g^3 eps(b,c)^2/24   (site 1 = f, site 2 = c)                       <- the b (D C) part
eps(b,c)^2 has bidegree (2, 2) in the class (raw bidegree of the lambdabar V amplitude: (1, 3)).  Checks: eps^0 parts with log m^2 or zeta2 vanish; other bidegrees of the class vanish.
Usage: python3 analyze_fff.py k   -> out/fff_p<k>_analysis.json
"""
import json, pickle, sys
from fractions import Fraction as Fr
import numpy as np

sys.path.insert(0, "../../stage25")
import analyze as AN


def planar3(ck, N):
    t = AN.glN(N)
    d = len(t)
    F = np.einsum("aij,bjk,cki->abc", t, t, t) - np.einsum("aij,cjk,bki->abc", t, t, t)
    Fs, ds = ck
    names = sorted({x for f in Fs for x in f} | {x for p in ds for x in p} | {"A", "B", "E", "C", "D"})
    letters = "abcdefghijklmnopqrstuvwxyz"
    idx = {n: letters[i] for i, n in enumerate(names)}
    ops = [F] * len(Fs) + [np.eye(d)] * len(ds)
    subs = ["".join(idx[x] for x in f) for f in Fs] + ["".join(idx[x] for x in p) for p in ds]
    out = "".join(idx[x] for x in ["A", "B", "E", "C", "D"])
    T = np.einsum(",".join(subs) + "->" + out, *ops, optimize=True)
    M = np.einsum("abecd,aij,bjk,ekl->cdil", T, t, t, t, optimize=True)
    trs = np.einsum("cii->c", t)
    basis = [np.einsum("cij,djk->cdik", t, t), np.einsum("dij,cjk->cdik", t, t),
             np.einsum("cd,ik->cdik", np.einsum("cij,dji->cd", t, t), np.eye(N)),
             np.einsum("c,dik->cdik", trs, t), np.einsum("cik,d->cdik", t, trs),
             np.einsum("c,d,ik->cdik", trs, trs, np.eye(N))]
    Bm = np.array([b.reshape(-1) for b in basis]).T
    sol, *_ = np.linalg.lstsq(Bm, M.reshape(-1), rcond=None)
    with np.errstate(all="ignore"):
        r_ = np.abs(Bm @ sol - M.reshape(-1)).max()
    assert r_ < 1e-7, ck
    return sol[0], sol[1]


_pc = {}


def planar_N2(ck):
    if ck not in _pc:
        a = [planar3(ck, N) for N in (3, 4, 5)]
        aCD = (a[2][0] - 2 * a[1][0] + a[0][0]) / 2
        aDC = (a[2][1] - 2 * a[1][1] + a[0][1]) / 2
        _pc[ck] = (aCD, aDC)
    return _pc[ck]


def main(k):
    D = pickle.load(open(f"out/fff_p{k}.pkl", "rb"))
    (b0, c0) = D["point"]
    b0 = np.array([float(x) for x in b0])
    c0 = np.array([float(x) for x in c0])
    eps2 = (b0[0] * c0[1] - b0[1] * c0[0]) ** 2
    rep = {"point": [list(map(str, D["point"][0])), list(map(str, D["point"][1]))], "contractions": D["contractions"]}
    # diagnostics on the total
    diag = {}
    for part, groups in D["results"].items():
        for grp, cks in groups.items():
            for ck, hes in cks.items():
                for he, ser in hes.items():
                    for (o, mono), arr in ser.items():
                        key = f"order {o} mono {mono}"
                        diag[key] = max(diag.get(key, 0.0), float(np.abs(arr).max()))
    # the eps^0 L- and zeta2-parts must cancel in the sum: evaluate them per colour key and bidegree
    tot = {}
    for part, groups in D["results"].items():
        for grp, cks in groups.items():
            for ck, hes in cks.items():
                for he, ser in hes.items():
                    for (o, mono), arr in ser.items():
                        key = (ck, he, o, mono)
                        tot[key] = tot.get(key, 0) + arr
    resid = {}
    for (ck, he, o, mono), arr in tot.items():
        kk = f"order {o} mono {mono}"
        resid[kk] = max(resid.get(kk, 0.0), float(np.abs(arr).max()))
    rep["max |coefficient| per (order, zeta2^i L^j), summed over graphs"] = resid
    # class
    contrib = {}
    for part, groups in D["results"].items():
        for grp, cks in groups.items():
            for ck, hes in cks.items():
                aCD, aDC = planar_N2(ck)
                if abs(aCD) < 1e-9 and abs(aDC) < 1e-9:
                    continue
                for he_raw, ser in hes.items():
                    arr = ser.get((0, (0, 0)))
                    if arr is None:
                        continue
                    # lambdabar(p1) = u p1 adds one power of t0, f(p2) ~ p2 V removes one power of t1
                    he = (he_raw[0] + 1, he_raw[1] - 1)
                    vV = np.einsum("ab,a->b", arr, b0)            # coefficient of u, per V_{+b}
                    gauge = vV @ c0
                    kappa = 2 * vV[0] / c0[1] if abs(c0[1]) > 1e-12 else -2 * vV[1] / c0[0]
                    fcheck = vV[1] + kappa * c0[0] / 2
                    val = 0.5j * kappa                            # coefficient of c f
                    for which, a in (("CD", aCD), ("DC", aDC)):
                        if abs(a) < 1e-12:
                            continue
                        key = (which, str(he), part, grp)
                        c = contrib.setdefault(key, {"value": 0, "gauge": 0.0, "fform": 0.0})
                        c["value"] += a * val
                        c["gauge"] = max(c["gauge"], float(abs(a * gauge)))
                        c["fform"] = max(c["fform"], float(abs(a * fcheck)))
    table = {}
    for (which, he, part, grp), c in sorted(contrib.items()):
        table.setdefault(f"{which} bidegree {he}", {})[f"{part}/{grp}"] = [complex(c["value"]).real, complex(c["value"]).imag,
                                                                           c["gauge"], c["fform"]]
    rep["class contributions [Re, Im, gauge residue, f-form residue] (units (N/16pi^2)^2 g^3)"] = table
    totals = {}
    for (which, he, part, grp), c in contrib.items():
        totals[(which, he)] = totals.get((which, he), 0) + c["value"]
    target = {("CD", "(2, 2)"): eps2 / 24, ("DC", "(2, 2)"): -eps2 / 24}
    cmp = {}
    for key in sorted(set(totals) | set(target)):
        v = complex(totals.get(key, 0))
        tg = target.get(key, 0.0)
        cmp[f"{key[0]} bidegree {key[1]}"] = {"DR": [v.real, v.imag], "HK (Stage 24)": tg,
                                             "DR/HK": (v / tg).real if tg else None}
    rep["comparison"] = cmp
    json.dump(rep, open(f"out/fff_p{k}_analysis.json", "w"), indent=1, default=str)
    for kk, v in cmp.items():
        print(kk, v)
    print("eps^0 residues (L, zeta2):", {kk: v for kk, v in resid.items() if kk.startswith("order 0") and "(0, 0)" not in kk})
    return rep


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
