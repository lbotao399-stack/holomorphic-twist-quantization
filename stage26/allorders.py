#!/usr/bin/env python3
"""Stage 26: exact (all derivative orders) comparison of the DR-BMHV generating function
    G_DR(al, be) = class of tr(e^{al.D} X  e^{be.D} Y)   (two-site part, order g^2)
with the heat-kernel G_HK(al, be) = sum K eps(b,c) 2 int_{R_1} exp(i al.q0 + i be.q1) E E'.
Every graph term is  int_simplex P(x) exp(sum x_i L_i)  with P polynomial (genE/genL prefactors included) and L_i the
generating exponent at the simplex vertices; both sides are evaluated exactly (exact.py) and compared exponent by
exponent.  Usage: python3 allorders.py [X Y ...]   -> stage26/allorders.json
"""
import json, sys
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dpost as DP
import dcompare as DC
import exact as EX
import analyze as AN
import run_fp as RF

Bm, Cm, U, Fs, Ks, u, w, cc, g = DC.Bm, DC.Cm, DC.U, DC.Fs, DC.Ks, DC.u, DC.w, DC.cc, DC.g
y = sp.symbols("y1:4")


def dr_generating(X, Y):
    """exact two-site generating function {exponent: coefficient} (letters at sites, twisted-letter form)"""
    acc = {}
    one_site = []
    for cname, ext, order in RF.channels(X, Y):
        data = DP.load(X, Y, cname)
        pre = DP.prefactors(data, list(data["results"].keys()))
        for (ck, sig), P in pre.items():
            if P == 0:
                continue
            n = sig[0]
            if ck[1]:
                one_site.append((cname, str(ck), n))
                continue
            assert all(wt == "1" for (_, wt, _, _) in sig[2]), ("Duhamel weight in a two-site term", X, Y, ck)
            Ls = DP.nodes(sig)
            subs = {}
            for leg, (f, _, _) in enumerate(ext):
                h = AN.bp if leg == 0 else AN.cp
                if f == "L":
                    lb = AN.lb0 if leg == 0 else AN.lb1
                    v = u if leg == 0 else w
                    subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
            e = sp.expand(P.subs(subs, simultaneous=True))
            for leg, (f, _, _) in enumerate(ext):
                if f == "V":
                    kappa, gauge, ok, rest = AN.gauge_to_f(e, leg)
                    assert sp.expand(gauge) == 0 and ok and rest == 0, (X, Y, cname, ck)
                    e = sp.expand(kappa * (AN.fA if leg == 0 else AN.fB))
            aCD, aDC, a0, b0 = AN.planar_per_N(ck)
            assert a0 == 0 and b0 == 0
            par = [DC.PAR[f] for f, _, _ in ext]
            for coef, order_ in ((aCD, (0, 1)), (aDC, (1, 0))):
                if coef == 0:
                    continue
                sign = (-1) ** (par[0] * par[1]) if order_ == (1, 0) else 1
                site_of = {order_[0]: 1, order_[1]: 2}
                sub = {}
                ee = e
                for leg in (0, 1):
                    st = site_of[leg]
                    h = AN.bp if leg == 0 else AN.cp
                    Hh = Bm if st == 1 else Cm
                    sub.update({h[0]: Hh[0], h[1]: Hh[1]})
                    f = ext[leg][0]
                    if f == "L":
                        sub[u if leg == 0 else w] = U[st - 1]
                    elif f == "V":
                        sub[AN.fA if leg == 0 else AN.fB] = Fs[st - 1]
                    elif f == "c":
                        ee = ee * Ks[st - 1]
                part = sign * coef * sp.expand(ee.subs(sub, simultaneous=True))
                if ext[0][0] == ext[1][0]:
                    part = part / 2
                part = sp.expand(part * g ** 2)
                part = sp.expand(part.subs({U[0]: sp.I / 2 * cc[0], U[1]: sp.I / 2 * cc[1],
                                            Ks[0]: cc[0], Ks[1]: cc[1]}, simultaneous=True))
                Lsite = [sp.expand(L.subs(sub, simultaneous=True)) for L in Ls]
                EX.add_into(acc, EX.integrate_simplex(part, DP.xs[:n], Lsite))
    return acc, one_site


def hk_generating(XH, YH, extraX=None, extraY=None, odd=False):
    dens = DC.CP.DENS[f"{XH} {YH}"]["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
    K = {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g}) for k, v in dens.items()}
    q0 = [y[0] * Bm[i] + y[2] * (Bm[i] + Cm[i]) for i in range(2)]
    q1 = [Bm[i] + Cm[i] - q0[i] for i in range(2)]
    al, be = DP.al, DP.be
    M = [sp.I * (al[0] * a0 + al[1] * a1 + be[0] * b0_ + be[1] * b1_) for (a0, a1), (b0_, b1_) in
         (((Bm[0], Bm[1]), (Cm[0], Cm[1])), ((0, 0), (Bm[0] + Cm[0], Bm[1] + Cm[1])),
          ((Bm[0] + Cm[0], Bm[1] + Cm[1]), (0, 0)))]
    pre = sp.Integer(2)
    if extraX is not None:
        pre *= sp.I * q0[extraX]
    if extraY is not None:
        pre *= sp.I * q1[extraY]
    eps = Bm[0] * Cm[1] - Bm[1] * Cm[0]
    tot = 0
    for (E, Ep), k in K.items():
        if E not in ("c", "b") or Ep not in ("c", "b"):
            continue
        lv = lambda E, st: (-2 * sp.I * U[st - 1]) if E == "c" else Fs[st - 1]
        tot += k * eps * pre * lv(E, 1) * lv(Ep, 2)
    tot = sp.expand(-tot if odd else tot)
    tot = sp.expand(tot.subs({U[0]: sp.I / 2 * cc[0], U[1]: sp.I / 2 * cc[1]}, simultaneous=True))
    if tot == 0:
        return {}
    return EX.integrate_simplex(tot, y, M)


def compare(X, Y, mult, XH, YH, eX, eY, odd):
    dr, one = dr_generating(X, Y)
    hk = hk_generating(XH, YH, eX, eY, odd)
    diff = {}
    EX.add_into(diff, dr, mult)
    EX.add_into(diff, hk, -1)
    diff = EX.simplify_map(diff)
    drs = EX.simplify_map({e: mult * v for e, v in dr.items()})
    return diff, drs, one


def main(only=None):
    rep = {}
    for X, Y, mult, XH, YH, eX, eY, odd in DC.ROWS:
        if only and (X, Y) not in only:
            continue
        try:
            diff, drs, one = compare(X, Y, mult, XH, YH, eX, eY, odd)
        except FileNotFoundError:
            continue
        rep[f"{X} {Y}"] = dict(equal_all_orders=not diff, residual={str(k): str(v) for k, v in diff.items()},
                               G_DR={str(k): str(v) for k, v in drs.items()}, one_site_graphs=len(one))
        print(f"{X:4s} {Y:4s} G_DR == G_HK exactly (all derivative orders):", not diff,
              "   exponentials:", len(drs), flush=True)
    return rep


if __name__ == "__main__":
    only = None
    if len(sys.argv) > 2:
        a = sys.argv[1:]
        only = [(a[i], a[i + 1]) for i in range(0, len(a), 2)]
    rep = main(only)
    old = {}
    p = HERE / "allorders.json"
    if p.exists():
        old = json.load(open(p))
    old.update(rep)
    json.dump(old, open(p, "w"), indent=1)
