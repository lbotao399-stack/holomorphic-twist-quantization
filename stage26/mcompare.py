#!/usr/bin/env python3
"""Stage 26: exact all-derivative-order comparison, adjoint chiral multiplet included.
DR families from run_mfp.py; letters at sites: c -> -2iU (lambdabar on shell), b -> F (frak f), g -> PB (phibar),
be -> PS (psi_+ = Psi at Phi^dd = 0); twisted-letter form U -> (i/2) cc, ghost K -> cc.  HK densities with matter
from stage24/q1_density.json (ybar -> 1).  Usage: python3 mcompare.py [row ...]  -> stage26/mcompare.json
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
import mring as MR

MR.install_planar()
Bm, Cm, U, Fs, Ks, u, w, cc, g = DC.Bm, DC.Cm, DC.U, DC.Fs, DC.Ks, DC.u, DC.w, DC.cc, DC.g
PB = sp.symbols("PB1 PB2")
PS = sp.symbols("PS1 PS2")
y = sp.symbols("y1:4")
PAR = {"L": 1, "LP": 1, "c": 1, "cb": 1, "V": 0, "Sb": 0, "S": 0}


def load(X, Y, code, coup):
    import pickle
    return pickle.load(open(DP.OUT / f"fpm_{X}_{Y}_{code}_{coup}.pkl", "rb"))


def dr_generating(X, Y, chans):
    acc, one = {}, []
    for code, coup in chans:
        data = load(X, Y, code, coup)
        ext = data["externals"]
        pre = DP.prefactors(data, list(data["results"].keys()))
        for (ck, sig), P in pre.items():
            if P == 0:
                continue
            n = sig[0]
            if ck[1]:
                one.append((code, coup, str(ck), n))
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
                    assert sp.expand(gauge) == 0 and ok and rest == 0, (X, Y, code, ck)
                    e = sp.expand(kappa * (AN.fA if leg == 0 else AN.fB))
            aCD, aDC, a0, b0 = AN.planar_per_N(ck)
            assert a0 == 0 and b0 == 0, (X, Y, code, ck, a0, b0)
            par = [PAR[f] for f, _, _ in ext]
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
                    elif f == "Sb":
                        ee = ee * PB[st - 1]
                    elif f == "LP":
                        sub[DP.PSI_LEG[leg]] = PS[st - 1]
                part = sign * coef * sp.expand(ee.subs(sub, simultaneous=True))
                if ext[0][0] == ext[1][0]:
                    part = part / 2
                part = sp.expand(part * g ** (2 if coup == "g2" else 1))
                part = sp.expand(part.subs({U[0]: sp.I / 2 * cc[0], U[1]: sp.I / 2 * cc[1],
                                            Ks[0]: cc[0], Ks[1]: cc[1]}, simultaneous=True))
                Lsite = [sp.expand(L.subs(sub, simultaneous=True)) for L in Ls]
                EX.add_into(acc, EX.integrate_simplex(part, DP.xs[:n], Lsite))
    return acc, one


def hk_generating(XH, YH, extraX=None, extraY=None, odd=False, outputs=None):
    dens = DC.CP.DENS[f"{XH} {YH}"]["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
    ybar = sp.Symbol("ybar")
    K = {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g, "ybar": ybar}).subs(ybar, 1) for k, v in dens.items()}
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
    lv = {"c": lambda st: -2 * sp.I * U[st - 1], "b": lambda st: Fs[st - 1],
          "g": lambda st: PB[st - 1], "be": lambda st: PS[st - 1]}
    tot = 0
    for (E, Ep), k in K.items():
        if outputs is not None and (E, Ep) not in outputs:
            continue
        tot += k * eps * pre * lv[E](1) * lv[Ep](2)
    tot = sp.expand(-tot if odd else tot)
    tot = sp.expand(tot.subs({U[0]: sp.I / 2 * cc[0], U[1]: sp.I / 2 * cc[1]}, simultaneous=True))
    if tot == 0:
        return {}
    return EX.integrate_simplex(tot, y, M)


# DR X, DR Y, multiplier, HK X, HK Y, extraX, extraY, odd, [(channel, coupling)], HK outputs compared
ROWS = {
    "f phib": ("f", "phib", 1, "b", "g", None, None, False, [("Sb.L", "g2")], None),
    "phib f": ("phib", "f", 1, "g", "b", None, None, False, [("Sb.L", "g2")], None),
    "f Psi": ("f", "Psi", 1, "b", "be", None, None, True, [("LP.L", "g2"), ("Sb.Sb", "gyb")], None),
    "Psi f": ("Psi", "f", 1, "be", "b", None, None, True, [("LP.L", "g2"), ("Sb.Sb", "gyb")], None),
    "Psi Psi": ("Psi", "Psi", 1, "be", "be", None, None, False, [("Sb.L", "gyb")], None),
    "Psi phib": ("Psi", "phib", 1, "be", "g", None, None, True, [("L.L", "g2")], None),
    "phib Psi": ("phib", "Psi", 1, "g", "be", None, None, True, [("L.L", "g2")], None),
    "f f (matter outputs)": ("f", "f", 1, "b", "b", None, None, False, [("Sb.LP", "g2")], {("g", "be"), ("be", "g")}),
    "f f (gauge outputs, matter loops)": ("f", "f", 1, "b", "b", None, None, False, [("L.V", "g2")], {("b", "c"), ("c", "b")}),
    "f lb0 (matter loops)": ("f", "lb0", 2, "b", "c", None, 0, True, [("L.L", "g2")], None),
    "phib phib": ("phib", "phib", 1, "g", "g", None, None, False, [("L.L", "g2"), ("Sb.L", "g2")], None),
}


def compare(key):
    X, Y, mult, XH, YH, eX, eY, odd, chans, outs = ROWS[key]
    dr, one = dr_generating(X, Y, chans)
    hk = hk_generating(XH, YH, eX, eY, odd, outs)
    diff = {}
    EX.add_into(diff, dr, mult)
    EX.add_into(diff, hk, -1)
    diff = EX.simplify_map(diff)
    drs = EX.simplify_map({e: mult * v for e, v in dr.items()})
    hks = EX.simplify_map(hk)
    return diff, drs, hks, one


def main(keys):
    rep = {}
    for k in keys:
        try:
            diff, drs, hks, one = compare(k)
        except FileNotFoundError as e:
            print(k, "missing", e)
            continue
        rep[k] = dict(equal_all_orders=not diff, residual={str(a): str(b) for a, b in diff.items()},
                      G_DR={str(a): str(b) for a, b in drs.items()}, G_HK={str(a): str(b) for a, b in hks.items()},
                      one_site_graphs=len(one))
        print(f"{k:36s} G_DR == G_HK exactly:", not diff, flush=True)
        if diff:
            for a, b in list(diff.items())[:3]:
                print("     residual at exp", a, ":", b)
    return rep


if __name__ == "__main__":
    keys = sys.argv[1:] or list(ROWS)
    rep = main(keys)
    p = HERE / "mcompare.json"
    old = json.load(open(p)) if p.exists() else {}
    old.update(rep)
    json.dump(old, open(p, "w"), indent=1)
