#!/usr/bin/env python3
"""Stage 26: the DR-BMHV integrand on the fan cell, pointwise, for all derivative orders at once.

For a two-site colour structure the Feynman simplex of every contributing graph maps affinely onto the fan cell R_1
(vertices, in site momenta: (q0, q1) = (b, c), (0, b + c), (b + c, 0)), so x_i -> y_j (barycentric coordinates of
R_1) and the generating factor exp(i al.q0 + i be.q1) is common to DR and HK.  The class of tr(e^{al.D}X e^{be.D}Y)
is therefore  int_{R_1} rho(y) exp(i al.q0(y) + i be.q1(y)) dy  with
    DR:  rho_DR(y) = sum of graph integrands (on shell, planar, at sites),
    HK:  rho_HK(y) = 2 sum K_{XY->EE'} eps(b,c) E E' (times i q_a for each lambdabar = (1/2) d_a c).
rho_DR = rho_HK as polynomials in y is the statement for every derivative pattern.  Graphs whose simplex does not map
onto R_1 (one-site colour structures, degenerate images) are listed separately.
Usage: python3 density.py            -> stage26/density.json
"""
import json, sys
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dpost as DP
import dcompare as DC
import analyze as AN
import run_fp as RF

y = sp.symbols("y1:4")
Bm, Cm, U, Fs, Ks, u, w, cc, g = DC.Bm, DC.Cm, DC.U, DC.Fs, DC.Ks, DC.u, DC.w, DC.cc, DC.g
VERT = [((1, 0), (0, 1)), ((0, 0), (1, 1)), ((1, 1), (0, 0))]     # (q0, q1) in units (B, C) at y1, y2, y3


def node_coords(sig, letter, i):
    n, lines, slots = sig
    tot = [0, 0]
    for (L, wt, sk, Pv) in slots:
        if L != letter:
            continue
        assert wt == "1"
        ski, Pi = lines[i]
        Q = [Pv[j] - sk * ski * Pi[j] for j in range(len(Pv))]
        tot = [tot[0] + Q[0], tot[1] + Q[1]]
    return tuple(tot)


def dr_rho(X, Y):
    rho = 0
    other = []
    for cname, ext, order in RF.channels(X, Y):
        data = DP.load(X, Y, cname)
        pre = DP.prefactors(data, list(data["results"].keys()))
        for (ck, sig), P in pre.items():
            if P == 0:
                continue
            n = sig[0]
            aCD, aDC, a0, b0 = AN.planar_per_N(ck)
            if ck[1] or n != 3 or sp.Poly(P, *DP.al, *DP.be, DP.s_).total_degree() > 0:
                other.append((cname, str(ck), n))
                continue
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
            par = [DC.PAR[f] for f, _, _ in ext]
            for coef, order_ in ((aCD, (0, 1)), (aDC, (1, 0))):
                if coef == 0:
                    continue
                sign = (-1) ** (par[0] * par[1]) if order_ == (1, 0) else 1
                site_of = {order_[0]: 1, order_[1]: 2}
                # leg momenta in site units: leg -> (1,0) if at site 1 else (0,1)
                legunit = {leg: ((1, 0) if site_of[leg] == 1 else (0, 1)) for leg in (0, 1)}
                xmap = {}
                for i in range(3):
                    qX = node_coords(sig, "X", i)
                    qY = node_coords(sig, "Y", i)
                    tX = tuple(sum(qX[j] * legunit[j][k] for j in range(2)) for k in range(2))
                    tY = tuple(sum(qY[j] * legunit[j][k] for j in range(2)) for k in range(2))
                    j = VERT.index((tX, tY))
                    xmap[DP.xs[i]] = y[j]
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
                sub.update(xmap)
                part = sign * coef * sp.expand(ee.subs(sub, simultaneous=True))
                if ext[0][0] == ext[1][0]:
                    part = part / 2
                rho += part
    rho = sp.expand(rho * g ** 2)
    rho = sp.expand(rho.subs({U[0]: sp.I / 2 * cc[0], U[1]: sp.I / 2 * cc[1], Ks[0]: cc[0], Ks[1]: cc[1]},
                             simultaneous=True))
    # use sum y = 1 to reduce to y2, y3
    return sp.expand(rho.subs(y[0], 1 - y[1] - y[2])), other


def hk_rho(XH, YH, extraX=None, extraY=None, odd=False):
    dens = DC.CP.DENS[f"{XH} {YH}"]["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
    K = {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g}) for k, v in dens.items()}
    q0 = [y[0] * Bm[i] + y[2] * (Bm[i] + Cm[i]) for i in range(2)]
    q1 = [Bm[i] + Cm[i] - q0[i] for i in range(2)]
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
    return sp.expand(tot.subs(y[0], 1 - y[1] - y[2]))


def main(only=None):
    rep = {}
    for X, Y, mult, XH, YH, eX, eY, odd in DC.ROWS:
        if only and (X, Y) not in only:
            continue
        try:
            dr, other = dr_rho(X, Y)
        except FileNotFoundError:
            continue
        dr = sp.expand(mult * dr)
        hk = hk_rho(XH, YH, eX, eY, odd)
        eq = sp.expand(dr - hk) == 0
        rep[f"{X} {Y}"] = dict(rho_DR=str(sp.factor(dr)), rho_HK=str(sp.factor(hk)), equal=eq,
                               not_on_cell=sorted(set(map(str, other))))
        print(f"{X:4s} {Y:4s} rho_DR == rho_HK on R_1:", eq, "   rho =", sp.factor(dr), flush=True)
        if other:
            print("      graphs not mapped onto R_1 (listed apart):", len(other))
    return rep


if __name__ == "__main__":
    rep = main()
    json.dump(rep, open(HERE / "density.json", "w"), indent=1)
