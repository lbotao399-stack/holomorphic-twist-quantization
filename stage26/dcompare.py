#!/usr/bin/env python3
"""Stage 26: DR-BMHV two-site class of tr(e^{alpha.D}X e^{beta.D}Y) against the heat-kernel formula,
every derivative pattern with total order <= N.

DR: finite BPS part per colour key (dpost.taylor), on shell (lambdabar_a(p) = u p_{+a}, V_{+a} through f),
planar colour, outputs placed at sites 1, 2 (Stage 25 compare.site_density), letters c(site) = -2 i u (site),
in twisted-letter form  U -> (i/2) cc,  K -> cc  (Stage 25 letter_check).
HK (Stage 24, q1_formula): class = sum K_{XY->EE'} eps(b,c) 2 int_{R_1} exp(i al.q0 + i be.q1) E(site 1) E'(site 2),
with s_1 = -(eta coefficient) for odd operators; lambdabar_a = (1/2) d_{+a} c gives one extra factor i q_a.
Usage: python3 dcompare.py N
"""
import json, sys
from math import factorial
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
sys.path.insert(0, str(HERE.parent / "stage24"))
import dpost as DP
import analyze as AN
import compare as CP
import q1_formula as QF
import run_fp as RF

g = CP.g
Bm, Cm, U, Fs, Ks, u, w = CP.B, CP.Cm, CP.U, CP.Fs, CP.Ks, CP.u, CP.w
cc = sp.symbols("cc1 cc2")
al, be = DP.al, DP.be
PAR = {"L": 1, "c": 1, "cb": 1, "V": 0}


def dr_density(X, Y, N):
    """two-site density (units N/16pi^2 per face), letters at sites; one-site parts returned apart"""
    two = 0
    one = {}
    for cname, ext, order in RF.channels(X, Y):
        data = DP.load(X, Y, cname)
        parts = list(data["results"].keys())
        fin = DP.taylor_fast(data, N, parts)
        for ck, e in fin.items():
            if e == 0:
                continue
            subs = {}
            for leg, (f, _, _) in enumerate(ext):
                h = AN.bp if leg == 0 else AN.cp
                if f == "L":
                    lb = AN.lb0 if leg == 0 else AN.lb1
                    v = u if leg == 0 else w
                    subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
            e = sp.expand(e.subs(subs, simultaneous=True))
            for leg, (f, _, _) in enumerate(ext):
                if f == "V":
                    kappa, gauge, ok, rest = AN.gauge_to_f(e, leg)
                    assert sp.expand(gauge) == 0 and ok and rest == 0, (X, Y, cname, ck, gauge, ok, rest)
                    e = sp.expand(kappa * (AN.fA if leg == 0 else AN.fB))
            aCD, aDC, a0, b0 = AN.planar_per_N(ck)
            assert a0 == 0 and b0 == 0, (X, Y, ck, "non-planar N^0 part")
            if ck[1]:
                one[(cname, str(ck))] = (sp.factor(e), aCD, aDC)
                continue
            par = [PAR[f] for f, _, _ in ext]
            part = 0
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
                part += sign * coef * sp.expand(ee.subs(sub, simultaneous=True))
            if ext[0][0] == ext[1][0]:
                part = part / 2
            two += part
    two = sp.expand(two * g ** 2)
    two = sp.expand(two.subs({U[0]: sp.I / 2 * cc[0], U[1]: sp.I / 2 * cc[1], Ks[0]: cc[0], Ks[1]: cc[1]},
                             simultaneous=True))
    return two, one


def hk_density(XH, YH, N, extraX=None, extraY=None, odd=False):
    """heat-kernel class of tr(e^{al.d} X e^{be.d} Y) to total degree N in (al, be); extra = dotted index of one
    additional derivative (lambdabar = (1/2) d c), included as the factor i q_a."""
    dens = CP.DENS[f"{XH} {YH}"]["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
    K = {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g}) for k, v in dens.items()}
    # R_1 as the simplex with barycentric y = (1 - a1 - b0, a1, b0): vertices q0 = b, 0, b + c (q1 = b + c - q0)
    y = sp.symbols("y1:4")
    q0 = [y[0] * Bm[i] + y[2] * (Bm[i] + Cm[i]) for i in range(2)]
    q1 = [Bm[i] + Cm[i] - q0[i] for i in range(2)]
    Ls = [sp.I * sum(al[i] * v0[i] + be[i] * v1[i] for i in range(2)) for v0, v1 in
          (((Bm[0], Bm[1]), (Cm[0], Cm[1])), ((0, 0), (Bm[0] + Cm[0], Bm[1] + Cm[1])),
           ((Bm[0] + Cm[0], Bm[1] + Cm[1]), (0, 0)))]
    pre = sp.Integer(1)
    if extraX is not None:
        pre *= sp.I * q0[extraX]
    if extraY is not None:
        pre *= sp.I * q1[extraY]
    Pp = sp.Poly(sp.expand(pre), *y)
    cell = 0
    for mon, c in Pp.terms():
        for k in range(N + 1):
            for m in DP.compositions(k, 3):
                num = 1
                for ai, mi in zip(mon, m):
                    num *= factorial(ai + mi)
                wgt = sp.Rational(num, factorial(2 + sum(mon) + k))
                lp = sp.Integer(1)
                for Li, mi in zip(Ls, m):
                    if mi:
                        lp *= Li ** mi / factorial(mi)
                cell += c * wgt * lp
    cell = sp.expand(2 * cell)
    eps = Bm[0] * Cm[1] - Bm[1] * Cm[0]
    tot = 0
    for (E, Ep), k in K.items():
        if E not in ("c", "b") or Ep not in ("c", "b"):
            continue
        lv = lambda E, st: (-2 * sp.I * U[st - 1]) if E == "c" else Fs[st - 1]
        tot += k * eps * cell * lv(E, 1) * lv(Ep, 2)
    tot = sp.expand(-tot if odd else tot)
    return sp.expand(tot.subs({U[0]: sp.I / 2 * cc[0], U[1]: sp.I / 2 * cc[1]}, simultaneous=True))


ROWS = [  # (DR X, DR Y, multiplier, HK X, HK Y, extraX, extraY, odd)
    ("f", "f", 1, "b", "b", None, None, False),
    ("f", "lb0", 2, "b", "c", None, 0, True), ("f", "lb1", 2, "b", "c", None, 1, True),
    ("lb0", "f", 2, "c", "b", 0, None, True), ("lb1", "f", 2, "c", "b", 1, None, True),
    ("f", "c", 1, "b", "c", None, None, True), ("c", "f", 1, "c", "b", None, None, True),
    ("lb0", "lb0", 4, "c", "c", 0, 0, False), ("lb0", "lb1", 4, "c", "c", 0, 1, False),
    ("lb1", "lb0", 4, "c", "c", 1, 0, False), ("lb1", "lb1", 4, "c", "c", 1, 1, False),
    ("lb0", "c", 2, "c", "c", 0, None, False), ("lb1", "c", 2, "c", "c", 1, None, False),
    ("c", "lb0", 2, "c", "c", None, 0, False), ("c", "lb1", 2, "c", "c", None, 1, False),
    ("c", "c", 1, "c", "c", None, None, False),
]


def main(N, only=None):
    rep = {}
    for X, Y, mult, XH, YH, eX, eY, odd in ROWS:
        if only and (X, Y) not in only:
            continue
        try:
            dr, one = dr_density(X, Y, N)
        except FileNotFoundError:
            continue
        dr = sp.expand(mult * dr)
        hk = hk_density(XH, YH, N, eX, eY, odd)
        diff = sp.expand(dr - hk)
        # per derivative order
        Pd = sp.Poly(diff, *al, *be) if diff != 0 else None
        bad = sorted({sum(m) for m, c in Pd.terms()}) if Pd else []
        rep[f"{X} {Y}"] = dict(equal=diff == 0, bad_orders=bad,
                               order0_DR=str(sp.factor(sp.expand(dr.subs({**{a: 0 for a in al}, **{b: 0 for b in be}})))),
                               one_site={str(k): str(v[0]) for k, v in one.items()})
        print(f"{X:4s} {Y:4s} N={N}: DR == HK for every pattern of order <= {N}:", diff == 0, "" if diff == 0 else bad, flush=True)
    return rep


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    rep = main(N)
    json.dump(rep, open(HERE / f"dcompare_N{N}.json", "w"), indent=1)
