#!/usr/bin/env python3
"""Stage 25: compare the DR-BMHV class of s_1 on letter pairs with the heat-kernel two-site density (Stage 24).

DR side (run_s1.py, analyze.py): finite part on the BPS sector, on shell:
    lambdabar_a(p) = u p_{+a}   (Dirac equation for holomorphic p),  f_{++}(q) = f,  c(q) = k;
cohomology:  lambdabar_a = (1/2) d_{+a} c  (s V_{+a} = d_{+a} c - 2 lambdabar_a),  so the letter c(p) <-> -2 i u.
Planar colour: sum_{AB} T^{AB}_{CD} t_A t_B = N (a t_C t_D + b t_D t_C) + non-planar.
Heat-kernel side (stage24/q1_formula.py, q1_density.json): class of tr X^(dX) Y^(dY) per face, units N/16pi^2,
    sum_{EE'} K_{XY->EE'} eps(b,c) 2 int_{R_1} prod i q0 prod i q1  E(p1) E'(p2).
Library only: letter_check.py runs the comparison for all eleven pure-SYM pairs, with the letter normalization
(c <-> -2iu, s_1 = -D for odd operators) and the O(xi^2) ghost-letter parts, and writes letter_check.json.
"""
import json, sys
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage24"))
import analyze as AN
import q1_formula as QF

g = sp.Symbol("g")
B = sp.symbols("B1 B2")          # site-1 holomorphic momentum (heat kernel b)
Cm = sp.symbols("C1 C2")         # site-2 (heat kernel c)
U = sp.symbols("U1 U2")          # on-shell lambdabar variables at sites 1, 2
Fs = sp.symbols("F1 F2")         # f at sites
Ks = sp.symbols("K1 K2")         # ghost c at sites
u, w = sp.symbols("u w")         # on-shell lambdabar on legs 0, 1
DENS = json.load(open(HERE.parent / "stage24" / "q1_density.json"))["pairs"]


def leg_expr(op, ch, ext, parts=None):
    """finite BPS expression per colour key, on shell, with V legs written via f.  Returns {ck: expr in legs}."""
    _, res = AN.finite_bps(op, ch, parts=parts)
    out = {}
    for ck, (expr, pole) in res.items():
        assert pole == 0, (op, ch, ck, pole)
        subs = {}
        for leg, (f, _, _) in enumerate(ext):
            h = AN.bp if leg == 0 else AN.cp
            if f == "L":
                lb = AN.lb0 if leg == 0 else AN.lb1
                v = u if leg == 0 else w
                subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
        e = sp.expand(expr.subs(subs, simultaneous=True))
        for leg, (f, _, _) in enumerate(ext):
            if f == "V":
                kappa, gauge, ok, rest = AN.gauge_to_f(e, leg)
                assert sp.expand(gauge) == 0 and ok and rest == 0, (op, ch, ck, gauge, ok, rest)
                e = sp.expand(kappa * (AN.fA if leg == 0 else AN.fB))
        out[ck] = sp.factor(e)
    return out


def site_density(op, ch, parts=None):
    """two-site planar density per N, in site variables; one-site (delta) colour structures reported apart"""
    r = AN.load(op, ch)
    ext = r["externals"]
    legs = leg_expr(op, ch, ext, parts)
    two, one = 0, {}
    par = [1 if f in ("L", "c", "cb") else 0 for f, _, _ in ext]
    for ck, e in legs.items():
        aCD, aDC, a0, b0 = AN.planar_per_N(ck)
        assert a0 == 0 and b0 == 0, (op, ck, "non-planar N^0 part")
        if ck[1]:
            one[str(ck)] = (sp.factor(e), aCD, aDC)
            continue
        for coef, order in ((aCD, (0, 1)), (aDC, (1, 0))):
            if coef == 0:
                continue
            sign = (-1) ** (par[0] * par[1]) if order == (1, 0) else 1
            site_of = {order[0]: 1, order[1]: 2}
            sub = {}
            ee = e
            for leg in (0, 1):
                s = site_of[leg]
                h = AN.bp if leg == 0 else AN.cp
                H = B if s == 1 else Cm
                sub.update({h[0]: H[0], h[1]: H[1]})
                f = ext[leg][0]
                if f == "L":
                    sub[u if leg == 0 else w] = U[s - 1]
                elif f == "V":
                    sub[AN.fA if leg == 0 else AN.fB] = Fs[s - 1]
                elif f == "c":
                    ee = ee * Ks[s - 1]
            two += sign * coef * sp.expand(ee.subs(sub, simultaneous=True))
    if ext[0][0] == ext[1][0]:
        two = two / 2            # identical external types: the engine coefficient is the full second derivative
    return sp.expand(two * g ** 2), one


def letter_var(E, site, ghost_sites=()):
    if E == "c":
        if site in ghost_sites:
            return Ks[site - 1]
        return -2 * sp.I * U[site - 1]       # c(p) <-> -2 i u  on the BPS sector (lambdabar = u p_+)
    if E == "b":
        return Fs[site - 1]
    raise ValueError(E)


def heat_kernel(X, Y, dX, dY, ghost_sites=()):
    K = {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g})
         for k, v in DENS[f"{X} {Y}"]["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"].items()}
    cell = QF.cell_integral(dX, dY)
    sub = {QF.bp[0]: B[0], QF.bp[1]: B[1], QF.cp[0]: Cm[0], QF.cp[1]: Cm[1]}
    eps = B[0] * Cm[1] - B[1] * Cm[0]
    tot = 0
    for (E, Ep), k in K.items():
        if E not in ("c", "b") or Ep not in ("c", "b"):
            continue                          # matter outputs: absent in pure SYM
        tot += k * eps * sp.expand(cell.subs(sub, simultaneous=True)) * letter_var(E, 1, ghost_sites) * letter_var(Ep, 2, ghost_sites)
    return sp.expand(tot)
