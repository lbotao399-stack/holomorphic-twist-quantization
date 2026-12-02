#!/usr/bin/env python3
"""Stage 31, Steps 1-3 at one loop for a two-letter operator O = tr(X Y) (letters c, b = f, g = phibar,
be = Psi of stage24/q1_pairs.py, holomorphic derivatives D_{+a}), standard gauge G_0, all sectors of the adjoint
benchmark (pure_gauge, gauge_matter, W, Wbar) or pure SYM.

One-loop graphs whose loop passes through O (letters on k1 and -k3; external legs p1 = b (E_01), p2 = c (E_10)):
  T   triangle  O - I1(-k1,k2,p1) - I2(-k2,k3,p2), three lines;
  Q   bubble    O - Q4(-k1,k3,p1,p2) with the quartic vertex, two lines (weight 1/2);
  B1  bubble    O - I(-k1,k3,-p0), one output leg at -p0 = b + c (2 -> 1 letters; weight 1/2).
For each: the unmarked graph (all lines d_P, article sign) -> coefficient A_O of log(L/eps) and B_O of 1/eps, so
that O_eps[L] = O + hbar(O^CT + graphs) is finite with O^CT_1(eps) = A_O log eps - B_O/eps (the graph sum enters
O^(1) with the vertex factors of exp(-S/hbar): +T, -Q, -B1); and the cut graphs (Kcheck_eps on one loop line) ->
the finite and 1/eps parts of the cut contribution to s_1 O (signs: s_1 contains -[engine cut triangle] as in
Stage 24, and +d_P{S_int, O}_Kcheck for the bubbles).

Usage: python3 step13_operator.py X dX Y dY [pure|gauge|matter] [--no-triangle-cut]
  pure = pure SYM vertices; gauge = adjoint chiral multiplet at W = Wbar = 0; matter = all (y, ybar formal).
  Use '-' for an empty derivative pattern.
Writes out/op_<X><dX>_<Y><dY>_<theory>.json
"""
# stage35 copy of stage31/oneloop/step13_operator.py, parametrized by the gauge key GKEY (G0 or GS)
import os, sys as _sys
from pathlib import Path as _P
_sys.path.insert(0, str(_P(__file__).resolve().parents[2] / "stage31" / "oneloop"))
GKEY = os.environ.get("GKEY", "G0")
import itertools, json, sys, time
import sympy as sp

import ol_engine as E
E.OUT = _P(__file__).resolve().parent / 'out' / ('ct_' + GKEY)
E.OUT.mkdir(parents=True, exist_ok=True)
import ol_engine as _E
_E.OUT = _P(__file__).resolve().parent / 'out' / ('ct_' + GKEY)
_E.OUT.mkdir(parents=True, exist_ok=True)
from ol_engine import Exact, Integrator, integrate_poly, keep_external, propagate, cut, show_sym, show, dump, OUT
QP, MK, MC = E.QP, E.MK, E.MC
BS, CS = E.BSYM, E.CSYM


class OpModes(QP.PairModes):
    def tree_operator(self, X, dX, Y, dY, m1, m2):
        """tr(X Y) with both attachments on the modes m1, m2 (the tree-level operator on output legs)"""
        S = self.S
        out = {}
        for mX, mY in ((m1, m2), (m2, m1)):
            out = S.add(out, S.mul(self.letter(X, mX, dX), self.letter(Y, mY, dY)))
        return out


def vertex(md, triple, sectors):
    md.active = list(triple) + [md.negof[m] for m in triple]
    V = MC.vertices(md, triple)
    md.active = list(md.modes)
    out = {}
    for key in sectors:
        out = md.S.add(out, V[key])
    return out


def run(X, dX, Y, dY, theory="matter", triangle_cut=True):
    t0 = time.time()
    sectors = {"pure": ("pure_gauge",), "gauge": ("pure_gauge", "gauge_matter"), "matter": E.SECTORS_ALL}[theory]
    md = OpModes()
    S = md.S
    W = Exact.const(sp.Rational(1, 2))
    O = md.operator_pair(X, dX, Y, dY)
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DG = {e: S.derivation(md.lifted(E.DATA, GKEY, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)}
    num = {k: {} for k in ("T_un", "T_cut1", "T_cut2", "T_cut3", "Q_un", "Q_cut1", "Q_cut3", "B1_un", "B1_cut1", "B1_cut3")}
    EXT2, EXT1 = ["p1", "p2"], ["-p0"]
    for a, b, c, d in itertools.product(range(2), repeat=4):
        md.colour.update({"k1": (a, b), "-k1": (b, a), "k3": (a, b), "-k3": (b, a),
                          "k2": (c, d), "-k2": (d, c), "p1": (0, 1), "-p1": (1, 0), "p2": (1, 0), "-p2": (0, 1),
                          "p0": (0, 0), "-p0": (0, 0)})
        I1, I2 = vertex(md, ["-k1", "k2", "p1"], sectors), vertex(md, ["-k2", "k3", "p2"], sectors)
        # unmarked triangle, engine contraction order of MK.triangle; article d_P = -engine (three lines: -1)
        T1P = MK.cross_propagator(md, edges[1], DG[1], O, I1)
        UPP = MK.cross_propagator(md, edges[3], DG[3], T1P, I2)
        un = MC.physical_propagator(md, edges[2], DG[2], UPP)
        num["T_un"] = S.add(num["T_un"], S.scale(-1, keep_external(md, un, EXT2)))
        if triangle_cut:
            parts = MK.triangle(md, edges, DG, O, I1, I2)
            for m in (1, 2, 3):
                # contribution to s_1 O (Stage 24 convention s_1 = - engine cut triangle)
                num[f"T_cut{m}"] = S.add(num[f"T_cut{m}"], S.scale(-1, keep_external(md, parts[m], EXT2)))
        if c == 0 and d == 0:
            Q4 = E.quartic(md, ["-k1", "k3", "p1", "p2"], sectors)
            I0 = vertex(md, ["-k1", "k3", "-p0"], sectors)
            for tag, Vx, ext in (("Q", Q4, EXT2), ("B1", I0, EXT1)):
                if not Vx:
                    continue
                prod = S.mul(O, Vx)
                unq = propagate(md, "k1", GKEY, propagate(md, "k3", GKEY, prod))
                # O^(1) gets -d_P d_P (O V): one extra vertex of -S/hbar
                num[f"{tag}_un"] = S.add(num[f"{tag}_un"], S.scale(-W, keep_external(md, unq, ext)))
                for m, o in (("1", "k3"), ("3", "k1")):
                    cq = propagate(md, o, GKEY, cut(md, "k" + m, Vx, O))
                    num[f"{tag}_cut{m}"] = S.add(num[f"{tag}_cut{m}"], S.scale(W, keep_external(md, cq, ext)))
        print("colour", (a, b, c, d), {k: len(v) for k, v in num.items()}, round(time.time() - t0, 1), flush=True)

    tri = Integrator([[0, 0, 0, 0], list(BS), [x + y for x, y in zip(BS, CS)]])
    bub = Integrator([[0, 0, 0, 0], [x + y for x, y in zip(BS, CS)]])
    clean = lambda d: {m: sp.expand(v) for m, v in d.items() if sp.expand(v) != 0}

    def acc(dst, src):
        for m, v in src.items():
            dst[m] = sp.expand(dst.get(m, 0) + v)

    A_O, B_O, B2_O, cutfin, cutdiv = {}, {}, {}, {}, {}
    A_1, B_1, cutfin_1, cutdiv_1 = {}, {}, {}, {}
    acc(A_O, integrate_poly(S, num["T_un"], tri.un_log)); acc(B_O, integrate_poly(S, num["T_un"], tri.un_div))
    acc(B2_O, integrate_poly(S, num["T_un"], tri.un_div2))
    acc(A_O, integrate_poly(S, num["Q_un"], bub.un_log)); acc(B_O, integrate_poly(S, num["Q_un"], bub.un_div))
    acc(B2_O, integrate_poly(S, num["Q_un"], bub.un_div2))
    acc(A_1, integrate_poly(S, num["B1_un"], bub.un_log)); acc(B_1, integrate_poly(S, num["B1_un"], bub.un_div))
    table = MK.IntegralTable()
    cut_T = {}
    for m in (1, 2, 3):
        for mono, coef in num[f"T_cut{m}"].items():
            r, l = table.integrate(coef, m)
            v = sp.expand(r.sym() + l.sym() * sp.Symbol("log3_2"))
            if v != 0:
                cutfin[mono] = sp.expand(cutfin.get(mono, 0) + v)
                cut_T[mono] = sp.expand(cut_T.get(mono, 0) + v)
            dv = table.integrate_divergence(coef, m).sym()
            if dv != 0:
                cutdiv[mono] = sp.expand(cutdiv.get(mono, 0) + dv)
    cut_Q = {}
    for m, c in (("1", 1), ("3", 2)):
        f = integrate_poly(S, num[f"Q_cut{m}"], lambda x: bub.cut_fin(x, c)); acc(cutfin, f); acc(cut_Q, f)
        acc(cutdiv, integrate_poly(S, num[f"Q_cut{m}"], lambda x: bub.cut_div(x, c)))
        acc(cutfin_1, integrate_poly(S, num[f"B1_cut{m}"], lambda x: bub.cut_fin(x, c)))
        acc(cutdiv_1, integrate_poly(S, num[f"B1_cut{m}"], lambda x: bub.cut_div(x, c)))
    A_O, B_O, B2_O, cutfin, cutdiv, A_1, B_1, cutfin_1, cutdiv_1, cut_T, cut_Q = map(
        clean, (A_O, B_O, B2_O, cutfin, cutdiv, A_1, B_1, cutfin_1, cutdiv_1, cut_T, cut_Q))
    res = {"pair": [X, dX, Y, dY], "theory": theory, "sectors": list(sectors), "odd_source_eta": odd,
           "gauge": GKEY, "units": "1/(16 pi^2); gl(2) colours E01 at p1=b, E10 at p2=c; single leg at -p0=b+c (E00)",
           "conventions": "O^(1) = +T - Q - B1 graphs (article d_P); O^CT_1(eps) = A_O log(eps) - B_O/eps; "
                          "cut contributions are contributions to s_1 O; for odd O every polynomial carries eta "
                          "and s_1(O) = -(eta coefficient)",
           "numerator_terms": {k: len(v) for k, v in num.items()},
           "numerators": {k: show(md, v) for k, v in num.items() if len(v) <= 400},
           "unmarked_log(L/eps)_A_O": show_sym(md, A_O), "unmarked_1/eps_B_O": show_sym(md, B_O),
           "unmarked_1/eps^2": show_sym(md, B2_O),
           "cut_finite": show_sym(md, cutfin), "cut_finite_triangles": show_sym(md, cut_T),
           "cut_finite_quartic_bubbles": show_sym(md, cut_Q), "cut_1/eps": show_sym(md, cutdiv),
           "2to1_unmarked_log": show_sym(md, A_1), "2to1_unmarked_1/eps": show_sym(md, B_1),
           "2to1_cut_finite": show_sym(md, cutfin_1), "2to1_cut_1/eps": show_sym(md, cutdiv_1)}
    res["seconds"] = round(time.time() - t0, 1)
    tag = f"{X}{dX}_{Y}{dY}_{theory}"
    dump(OUT / f"op_{tag}.json", res)
    print(tag, "A_O", len(A_O), "B_O", len(B_O), "cut", len(cutfin), "cutdiv", len(cutdiv), "2to1", len(A_1),
          len(B_1), len(cutfin_1), "s", res["seconds"], flush=True)
    return res


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    X, dX, Y, dY = (args + ["", "", "", ""])[:4]
    if dX == "-":
        dX = ""
    if dY == "-":
        dY = ""
    theory = args[4] if len(args) > 4 else "matter"
    run(X, dX, Y, dY, theory, "--no-triangle-cut" not in sys.argv)
