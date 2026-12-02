#!/usr/bin/env python3
"""Stage 36 copy of stage31/oneloop/step13_s0ct.py (the counterterm (s_0 O)^CT_1 of P = s_0 O on two legs), with
(i) the 1/eps^2 coefficient B2_P of the bubbles (needed with derivative letters), (ii) the gauge key GKEY (env),
(iii) output in stage36/ch6_2_4_5/out.  Convention: (s_0 O)^CT_1(eps) = A_P log eps - B_P/eps - B2_P/eps^2.
Original docstring follows.
Stage 31, Step 1: the counterterm (s_0 O)^CT_1 of the classical variation P = s_0 O of a two-letter operator
O = tr(X Y), on the two-leg output (order g^2), standard gauge G_0.

P = M O + {S_3, O} + {S_4, O}; M O = 0 for iota-column letters and {S_4, O} = 0 for these letters (their conjugates
c^dd, lambda_-, phibar^dd, psi_+^dd, Fbar do not occur in S_4), so P = {S_3, O} is a local three-letter operator:
P(m1,m2,m3) = sum over the letter m_c of O left uncontracted of {S_3(m_a, m_b, -u), O(u, m_c)}_u, summed over the
colour of the contracted mode u.  Its one-loop two-leg graphs are bubbles: two letters of P close a loop through one
cubic vertex I, the third letter is a spectator (it can come from O or from S_3):
   spectator at p2:  P(p2, k1, -k2) and I(-k1, k2, p1),   lines k1 = q, k2 = q - b;
   spectator at p1:  P(p1, k1, -k4) and I(-k1, k4, p2),   lines k1 = q, k4 = q - c;
each with the factor -w (one extra vertex of -S/hbar; w = 1/2 for the symmetric bubble configuration).
Output: A_P (log(L/eps)) and B_P (1/eps); (s_0 O)^CT_1(eps) = A_P log(eps) - B_P/eps.
With --cut also the cut bubbles of P (the two-leg part of s_1(s_0 O)), for the check s_0 s_1 + s_1 s_0 = 0.
Usage: python3 step13_s0ct.py X dX Y dY [pure|gauge|matter] [--cut]   ('-' = no derivative)
"""
import itertools, sys, time
import sympy as sp

import os
from pathlib import Path as _P
sys.path.insert(0, str(_P(__file__).resolve().parents[2] / 'stage31' / 'oneloop'))
GKEY = os.environ.get('GKEY', 'G0')
import ol_engine as E
E.OUT = _P(__file__).resolve().parent / 'out'
from ol_engine import Exact, Integrator, integrate_poly, keep_external, propagate, cut, show_sym, show, dump
OUT = E.OUT

QP, MC = E.QP, E.MC


class SModes(E.GenModes):
    letter = QP.PairModes.letter

    def tree_operator(self, X, dX, Y, dY, m1, m2):
        S = self.S
        out = {}
        for mX, mY in ((m1, m2), (m2, m1)):
            out = S.add(out, S.mul(self.letter(X, mX, dX), self.letter(Y, mY, dY)))
        return out


CUT = False
MODES = {"k1": (1, 0, 0), "k2": (1, -1, 0), "k3": (1, -1, -1), "k4": (1, 0, -1), "k5": (1, 0, 1), "k6": (1, 1, 0),
         "p1": (0, 1, 0), "p2": (0, 0, 1), "p0": (0, -1, -1)}
# P at (spectator, loop1, loop2): list of (S_3 modes (a, b, -u), O modes (u, c), contraction mode u)
PLACE = {
    "spec2": [(("k1", "-k2", "-p1"), ("p1", "p2"), "p1"),
              (("p2", "-k2", "k3"), ("-k3", "k1"), "-k3"),
              (("p2", "k1", "-k5"), ("k5", "-k2"), "k5")],
    "spec1": [(("k1", "-k4", "-p2"), ("p2", "p1"), "p2"),
              (("p1", "-k4", "k3"), ("-k3", "k1"), "-k3"),
              (("p1", "k1", "-k6"), ("k6", "-k4"), "k6")],
}
LOOP = {"spec2": (("k1", "k2"), ["-k1", "k2", "p1"], ["p2", "k1", "-k2"]),
        "spec1": (("k1", "k4"), ["-k1", "k4", "p2"], ["p1", "k1", "-k4"])}


CHUNK_SPEC, CHUNK_CA = None, None   # optional chunking (memory): one spectator placement, one quarter of the colours


def run(X, dX, Y, dY, theory):
    t0 = time.time()
    sectors = {"pure": ("pure_gauge",), "gauge": ("pure_gauge", "gauge_matter"), "matter": E.SECTORS_ALL}[theory]
    md = SModes(MODES)
    S = md.S
    W = Exact.const(sp.Rational(1, 2))
    md.set_colour("p1", (0, 1)); md.set_colour("p2", (1, 0)); md.set_colour("p0", (0, 0))
    O12 = md.tree_operator(X, dX, Y, dY, "p1", "p2")
    odd = S.parity(O12) == 1
    eta = {(md.eta,): Exact.const(1)}
    M = E.free_derivation(md, ["p1", "p2"])
    num = {"spec2": {}, "spec1": {}}
    cutnum = {(spec, m): {} for spec in ("spec2", "spec1") for m in (1, 2)}
    Psize = {"spec2": 0, "spec1": 0}
    C4 = list(itertools.product(range(2), repeat=2))
    for spec in [x for x in ("spec2", "spec1") if CHUNK_SPEC in (None, x)]:
        (l1, l2), Imodes, Pmodes = LOOP[spec]
        for ica, (ca, cb) in enumerate(itertools.product(C4, C4)):
            if CHUNK_CA is not None and ica // 4 != CHUNK_CA:
                continue
            md.set_colour(l1, ca)
            md.set_colour(l2, cb)
            P = {}
            for smodes, omodes, u in PLACE[spec]:
                for cu in C4:
                    md.set_colour(u.lstrip("-"), cu)
                    # O = tr(X Y): its mode component carries tr(E_col(m1) E_col(m2))
                    (i1, j1), (i2, j2) = md.colour[omodes[0]], md.colour[omodes[1]]
                    if not (j1 == i2 and j2 == i1):
                        continue
                    O = md.tree_operator(X, dX, Y, dY, *omodes)
                    if odd:
                        O = S.mul(eta, O)
                    V3 = E.vertex(md, list(smodes), sectors)
                    if not V3:
                        continue
                    P = S.add(P, keep_external(md, cut(md, u, V3, O), Pmodes))
                md.set_colour("p1", (0, 1)); md.set_colour("p2", (1, 0))      # restore the external colours
            Psize[spec] += len(P)
            if not P:
                continue
            I = E.vertex(md, Imodes, sectors)
            gr = propagate(md, l1, GKEY, propagate(md, l2, GKEY, S.mul(P, I)))
            num[spec] = S.add(num[spec], S.scale(-W, keep_external(md, gr, ["p1", "p2"])))
            if CUT:
                # (s_1 P) on two legs: cut graphs +w d_P {I, P}_Kcheck (cut on one line, d_P on the other)
                for m, (lc, lo) in ((1, (l1, l2)), (2, (l2, l1))):
                    cg = propagate(md, lo, GKEY, cut(md, lc, I, P))
                    cutnum[(spec, m)] = S.add(cutnum[(spec, m)], S.scale(W, keep_external(md, cg, ["p1", "p2"])))
        print(spec, Psize, len(num[spec]), round(time.time() - t0, 1), flush=True)
    A_P, B_P, B2_P = {}, {}, {}
    for spec, shift in (("spec2", list(E.BSYM)), ("spec1", list(E.CSYM))):
        I = Integrator([[0, 0, 0, 0], shift])
        for mono, v in integrate_poly(S, num[spec], I.un_log).items():
            A_P[mono] = sp.expand(A_P.get(mono, 0) + v)
        for mono, v in integrate_poly(S, num[spec], I.un_div).items():
            B_P[mono] = sp.expand(B_P.get(mono, 0) + v)
        for mono, v in integrate_poly(S, num[spec], I.un_div2).items():
            B2_P[mono] = sp.expand(B2_P.get(mono, 0) + v)
    A_P = {m: v for m, v in A_P.items() if v != 0}
    B_P = {m: v for m, v in B_P.items() if v != 0}
    B2_P = {m: v for m, v in B2_P.items() if v != 0}
    s1P, s1Pdiv = {}, {}
    if CUT:
        for spec, shift in (("spec2", list(E.BSYM)), ("spec1", list(E.CSYM))):
            I = Integrator([[0, 0, 0, 0], shift])
            for m in (1, 2):
                for mono, v in integrate_poly(S, cutnum[(spec, m)], lambda x: I.cut_fin(x, m)).items():
                    s1P[mono] = sp.expand(s1P.get(mono, 0) + v)
                for mono, v in integrate_poly(S, cutnum[(spec, m)], lambda x: I.cut_div(x, m)).items():
                    s1Pdiv[mono] = sp.expand(s1Pdiv.get(mono, 0) + v)
        s1P = {m: v for m, v in s1P.items() if v != 0}
        s1Pdiv = {m: v for m, v in s1Pdiv.items() if v != 0}
    res = {"pair": [X, dX, Y, dY], "theory": theory, "sectors": list(sectors), "odd_source_eta": odd,
           "M O = 0": not M(O12), "P monomials (summed over colours)": Psize,
           "numerator_terms": {k: len(v) for k, v in num.items()},
           "(s0O)_log(L/eps)_A_P": show_sym(md, A_P), "(s0O)_1/eps_B_P": show_sym(md, B_P), "(s0O)_1/eps^2_B2_P": show_sym(md, B2_P), "gauge": GKEY,
           "cut graphs of P = s_0 O on two legs (s_1 P)^(2), finite": show_sym(md, s1P) if CUT else "not computed",
           "cut graphs of P, 1/eps": show_sym(md, s1Pdiv) if CUT else "not computed",
           "convention": "(s_0 O)^CT_1(eps) = A_P log(eps) - B_P/eps; units 1/(16 pi^2)",
           "seconds": round(time.time() - t0, 1)}
    tag = f"{X}{dX}_{Y}{dY}_{theory}" + (f"_chunk_{CHUNK_SPEC}_{CHUNK_CA}" if CHUNK_SPEC else "")
    dump(OUT / f"s0ct_{GKEY}_{tag}.json", res)
    print(tag, "P sizes", Psize, "A_P", len(A_P), "B_P", len(B_P), res["seconds"], flush=True)
    return res


if __name__ == "__main__":
    args = sys.argv[1:]
    X, dX, Y, dY = (args + ["", "", "", ""])[:4]
    dX = "" if dX == "-" else dX
    dY = "" if dY == "-" else dY
    CUT = "--cut" in sys.argv
    if "--spec" in sys.argv:
        CHUNK_SPEC = sys.argv[sys.argv.index("--spec") + 1]
        CHUNK_CA = int(sys.argv[sys.argv.index("--ca") + 1])
    pos, skip = [], False
    for a in args:
        if skip:
            skip = False
            continue
        if a in ("--spec", "--ca"):
            skip = True
            continue
        if not a.startswith("--"):
            pos.append(a)
    args = pos
    run(X, dX, Y, dY, args[4] if len(args) > 4 else "matter")
