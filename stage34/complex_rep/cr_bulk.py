#!/usr/bin/env python3
"""Stage 34 / complex_rep, Step 0 (bilinear) for the restricted theory: bulk one-loop counterterms and QME defect.

As stage31/oneloop/step0_bubbles.py, with the block-restricted engine and an open external colour: leg p1 = b with
colour (u, v), leg -p1 with (v, u); all NT^2 internal colours on both lines (the filter keeps the allowed fields),
sectors pure_gauge, gauge_matter, W, Wbar (y, ybar formal), standard gauge G0.
  cut bubbles      w sum_m d_{P_o}{I1, I2}_{Kcheck_m}      -> QME defect O_1^(2) (finite: rational + log 2; 1/eps)
  unmarked bubble  w d_P d_P (I1 I2),  quartic tadpole -w d_P S_4    -> G = A log(L/eps) + B/eps,
                   S^CT_1(eps) = -A log(eps) + B/eps
  checks: M O_1 = 0, div lock div(cut) + M B = 0, M A = 0, class Pi Pi O_1 = 0, F = K O_1 with M F = O_1.
Colour types: gauge (0,1), gauge (0,0) [u(1) part of gl(2) included], Q (0,a), Qt (a,0), S (a,a), a = NG.
Usage: python3 cr_bulk.py NG NT u v   -> out/bulk_NG{NG}NT{NT}_{u}{v}.json
"""
import itertools, json, sys, time
import sympy as sp

import cr_engine as CE

E, Exact = CE.E, CE.Exact
MODES = {"k1": (1, 0, 0), "k2": (1, -1, 0), "p1": (0, 1, 0)}
EXT = ["p1", "-p1"]
W = Exact.const(sp.Rational(1, 2))


def reflect(md, poly):
    return E.substitute(md, poly, {"p1": "-p1", "-p1": "p1", "k1": "k1", "-k1": "-k1", "k2": "k2", "-k2": "-k2"},
                        {b: -b for b in E.BSYM})


def run(NG, NT, col):
    t0 = time.time()
    CE.configure(NG, NT)
    md = CE.BlockGenModes(MODES)
    S = md.S
    md.set_colour("p1", col)
    num = {"cut1": {}, "cut2": {}, "unmarked": {}, "tadpole": {}}
    for c1, c2 in itertools.product(CE.colours(), repeat=2):
        if not (CE.trace_nonzero([CE.rev(c1), c2, col]) and CE.trace_nonzero([c1, CE.rev(c2), CE.rev(col)])):
            continue
        md.set_colour("k1", c1)
        md.set_colour("k2", c2)
        I1 = CE.vertex(md, ["-k1", "k2", "p1"])
        I2 = CE.vertex(md, ["k1", "-k2", "-p1"])
        if not I1 or not I2:
            continue
        c1p = E.propagate(md, "k2", "G0", E.cut(md, "k1", I1, I2))
        c2p = E.propagate(md, "k1", "G0", E.cut(md, "k2", I1, I2))
        un = E.propagate(md, "k1", "G0", E.propagate(md, "k2", "G0", S.mul(I1, I2)))
        for key, val in (("cut1", c1p), ("cut2", c2p), ("unmarked", un)):
            num[key] = S.add(num[key], S.scale(W, E.keep_external(md, val, EXT)))
    for c1 in CE.colours():
        if not CE.trace_nonzero([c1, CE.rev(c1), col, CE.rev(col)]):
            continue
        md.set_colour("k1", c1)
        Q4 = CE.quartic(md, ["k1", "-k1", "p1", "-p1"])
        if Q4:
            num["tadpole"] = S.add(num["tadpole"], E.keep_external(md, S.scale(-W, E.propagate(md, "k1", "G0", Q4)), EXT))
    bub = E.Integrator([[0, 0, 0, 0], list(E.BSYM)])
    tadI = E.Integrator([[0, 0, 0, 0]])
    acc = lambda d, s: [d.__setitem__(m, sp.expand(d.get(m, 0) + v)) for m, v in s.items()]
    cut_fin, cut_div = {}, {}
    for key, c in (("cut1", 1), ("cut2", 2)):
        acc(cut_fin, E.integrate_poly(S, num[key], lambda x: bub.cut_fin(x, c)))
        acc(cut_div, E.integrate_poly(S, num[key], lambda x: bub.cut_div(x, c)))
    A = E.integrate_poly(S, num["unmarked"], bub.un_log)
    B = E.integrate_poly(S, num["unmarked"], bub.un_div)
    B2 = E.integrate_poly(S, num["unmarked"], bub.un_div2)
    acc(A, E.integrate_poly(S, num["tadpole"], tadI.un_log))
    acc(B, E.integrate_poly(S, num["tadpole"], tadI.un_div))
    acc(B2, E.integrate_poly(S, num["tadpole"], tadI.un_div2))
    clean = lambda d: {m: v for m, v in d.items() if v != 0}
    cut_fin, cut_div, A, B, B2 = map(clean, (cut_fin, cut_div, A, B, B2))
    log2 = sp.Symbol("log2")
    O_rat = clean({m: sp.expand(v.subs(log2, 0)) for m, v in cut_fin.items()})
    O_log = clean({m: sp.expand(v.coeff(log2)) for m, v in cut_fin.items()})
    Ex = E.to_exact
    M = E.free_derivation(md, EXT)
    res = {"NG": NG, "NT": NT, "colour p1": list(col), "gauge": "G0",
           "units": "1/(16 pi^2); S^CT_1 = -A log(eps) + B/eps",
           "numerator_terms": {k: len(v) for k, v in num.items()},
           "defect_finite_rational": CE.show_sym(md, O_rat), "defect_finite_log2": CE.show_sym(md, O_log),
           "cut_graphs_1/eps": CE.show_sym(md, cut_div), "G_log(L/eps)_coefficient_A": CE.show_sym(md, A),
           "G_1/eps_coefficient_B": CE.show_sym(md, B), "G_1/eps^2_coefficient": CE.show_sym(md, B2)}
    chk = {"M O_rat = 0": not M(Ex(O_rat)), "M O_log2 = 0": not M(Ex(O_log)),
           "div lock: div(cut) + M B = 0": not S.add(Ex(cut_div), M(Ex(B))),
           "M A = 0": not M(Ex(A)), "no 1/eps^2": not B2}
    for name, d in (("rat", O_rat), ("log2", O_log)):
        P = Ex(d)
        cls = E.pi_automorphism(md, EXT)(P)
        chk[f"class Pi Pi O_{name} = 0"] = not S.clean(cls)
        if not S.clean(cls):
            K = E.homotopy_K(md, EXT)
            F = K(P)
            Fs = S.scale(Exact.const(sp.Rational(1, 2)), S.add(F, reflect(md, F)))
            chk[f"M F_{name} = O_{name}"] = not S.sub(M(Fs), P)
            res[f"F_{name}"] = CE.show(md, Fs)
    # the log counterterm A: class and primitive (field redefinition generator G with M G = A on the bilinear)
    PA = Ex(A)
    clsA = S.clean(E.pi_automorphism(md, EXT)(PA))
    chk["class Pi Pi A = 0 (log counterterm M-exact on the bilinear)"] = not clsA
    res["class_A"] = CE.show(md, clsA)
    K = E.homotopy_K(md, EXT)
    GA = K(PA)
    GAs = S.scale(Exact.const(sp.Rational(1, 2)), S.add(GA, reflect(md, GA)))
    chk["M G_A = A"] = not S.sub(M(GAs), PA)
    res["G_A (M G_A = A)"] = CE.show(md, GAs)
    res["checks"] = chk
    res["seconds"] = round(time.time() - t0, 1)
    CE.dump(CE.OUT / f"bulk_NG{NG}NT{NT}_{col[0]}{col[1]}.json", res)
    print(col, json.dumps(chk), res["numerator_terms"], res["seconds"], flush=True)
    return res


if __name__ == "__main__":
    NG, NT, u, v = map(int, sys.argv[1:5])
    run(NG, NT, (u, v))
