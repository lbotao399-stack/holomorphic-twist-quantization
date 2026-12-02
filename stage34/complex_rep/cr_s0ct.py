#!/usr/bin/env python3
"""Stage 34 / complex_rep, Step 1: (s_0 O)^CT_1 for an open-colour two-letter monomial O = X^{cX} Y^{cY} of the
restricted theory (both attachments, i.e. the full local operator), standard gauge G0, all sectors (y, ybar formal).

P = s_0 O = {S_3, O} is a three-letter local operator; its one-loop two-leg log counterterm comes from bubbles in which
two letters of P close a loop through one cubic vertex I and the third letter (from O or from S_3) is a spectator
(stage31/oneloop/step13_s0ct.py, same placements, weight -w, w = 1/2):
   spectator at p2:  P(p2, k1, -k2), I(-k1, k2, p1);     spectator at p1:  P(p1, k1, -k4), I(-k1, k4, p2).
All colours are enumerated (contracted mode, loop lines, spectator, output), the block filter keeps allowed fields.
Output per output-colour pair: A_P (log(L/eps)), B_P (1/eps);  (s_0 O)^CT_1(eps) = A_P log(eps) - B_P/eps.
Usage: python3 cr_s0ct.py NG NT X Y cX cY [cX cY ...]   -> out/s0ct_NG{NG}NT{NT}_{X}_{Y}.json (merged)
"""
import itertools, json, sys, time
import sympy as sp

import cr_engine as CE

E, Exact = CE.E, CE.Exact
MODES = {"k1": (1, 0, 0), "k2": (1, -1, 0), "k3": (1, -1, -1), "k4": (1, 0, -1), "k5": (1, 0, 1), "k6": (1, 1, 0),
         "p1": (0, 1, 0), "p2": (0, 0, 1), "p0": (0, -1, -1)}
PLACE = {
    "spec2": [(("k1", "-k2", "-p1"), ("p1", "p2"), "p1"),
              (("p2", "-k2", "k3"), ("-k3", "k1"), "-k3"),
              (("p2", "k1", "-k5"), ("k5", "-k2"), "k5")],
    "spec1": [(("k1", "-k4", "-p2"), ("p2", "p1"), "p2"),
              (("p1", "-k4", "k3"), ("-k3", "k1"), "-k3"),
              (("p1", "k1", "-k6"), ("k6", "-k4"), "k6")],
}
LOOP = {"spec2": (("k1", "k2"), ["-k1", "k2", "p1"], ["p2", "k1", "-k2"], "p1", "p2"),
        "spec1": (("k1", "k4"), ["-k1", "k4", "p2"], ["p1", "k1", "-k4"], "p2", "p1")}
W = Exact.const(sp.Rational(1, 2))


def run_component(md, X, Y, cX, cY):
    S = md.S
    num = {}
    eta = {(md.eta,): Exact.const(1)}
    odd = (CE.LETTER_PARITY[X] + CE.LETTER_PARITY[Y]) % 2 == 1
    cols = CE.colours()
    for spec in ("spec2", "spec1"):
        (l1, l2), Imodes, Pmodes, outm, specm = LOOP[spec]
        for smodes, omodes, u in PLACE[spec]:
            for (mx, my) in ((omodes[0], omodes[1]), (omodes[1], omodes[0])):
                md.set_colour(mx.lstrip("-"), cX if not mx.startswith("-") else CE.rev(cX))
                md.set_colour(my.lstrip("-"), cY if not my.startswith("-") else CE.rev(cY))
                O = S.mul(CE.letter(md, X, mx), CE.letter(md, Y, my))
                if odd:
                    O = S.mul(eta, O)
                fixed = {m.lstrip("-") for m in (mx, my)}
                free = [m for m in smodes if m.lstrip("-") not in fixed]
                for fc in itertools.product(cols, repeat=len(free)):
                    # (re)set the colours of O's two modes: the output mode may have been changed below
                    md.set_colour(mx.lstrip("-"), cX if not mx.startswith("-") else CE.rev(cX))
                    md.set_colour(my.lstrip("-"), cY if not my.startswith("-") else CE.rev(cY))
                    for m, c in zip(free, fc):
                        md.set_colour(m.lstrip("-"), c if not m.startswith("-") else CE.rev(c))
                    if not CE.trace_nonzero([md.colour[m] for m in smodes]):
                        continue
                    V3 = CE.vertex(md, list(smodes))
                    if not V3:
                        continue
                    P = E.keep_external(md, E.cut(md, u, V3, O), Pmodes)
                    if not P:
                        continue
                    cspec = md.colour[specm]
                    for co in cols:
                        md.set_colour(outm, co)
                        if not CE.trace_nonzero([md.colour[m] for m in Imodes]):
                            continue
                        I = CE.vertex(md, Imodes)
                        if not I:
                            continue
                        gr = E.propagate(md, l1, "G0", E.propagate(md, l2, "G0", S.mul(P, I)))
                        gr = E.keep_external(md, gr, ["p1", "p2"])
                        if not gr:
                            continue
                        key = (spec, (co, cspec) if spec == "spec2" else (cspec, co))
                        num[key] = S.add(num.get(key, {}), S.scale(-W, gr))
    out = {}
    for (spec, oc), poly in num.items():
        shift = list(E.BSYM) if spec == "spec2" else list(E.CSYM)
        I = E.Integrator([[0, 0, 0, 0], shift])
        k = f"{oc[0][0]}{oc[0][1]}|{oc[1][0]}{oc[1][1]}"
        d = out.setdefault(k, {"A_P": {}, "B_P": {}})
        for mono, v in E.integrate_poly(S, poly, I.un_log).items():
            d["A_P"][mono] = sp.expand(d["A_P"].get(mono, 0) + v)
        for mono, v in E.integrate_poly(S, poly, I.un_div).items():
            d["B_P"][mono] = sp.expand(d["B_P"].get(mono, 0) + v)
    res = {}
    for k, d in out.items():
        rec = {"A_P log(L/eps)": CE.show_sym(md, {m: v for m, v in d["A_P"].items() if v != 0}),
               "B_P 1/eps": CE.show_sym(md, {m: v for m, v in d["B_P"].items() if v != 0})}
        if rec["A_P log(L/eps)"] or rec["B_P 1/eps"]:
            res[k] = rec
    return {"odd_source_eta": odd, "outputs": res}


def main():
    a = sys.argv[1:]
    NG, NT, X, Y = int(a[0]), int(a[1]), a[2], a[3]
    CE.configure(NG, NT)
    cl = a[4:]
    pairs = [((int(cl[i][0]), int(cl[i][1])), (int(cl[i + 1][0]), int(cl[i + 1][1]))) for i in range(0, len(cl), 2)]
    md = CE.BlockGenModes(MODES)
    path = CE.OUT / f"s0ct_NG{NG}NT{NT}_{X}_{Y}.json"
    res = json.load(open(path)) if path.exists() else {"pair": [X, Y], "NG": NG, "NT": NT, "configs": {}}
    t0 = time.time()
    for cX, cY in pairs:
        key = f"{cX[0]}{cX[1]}|{cY[0]}{cY[1]}"
        if key in res["configs"]:
            continue
        t1 = time.time()
        r = run_component(md, X, Y, cX, cY)
        r["seconds"] = round(time.time() - t1, 1)
        res["configs"][key] = r
        print(key, len(r["outputs"]), r["seconds"], round(time.time() - t0, 1), flush=True)
        CE.dump(path, res)


if __name__ == "__main__":
    main()
