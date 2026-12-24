#!/usr/bin/env python3
"""Stage 34 / gauge_family: the sigma-dependent part of the counterterm (s_0 O)^CT_1 of the classical variation
P = s_0 O = {S_3, O} of a two-letter operator O = tr(X Y), two-leg output; mirrors stage31/oneloop/step13_s0ct.py
(same modes, colours, weight -w, w = 1/2), so that (s_0 O)^CT(sigma) = (s_0 O)^CT(1) [stage31 s0ct_*.json] + delta.

P is built at tree level with the contact kernel (sigma-independent).  Its one-loop two-leg graphs are bubbles:
two letters of P close a loop through one cubic vertex I, the third letter is a spectator.  delta consists of
  (D) the bubbles with at least one loop line dG = G_sigma - G0;
  (I) the bubbles with d_susy two-point vertices on loop lines (lines G_sigma).
With --cut also delta of the cut bubbles of P (two-leg part of s_1(s_0 O)), needed for the closure
s_0 s_1 + s_1 s_0 = 0 on non-closed O.
Usage: python3 s0ct_sigma.py X dX Y dY [gauge|matter] [--cut]
"""
import itertools, sys, time
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, Exact, chain, dsusy_vertex, acc_sym, clean_sym, show_sym, dump, OUT
from op_sigma import OpModes, open_operator

MODES = {"k1": (1, 0, 0), "k1x": (1, 0, 0), "k2": (1, -1, 0), "k2x": (1, -1, 0), "k3": (1, -1, -1),
         "k4": (1, 0, -1), "k4x": (1, 0, -1), "k5": (1, 0, 1), "k6": (1, 1, 0), "p1": (0, 1, 0), "p2": (0, 0, 1),
         "p0": (0, -1, -1)}
# stage31 PLACE with the loop-leg names as parameters (L1 = first loop mode, L2 = second, as in P(spec, L1, -L2))
def place(spec, L1, L2):
    if spec == "spec2":
        return [((L1, "-" + L2, "-p1"), ("p1", "p2"), "p1"),
                (("p2", "-" + L2, "k3"), ("-k3", L1), "-k3"),
                (("p2", L1, "-k5"), ("k5", "-" + L2), "k5")]
    return [((L1, "-" + L2, "-p2"), ("p2", "p1"), "p2"),
            (("p1", "-" + L2, "k3"), ("-k3", L1), "-k3"),
            (("p1", L1, "-k6"), ("k6", "-" + L2), "k6")]


LOOP = {"spec2": ("k2", "p1", "p2"), "spec1": ("k4", "p2", "p1")}     # (second loop line, I output, spectator)
CUT = False


def run(X, dX, Y, dY, theory, ncol=2, ext_colours=None, modes_cls=None, open_op=None, tag_suffix="", visit_graph=None):
    t0 = time.time()
    sectors = {"gauge": ("pure_gauge", "gauge_matter"), "matter": E.SECTORS_ALL}[theory]
    md = (modes_cls or OpModes)(MODES)
    S = md.S
    W = Exact.const(sp.Rational(1, 2))
    xc = ext_colours or {"p1": (0, 1), "p2": (1, 0), "p0": (0, 0)}
    for m, cc in xc.items():
        md.set_colour(m, cc)
    O12 = md.operator(X, dX, Y, dY, "p1", "p2")
    odd = S.parity(O12) == 1
    eta = {(md.eta,): Exact.const(1)}
    C4 = list(itertools.product(range(ncol), repeat=2))
    num = {}
    Psize = {}

    def add(key, poly):
        if poly:
            num[key] = S.add(num.get(key, {}), poly)

    VC = {}                     # vertices keyed by modes and colours (objects kept alive: cache keys use id())

    def vtx(modes):
        key = ("I", tuple(modes), tuple(md.colour[m] for m in modes))
        if key not in VC:
            VC[key] = E.vertex(md, modes, sectors)
        return VC[key]

    def dvtx(m1, m2):
        key = ("D", m1, m2, md.colour[m1], md.colour[m2])
        if key not in VC:
            VC[key] = dsusy_vertex(md, m1, m2)
        return VC[key]

    def build_P(spec, L1, L2, pmodes):
        P = {}
        for smodes, omodes, u in place(spec, L1, L2):
            for cu in C4:
                md.set_colour(u.lstrip("-"), cu)
                (i1, j1), (i2, j2) = md.colour[omodes[0]], md.colour[omodes[1]]
                if open_op is None:
                    if not (j1 == i2 and j2 == i1):
                        continue
                    O = md.operator(X, dX, Y, dY, *omodes)
                else:
                    O = open_operator(md, X, dX, Y, dY, omodes, open_op)
                    if not O:
                        continue
                if odd:
                    O = S.mul(eta, O)
                V3 = vtx(list(smodes))
                if not V3:
                    continue
                P = S.add(P, E.keep_external(md, E.cut(md, u, V3, O), pmodes))
            md.set_colour("p1", xc["p1"]); md.set_colour("p2", xc["p2"])
        return P

    for spec in ("spec2", "spec1"):
        l2, iout, specm = LOOP[spec]
        for ca, cb in itertools.product(C4, C4):
            md.set_colour("k1", ca); md.set_colour("k1x", ca)
            md.set_colour(l2, cb); md.set_colour(l2 + "x", cb)
            Pcache, ccache, alive = {}, {}, []      # 'alive' keeps vertex objects (cache keys use id())
            for ins in [frozenset(s) for r in range(3) for s in itertools.combinations((1, 2), r)]:
                L2 = l2 + "x" if 2 in ins else l2
                if L2 not in Pcache:
                    Pcache[L2] = build_P(spec, "k1", L2, [specm, "k1", "-" + L2])
                    md.set_colour("k1", ca); md.set_colour("k1x", ca)
                    md.set_colour(l2, cb); md.set_colour(l2 + "x", cb)
                P = Pcache[L2]
                Psize[spec] = Psize.get(spec, 0) + (len(P) if not ins else 0)
                if not P:
                    continue
                verts, edges = [P], ["k1"]
                last = "k1"
                if 1 in ins:
                    verts.append(dvtx("-k1", "k1x")); edges.append("k1x"); last = "k1x"
                verts.append(vtx(["-" + last, l2, iout])); edges.append(l2)
                if 2 in ins:
                    verts.append(dvtx("-" + l2, l2 + "x")); edges.append(l2 + "x")
                alive.append(verts)
                if any(not v for v in verts):
                    continue
                nE = len(edges)
                if visit_graph is not None:
                    visit_graph(md, spec, ins, verts, edges, W)
                    continue
                cuts = [None] + (list(range(nE)) if CUT else [])
                for cut_at in cuts:
                    tag = "un" if cut_at is None else cut_at + 1
                    sign = -W                    # unmarked and cut: -w chain (stage31: -w dP dP (P I), +w dP {I,P}_K)
                    # G_sigma = G0 + (sigma - 1) E on every uncut line; terms with no E line are the sigma = 1 graphs
                    # (class D: stage31) or cancel in the sum over cut placements (class I)
                    uncut = [i for i in range(nE) if i != cut_at]
                    for choice in itertools.product(("G0p", "E"), repeat=len(uncut)):
                        nEl = choice.count("E")
                        if nEl == 0:
                            continue
                        keys = ["G0p"] * nE
                        for i, k in zip(uncut, choice):
                            keys[i] = k
                        r = E.keep_external(md, chain(md, verts, edges, keys, cut_at, cache=ccache), ["p1", "p2"])
                        if r:
                            add(("I" if ins else "D", spec, ins, tag), S.scale(sign * Exact.const((SE.SIG - 1) ** nEl), r))
            SE._DG_CACHE.clear(); SE._ES_CACHE.clear()
        print(spec, Psize, {f"{k[0]}{k[1]}{sorted(k[2])}{k[3]}": len(v) for k, v in num.items()},
              round(time.time() - t0, 1), flush=True)

    if visit_graph is not None:
        return

    out = {}
    integ = {}
    for key, poly in num.items():
        cls, spec, ins, tag = key
        l2 = LOOP[spec][0]
        edges = ["k1"] + (["k1x"] if 1 in ins else []) + [l2] + ([l2 + "x"] if 2 in ins else [])
        if tuple(edges) not in integ:
            integ[tuple(edges)] = E.Integrator(SE.shifts_of(md, edges))
        I = integ[tuple(edges)]
        if tag == "un":
            out[key] = {"log": E.integrate_poly(S, poly, I.un_log), "div": E.integrate_poly(S, poly, I.un_div)}
        else:
            out[key] = {"fin": E.integrate_poly(S, poly, lambda x: I.cut_fin(x, tag)),
                        "div": E.integrate_poly(S, poly, lambda x: I.cut_div(x, tag))}

    def collect(pred, field):
        dd = {}
        for k, part in out.items():
            if pred(*k) and field in part:
                acc_sym(dd, part[field])
        return clean_sym(dd)

    res = {"pair": [X, dX, Y, dY], "theory": theory, "sectors": list(sectors), "odd_source_eta": odd,
           "P monomials (no insertion, summed over colours)": Psize,
           "convention": "(s_0 O)^CT_1(eps) = A_P log(eps) - B_P/eps; units 1/(16 pi^2); delta = sigma - (sigma=1)",
           "numerator_terms": {f"{k[0]}|{k[1]}|{sorted(k[2])}|{k[3]}": len(v) for k, v in num.items()}}
    for cls in ("D", "I", "all"):
        pc = (lambda c, cls=cls: c == cls or cls == "all")
        res[f"delta_A_P_log[{cls}]"] = show_sym(md, collect(lambda c, s, i, t: pc(c) and t == "un", "log"))
        res[f"delta_B_P_1/eps[{cls}]"] = show_sym(md, collect(lambda c, s, i, t: pc(c) and t == "un", "div"))
        if CUT:
            res[f"delta_s1P_cut_finite[{cls}]"] = show_sym(md, collect(lambda c, s, i, t: pc(c) and t != "un", "fin"))
            res[f"delta_s1P_cut_1/eps[{cls}]"] = show_sym(md, collect(lambda c, s, i, t: pc(c) and t != "un", "div"))
    res["seconds"] = round(time.time() - t0, 1)
    tag = f"{X}{dX}_{Y}{dY}_{theory}" + ("_cut" if CUT else "") + tag_suffix
    dump(OUT / f"s0sig_{tag}.json", res)
    print(tag, {k: len(v) for k, v in res.items() if isinstance(v, list)}, res["seconds"], flush=True)
    return res


if __name__ == "__main__":
    args = sys.argv[1:]
    CUT = "--cut" in args
    args = [a for a in args if not a.startswith("--")]
    X, dX, Y, dY = (args + ["", "", "", ""])[:4]
    dX = "" if dX == "-" else dX
    dY = "" if dY == "-" else dY
    run(X, dX, Y, dY, args[4] if len(args) > 4 else "matter")
