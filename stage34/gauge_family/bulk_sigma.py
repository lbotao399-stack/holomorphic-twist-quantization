#!/usr/bin/env python3
"""Stage 34 / gauge_family, bulk bilinear part: the sigma-dependent part of the one-loop QME defect O_1^(2), of the
bulk counterterm S^CT_1 = -A_S log(eps) + B_S/eps, and of the QME-restoring finite counterterm -F_1, in the covariant
gauge family; mirrors stage31/oneloop/step0_bubbles.py (same modes, colours, weights w = 1/2), so that

    X(sigma) = X(sigma = 1) [stage31 out/step0_bubbles_matter.json] + delta X(sigma)   (this script).

Graphs: the bubble I2(k1,-k2,-p1) -k1- I1(-k1,k2,p1) -k2- I2 with
  (D) at least one line dG = G_sigma - G0 (cut on one line, or unmarked);
  (I) one or two d_susy two-point vertices on the loop lines (lines G_sigma), cut on any sub-line, or unmarked.
The quartic tadpole is sigma-independent (S_4 contains only V, phi, phibar; dG and the insertions only connect
c, D, D^dd, lambda_+ legs) and is not recomputed.
Outputs delta(cut graphs) (finite parts split into rational, log2, log3_2, log4_3; 1/eps), delta A_S, delta B_S,
and the checks M delta O_1 = 0, delta div lock, M delta A_S = 0, class of delta O_1 = 0, delta F_1 = K delta O_1.
Usage: python3 bulk_sigma.py [gauge|matter]
"""
import itertools, sys, time
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, MC, Exact, chain, dsusy_vertex, acc_sym, clean_sym, show_sym, show, dump, OUT

MODES = {"k1": (1, 0, 0), "k1x": (1, 0, 0), "k2": (1, -1, 0), "k2x": (1, -1, 0), "p1": (0, 1, 0)}
EXT = ["p1", "-p1"]
W = Exact.const(sp.Rational(1, 2))
LOGS = [sp.Symbol("log2"), sp.Symbol("log3_2"), sp.Symbol("log4_3"), sp.Symbol("log5_4")]


def layout(ins):
    """chain I2 -k1- [D -k1x-] I1 -k2- [D -k2x-] back to I2"""
    specs, edges = [], ["k1"]
    l1 = "k1"
    if 1 in ins:
        specs.append(("D", ["-k1", "k1x"])); edges.append("k1x"); l1 = "k1x"
    specs.append(("I1", ["-" + l1, "k2", "p1"]))
    edges.append("k2")
    l2 = "k2"
    if 2 in ins:
        specs.append(("D", ["-k2", "k2x"])); edges.append("k2x"); l2 = "k2x"
    return specs, edges, ["k1", "-" + l2, "-p1"]


def reflect(md, poly):
    return E.substitute(md, poly, {"p1": "-p1", "-p1": "p1", "k1": "k1", "-k1": "-k1", "k2": "k2", "-k2": "-k2",
                                   "k1x": "k1x", "-k1x": "-k1x", "k2x": "k2x", "-k2x": "-k2x"},
                        {b: -b for b in E.BSYM})


def split_logs(d):
    parts = {"rat": {}}
    for m, v in d.items():
        v = sp.expand(v)
        r = sp.expand(v.subs({L: 0 for L in LOGS}))
        if r != 0:
            parts["rat"][m] = r
        for L in LOGS:
            c = sp.expand(v.coeff(L))
            if c != 0:
                parts.setdefault(str(L), {})[m] = c
    return parts


def run(theory="matter"):
    t0 = time.time()
    sectors = {"gauge": ("pure_gauge", "gauge_matter"), "matter": E.SECTORS_ALL}[theory]
    md = E.GenModes(MODES)
    S = md.S
    num = {}

    def add(key, poly):
        if poly:
            num[key] = S.add(num.get(key, {}), poly)

    variants = [frozenset(s) for r in range(3) for s in itertools.combinations((1, 2), r)]
    for a, b, c, d in itertools.product(range(2), repeat=4):
        for m, cc in {"k1": (a, b), "k1x": (a, b), "k2": (c, d), "k2x": (c, d), "p1": (0, 1)}.items():
            md.set_colour(m, cc)
        for ins in variants:
            specs, edges, i2modes = layout(ins)
            I2 = E.vertex(md, i2modes, sectors)
            if not I2:
                continue
            verts = [I2]
            for typ, modes in specs:
                v = E.vertex(md, modes, sectors) if typ == "I1" else dsusy_vertex(md, *modes)
                if not v:
                    verts = None
                    break
                verts.append(v)
            if verts is None:
                continue
            nE = len(edges)
            for cut_at in [None] + list(range(nE)):
                tag = "un" if cut_at is None else cut_at + 1
                sign = W if cut_at is None else Exact.const(sp.Rational(-1, 2))
                if not ins:
                    uncut = [i for i in range(nE) if i != cut_at]
                    for choice in itertools.product(("G0p", "dG"), repeat=len(uncut)):
                        if "dG" not in choice:
                            continue
                        keys = ["G0p"] * nE
                        for i, k in zip(uncut, choice):
                            keys[i] = k
                        res = E.keep_external(md, chain(md, verts, edges, keys, cut_at), EXT)
                        add(("D", ins, tag), S.scale(sign, res))
                else:
                    res = E.keep_external(md, chain(md, verts, edges, ["Gs"] * nE, cut_at), EXT)
                    add(("I", ins, tag), S.scale(sign, res))
        SE._DG_CACHE.clear(); SE._ES_CACHE.clear()
        print("colour", (a, b, c, d), {f"{k[0]}{sorted(k[1])}{k[2]}": len(v) for k, v in num.items()},
              round(time.time() - t0, 1), flush=True)

    out = {}
    integ = {}
    for key, poly in num.items():
        cls, ins, tag = key
        specs, edges, _ = layout(ins)
        if tuple(edges) not in integ:
            integ[tuple(edges)] = E.Integrator(SE.shifts_of(md, edges))
        I = integ[tuple(edges)]
        if tag == "un":
            out[key] = {"log": E.integrate_poly(S, poly, I.un_log), "div": E.integrate_poly(S, poly, I.un_div),
                        "div2": E.integrate_poly(S, poly, I.un_div2)}
        else:
            out[key] = {"fin": E.integrate_poly(S, poly, lambda x: I.cut_fin(x, tag)),
                        "div": E.integrate_poly(S, poly, lambda x: I.cut_div(x, tag))}

    def collect(pred, field):
        dd = {}
        for k, part in out.items():
            if pred(*k) and field in part:
                acc_sym(dd, part[field])
        return clean_sym(dd)

    res = {"theory": theory, "sectors": list(sectors), "colour": "gl(2): E01 at p1=b, E10 at -p1",
           "units": "1/(16 pi^2); delta = (sigma) - (sigma=1); defect = lim [cut graphs + s_0 S^CT]; "
                    "G = unmarked graphs of -S_1[L] + S^CT; S^CT_1 = -A_S log eps + B_S/eps",
           "numerator_terms": {f"{k[0]}{sorted(k[1])}{k[2]}": len(v) for k, v in num.items()}}
    M = E.free_derivation(md, EXT)
    checks = {}
    for cls in ("D", "I", "all"):
        pc = (lambda c, i, t, cls=cls: c == cls or cls == "all")
        fin = collect(lambda c, i, t: pc(c, i, t) and t != "un", "fin")
        cdiv = collect(lambda c, i, t: pc(c, i, t) and t != "un", "div")
        A = collect(lambda c, i, t: pc(c, i, t) and t == "un", "log")
        B = collect(lambda c, i, t: pc(c, i, t) and t == "un", "div")
        B2 = collect(lambda c, i, t: pc(c, i, t) and t == "un", "div2")
        parts = split_logs(fin)
        res[f"delta_defect_finite[{cls}]"] = {k: show_sym(md, v) for k, v in parts.items()}
        res[f"delta_cut_1/eps[{cls}]"] = show_sym(md, cdiv)
        res[f"delta_A_S_log(L/eps)[{cls}]"] = show_sym(md, A)
        res[f"delta_B_S_1/eps[{cls}]"] = show_sym(md, B)
        res[f"delta_1/eps^2[{cls}]"] = show_sym(md, B2)
        if cls != "all":
            continue
        Ex = E.to_exact
        assert all(not (set(LOGS) & sp.sympify(v).free_symbols) for v in list(A.values()) + list(B.values()) + list(cdiv.values()))
        checks["M delta O_1 = 0 (each transcendental part)"] = all(not M(Ex(v)) for v in parts.values())
        checks["delta div lock: div(cut) + M delta B_S = 0"] = not S.add(Ex(cdiv), M(Ex(B)))
        res["delta_div_lock_residual"] = show(md, S.add(Ex(cdiv), M(Ex(B))))
        checks["M delta A_S = 0"] = not M(Ex(A))
        res["M_delta_A_S"] = show(md, M(Ex(A)))
        checks["no delta 1/eps^2"] = not B2
        K = E.homotopy_K(md, EXT)
        for name, dpart in parts.items():
            P = Ex(dpart)
            checks[f"reflection symmetric delta O_1[{name}]"] = not S.sub(reflect(md, P), P)
            cls_ = E.pi_automorphism(md, EXT)(P)
            checks[f"class Pi Pi delta O_1[{name}] = 0"] = not cls_
            if not cls_:
                F = K(P)
                Fs = S.scale(Exact.const(sp.Rational(1, 2)), S.add(F, reflect(md, F)))
                checks[f"M delta F[{name}] = delta O_1[{name}]"] = not S.sub(M(Fs), P)
                res[f"delta_F_{name}"] = show(md, Fs)
                res[f"delta_F_{name}_ghost_degrees"] = sorted({E.ghost_degree(md, m) for m in Fs})
    res["checks"] = checks
    res["seconds"] = round(time.time() - t0, 1)
    print(checks, flush=True)
    dump(OUT / f"bulksig_{theory}.json", res)
    return res


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "matter")
