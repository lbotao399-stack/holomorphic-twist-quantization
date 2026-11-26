#!/usr/bin/env python3
"""Stage 24: test the closed formula for s_1 on all letter pairs, all computed derivative patterns, both gauges.

Formula (one-loop fan, flat measure on R_1; Stage 16, arXiv:2611.24160), in momentum space with outputs E(p1), E'(p2):
   class[ tr X^{(dX)} Y^{(dY)} ]  =  sum_{E,E'} K_{XY->EE'} * eps(b,c) * 2 * int_{R_1} prod_{a in dX} i q0_a * prod_{a in dY} i q1_a
   R_1 = {alpha1 + beta0 <= 1} in [0,1]^2 (area 1/2),  q0 = (1-alpha1) b + beta0 c,  q1 = alpha1 b + (1-beta0) c,
   b = p1_{+a}, c = p2_{+a} (holomorphic components), eps(b,c) = b1 c2 - b2 c1.
K is fixed by the order-0 pattern; every other pattern is a prediction.  Reported per gauge.
Usage: python3 stage24/q1_formula.py  -> stage24/q1_formula.json
"""
from pathlib import Path
import json, re, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
from q1_analyze import hol_class, bp, cp

OUT = ROOT / "stage24" / "out"
a1, b0 = sp.symbols("alpha1 beta0", nonnegative=True)
q0 = [(1 - a1) * bp[i] + b0 * cp[i] for i in range(2)]
q1 = [a1 * bp[i] + (1 - b0) * cp[i] for i in range(2)]
EPS = bp[0] * cp[1] - bp[1] * cp[0]


def integrand(dX, dY, orient="d"):
    f = sp.Integer(1)
    qa, qb = (q0, q1) if orient == "d" else (q1, q0)
    for d in dX:
        f *= sp.I * qa[int(d) - 1]
    for d in dY:
        f *= sp.I * qb[int(d) - 1]
    return sp.expand(f)


def cell_integral(dX, dY, orient="d"):
    f = integrand(dX, dY, orient)
    return sp.expand(2 * sp.integrate(sp.integrate(sp.expand(f), (b0, 0, 1 - a1)), (a1, 0, 1)))


def cell_integrals(dX, dY, orient="d"):
    """2 x flat integral over the three centroid cells: e1 <-> alpha1 smallest, e3 <-> beta0 smallest, e2 <-> mu smallest"""
    f = integrand(dX, dY, orient)
    t = sp.Rational(1, 3)
    cA = 2 * sp.integrate(sp.integrate(f, (b0, a1, 1 - 2 * a1)), (a1, 0, t))      # alpha1 <= beta0, alpha1 <= mu
    cB = 2 * sp.integrate(sp.integrate(f, (a1, b0, 1 - 2 * b0)), (b0, 0, t))      # beta0 <= alpha1, beta0 <= mu
    tot = 2 * sp.integrate(sp.integrate(f, (b0, 0, 1 - a1)), (a1, 0, 1))
    return {"1": sp.expand(cA), "3": sp.expand(cB), "2": sp.expand(tot - cA - cB)}


def fit(files, X, Y, key):
    """orientation constants per output pair, solved from all patterns of total order <= 1"""
    kd, kr = sp.symbols("kd kr")
    eqs = {}
    for (XX, YY, dX, dY), r in files.items():
        if (XX, YY) != (X, Y) or len(dX) + len(dY) > 1:
            continue
        cls, _ = hol_class(r["gauges"][key]["class"]["rational"])
        for e in set(cls) | set(eqs):
            expr = sp.expand(cls.get(e, 0) - EPS * (kd * cell_integral(dX, dY, "d") + kr * cell_integral(dX, dY, "r")))
            eqs.setdefault(e, []).extend(sp.Poly(expr, *bp, *cp).coeffs() if expr != 0 else [])
    Kd, Kr = {}, {}
    for e, eq in eqs.items():
        sol = sp.solve(eq, [kd, kr], dict=True)
        assert sol, ("no orientation constants", X, Y, key, e)
        free = {kd, kr} - set(sol[0])                      # X = Y with too few patterns: only kd + kr is fixed
        Kd[e] = sp.simplify(sol[0].get(kd, kd).subs({x: 0 for x in free}))
        Kr[e] = sp.simplify(sol[0].get(kr, kr).subs({x: 0 for x in free}))
    return Kd, Kr


def load():
    files = {}
    for p in OUT.glob("q1_*.json"):
        r = json.load(open(p))
        X, dX, Y, dY = r["pair"]
        files[(X, Y, dX, dY)] = r
    return files


def main():
    files = load()
    report = {"formula": __doc__.split("Formula")[1].split("Usage")[0].strip(), "pairs": {}}
    ok_all = True
    pairs = sorted({(X, Y) for (X, Y, _, _) in files})
    for X, Y in pairs:
        entry = {}
        for key in ("G0", "GS"):
            base = files.get((X, Y, "", ""))
            if base is None:
                continue
            Kd, Kr = fit(files, X, Y, key)
            K = {e: (Kd[e], Kr[e]) for e in Kd}
            checks, ok, edges = {}, True, {}
            for (XX, YY, dX, dY), r in sorted(files.items()):
                if (XX, YY) != (X, Y):
                    continue
                cls, _ = hol_class(r["gauges"][key]["class"]["rational"])
                pred = {e: sp.expand(EPS * (kd * cell_integral(dX, dY, "d") + kr * cell_integral(dX, dY, "r"))) for e, (kd, kr) in K.items()}
                keys = set(cls) | set(pred)
                good = all(sp.expand(cls.get(e, 0) - pred.get(e, 0)) == 0 for e in keys)
                ok &= good
                cd, cr = cell_integrals(dX, dY, "d"), cell_integrals(dX, dY, "r")
                edge_ok = True
                for m, pm in r["gauges"][key]["class_per_marked_edge"].items():
                    ce, _ = hol_class(pm["rational"])
                    pe = {e: sp.expand(EPS * (kd * cd[str(m)] + kr * cr[str(m)])) for e, (kd, kr) in K.items()}
                    edge_ok &= all(sp.expand(ce.get(e, 0) - pe.get(e, 0)) == 0 for e in set(ce) | set(pe))
                edges[f"{X}{dX} {Y}{dY}"] = edge_ok
                checks[f"{X}{dX} {Y}{dY}"] = good if good else {"computed": {f"{a} {b}": str(v) for (a, b), v in cls.items()},
                                                                  "predicted": {f"{a} {b}": str(v) for (a, b), v in pred.items()}}
            entry[key] = {"K (order 0, coefficient of eps(b,c) E(p1) E'(p2))": {f"{a} {b}": str(sp.simplify(v[0] + v[1])) for (a, b), v in K.items()},
                          "K_d, K_r (orientation constants, fitted on order <= 1)": {f"{a} {b}": [str(v[0]), str(v[1])] for (a, b), v in K.items()},
                          "patterns": checks, "all patterns match": ok,
                          "per marked edge = flat centroid cell": edges, "all edges flat": all(edges.values())}
            ok_all &= ok
        report["pairs"][f"{X} {Y}"] = entry
    report["ALL MATCH"] = ok_all
    report["ALL EDGES FLAT"] = all(e[g]["all edges flat"] for e in report["pairs"].values() for g in e)
    json.dump(report, open(ROOT / "stage24" / "q1_formula.json", "w"), indent=1)
    for k, v in report["pairs"].items():
        print(k, {g: (v[g]["all patterns match"], "edges flat:", v[g]["all edges flat"], v[g]["K (order 0, coefficient of eps(b,c) E(p1) E'(p2))"]) for g in v})
    print("ALL MATCH", ok_all, "ALL EDGES FLAT", report["ALL EDGES FLAT"])


if __name__ == "__main__":
    main()
