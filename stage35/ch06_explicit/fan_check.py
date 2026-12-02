#!/usr/bin/env python3
"""Stage 35: derivative letters graph by graph against the fan-cell (simplex) formula.

Prediction.  With Feynman parameters x_i = tau_i/tau_tot of the lines 1 (O-I1), 2 (I1-I2), 3 (I2-O) and
(r_1, r_2) = (x_1, x_2), a holomorphic derivative D_{+a} on the letter X (momentum k_1) or Y (momentum -k_3) becomes,
after the shift of Step 0 of Proposition prop:konishi,
    X:  i[(x_2 + x_3) p_1 + x_3 p_2]_{+a} = i[(1 - r_1) p_1 + (1 - r_1 - r_2) p_2]_{+a},
    Y:  i[x_1 p_1 + (x_1 + x_2) p_2]_{+a}  = i[r_1 p_1 + (r_1 + r_2) p_2]_{+a},
and the split-gauge graph with the cut on line m integrates the product of these factors over the sector
Sigma_m = {x_m <= x_a, x_b} of the simplex (Lemma lem:simplex-sectors), times the derivative-free graph weight
normalized to the sector (for psihat_+ at t'' = 0 the sector-3 graph is shared 1/3 : 2/3 by psi_+ and Fbar^dd).
Check: class(graph) / class(derivative-free total) = 3 * w_m * <density>_{Sigma_m} / 1, where <.> is the average,
w_m the derivative-free weight; equivalently the total is the R_1 average.  All exact (sympy rational integrals).
"""
from pathlib import Path
import json, sys
import sympy as sp

import aggregate as A
import analyze_general as AG

HERE = Path(__file__).resolve().parent
r1, r2 = sp.symbols("r1 r2", nonnegative=True)
x = {1: r1, 2: r2, 3: 1 - r1 - r2}


def sector_avg(f, m):
    """average of f(x) over Sigma_m (exact): integrate over the full simplex with the indicator x_m <= x_a, x_b,
    using the decomposition of Sigma_m into two triangles with vertices (e_a, e_b, G)"""
    a, b = [i for i in (1, 2, 3) if i != m]
    # barycentric parametrization of the triangle (e_a, e_b, G): x = s e_a + t e_b + u G, s + t + u = 1
    s, t = sp.symbols("s t", nonnegative=True)
    u = 1 - s - t
    pt = {i: (s if i == a else 0) + (t if i == b else 0) + u / 3 for i in (1, 2, 3)}
    g = f.subs({r1: pt[1], r2: pt[2]}, simultaneous=True)
    integral = sp.integrate(sp.integrate(g, (t, 0, 1 - s)), (s, 0, 1))
    return sp.nsimplify(2 * integral)          # area of the (s, t) triangle is 1/2


def simplex_avg(f):
    return sp.nsimplify(2 * sp.integrate(sp.integrate(f, (r2, 0, 1 - r1)), (r1, 0, 1)))


def density(dX, dY):
    bp, cp = A.bp, A.cp
    f = sp.Integer(1)
    for a in dX:
        i = int(a) - 1
        f *= (1 - r1) * bp[i] + (1 - r1 - r2) * cp[i]
    for a in dY:
        i = int(a) - 1
        f *= r1 * bp[i] + (r1 + r2) * cp[i]
    return sp.expand(f)


def run(path, base_path):
    r, rows, totals = AG.graph_classes(path)
    r0, rows0, totals0 = AG.graph_classes(base_path)
    X, dX, Y, dY = r["pair"]
    f = density(dX, dY)
    res = {"pair": r["pair"], "density": str(f), "checks": {}}
    for k in {k for (g, k, p) in totals if g == "GS"}:
        tot0 = totals0[("GS", k, "rat")]
        pred_total = sp.expand(tot0 * simplex_avg(f) * sp.I ** (len(dX) + len(dY)))
        res["checks"][f"total {k}"] = sp.expand(pred_total - totals[("GS", k, "rat")]) == 0
        for row, row0 in zip(sorted([x for x in rows if x["key"][0] == "GS"], key=lambda z: z["desc"]),
                             sorted([x for x in rows0 if x["key"][0] == "GS"], key=lambda z: z["desc"])):
            assert row["desc"] == row0["desc"]
            if k not in row["class"]:
                continue
            m = row["key"][1]
            w0 = row0["class"][k]["rat"]
            pred = sp.expand(w0 * sector_avg(f, m) * sp.I ** (len(dX) + len(dY)))
            ok = sp.expand(pred - row["class"][k]["rat"]) == 0
            res["checks"][f"{row['desc']} {k}"] = ok
    return res


if __name__ == "__main__":
    allres = []
    for spec in sys.argv[1:]:
        path, base = spec.split(":")
        res = run(HERE / path, HERE / base)
        allres.append(res)
        print("==", res["pair"], "density", res["density"], "all ok:", all(res["checks"].values()))
        for k, v in res["checks"].items():
            if not v:
                print("   FAIL", k)
    (HERE / "out" / "fan_check.json").write_text(json.dumps(allres, indent=1) + "\n")
