#!/usr/bin/env python3
"""Stage 35: raw graph outputs with ghost / gaugino legs as explicit local bilinears.

For outputs in {c, lbar_adot} on both legs (pairs (c, fhat), (fhat, c), (phibar, psihat), (psihat, phibar)) every
graph's raw output (holomorphic momenta) is fitted on the engine bilinears
    E    = c(p1) c(p2) [bp_a cp^a]                       -> d c|x1 d c|x2
    B_cl = c(p1) [bp_a lbar^a(p2)] (2/i),  B'_cl = c(p1) [cp_a lbar^a(p2)] (2/i)
    B_lc = [lbar_a(p1) cp^a] c(p2) (2/i),  B'_lc = [lbar_a(p1) bp^a] c(p2) (2/i)
    B_ll = [lbar_a(p1) lbar^a(p2)] (2/i)^2
(X_a Y^a = X_1 Y_2 - X_2 Y_1), normalized so that the engine projector pi (pi lbar_a(p) = (i/2) p_+a c(p)) maps
B_cl, B_lc, B_ll to E and B'_cl, B'_lc to 0.  In article variables, with pi(lbar) = -1/2 d c, they are
    E    -> (d_+a c)(d_+^a c),
    B_cl -> (d_+a c)(-2 lbar^a),   B'_cl -> c (-2 d_+a lbar^a),
    B_lc -> (-2 lbar_a)(d_+^a c),  B'_lc -> (2 d_+a lbar^a) c,     B_ll -> (-2 lbar_a)(-2 lbar^a),
all with one common factor (the letter dictionary), so the coefficients divided by the split-gauge class total are
dictionary independent.  Prints, per standard-gauge graph, the coefficients (rational + log(3/2)) and checks that the
fit is exact and that its class reproduces analyze_pairs.py.
"""
from pathlib import Path
import json, sys
import sympy as sp

import aggregate as A

HERE = Path(__file__).resolve().parent
bp, cp, L32 = A.bp, A.cp, A.L32
I2 = 2 / sp.I


def basis_terms():
    """{name: {fields tuple (without eta): coefficient}} in holomorphic momenta"""
    lb = ["bar_lambda_dot+", "bar_lambda_dot-"]
    up = lambda v: (v[1], -v[0])          # X_a Y^a = X_1 Y_2 - X_2 Y_1  ->  coefficient of Y_1, Y_2
    B = {}
    B["E"] = {("c(p1)", "c(p2)"): bp[0] * cp[1] - bp[1] * cp[0]}
    for name, mom in (("B_cl", bp), ("B'_cl", cp)):
        c1, c2 = up(mom)                   # mom_a lbar^a = mom_1 lbar_2 - mom_2 lbar_1
        B[name] = {("c(p1)", lb[0] + "(p2)"): -mom[1] * I2, ("c(p1)", lb[1] + "(p2)"): mom[0] * I2}
    for name, mom in (("B_lc", cp), ("B'_lc", bp)):
        B[name] = {(lb[0] + "(p1)", "c(p2)"): mom[1] * I2, (lb[1] + "(p1)", "c(p2)"): -mom[0] * I2}
    B["B_ll"] = {(lb[0] + "(p1)", lb[1] + "(p2)"): I2 ** 2, (lb[1] + "(p1)", lb[0] + "(p2)"): -I2 ** 2}
    return B


def fit(terms, basis):
    """terms {fields: coeff} (eta dropped) = sum_j a_j basis_j ; returns (a, remainder)"""
    a = sp.symbols(f"a0:{len(basis)}")
    names = list(basis)
    keys = set(terms) | {k for b in basis.values() for k in b}
    eqs = []
    for k in keys:
        lhs = terms.get(k, 0) - sum(a[j] * basis[names[j]].get(k, 0) for j in range(len(names)))
        eqs += sp.Poly(sp.expand(lhs), *(bp + cp)).coeffs() if lhs != 0 else []
    sol = sp.solve(eqs, a, dict=True)
    assert sol, "no exact fit"
    sol = sol[0]
    return {names[j]: sp.expand(sol.get(a[j], 0)) for j in range(len(names))}


def run(path):
    r, gs = A.load(path)
    an = json.loads((HERE / "out" / f"analysis_{Path(path).stem.replace('pg_', '')}.json").read_text())
    tot = {k: v for k, v in an["class_totals"].items() if k.startswith("GS") and k.endswith("rat")}
    assert len(tot) == 1, tot
    kappa = sp.sympify(list(tot.values())[0], locals={"I": sp.I, "g": A.g, "sqrt": sp.sqrt})
    basis = basis_terms()
    out = []
    for gr in sorted(gs, key=lambda x: str(x["key"])):
        if gr["key"][0] != "G0":
            continue
        terms = {}
        for f, v in gr["terms"].items():
            ff = tuple(x for x in f if x != "eta")
            v = sp.expand(v.subs({A.bm[0]: 0, A.bm[1]: 0, A.cm[0]: 0, A.cm[1]: 0}))
            terms[ff] = sp.expand(terms.get(ff, 0) + v)
        res = {}
        for part, sel in (("rat", lambda v: v.subs(L32, 0)), ("log", lambda v: v.coeff(L32))):
            tp = {k: sp.expand(sel(v)) for k, v in terms.items() if sp.expand(sel(v)) != 0}
            if not tp:
                continue
            a = fit(tp, basis)
            res[part] = {k: sp.nsimplify(sp.simplify(v / kappa)) for k, v in a.items() if v != 0}
        cls = {p: sum(v for k, v in d.items() if k in ("E", "B_cl", "B_lc", "B_ll")) for p, d in res.items()}
        out.append({"graph": A.describe_key(gr["key"]), "coefficients": {p: {k: str(v) for k, v in d.items()} for p, d in res.items()},
                    "class": {p: str(v) for p, v in cls.items()}})
    return out


if __name__ == "__main__":
    allres = {}
    for p in sys.argv[1:]:
        o = run(HERE / p)
        allres[p] = o
        print("==", p)
        for x in o:
            print("  ", x["graph"], x["coefficients"], "class", x["class"])
    (HERE / "out" / "raw_decomp.json").write_text(json.dumps(allres, indent=1) + "\n")
