#!/usr/bin/env python3
"""Stage 33 one-loop product check: the conventions of the Stage 23/24/31 engine, read off the engine itself.

Everything the twisted analysis (analysis.py) needs about the engine's variables, computed from the same code that
computes the graphs (manuscript component action, gl(N) double line, `tr` = matrix trace):

  (P) the free projector Pi on single fields: which multiple of the ghost letter c represents bar_lambda_adot
      (the dictionary  d_{+adot} c_eng  <->  alpha bar_lambda_adot  in the free cohomology);
  (M) the free differential on V_mu (the soldering relation that fixes alpha independently of Pi);
  (B) the order-g classical differential on the letters c and bar_phi:  s^(1) X = {S_3, X}  (article bracket,
      `physical_heat`), compared with  sigma g [c, X]  in matrix form, at several colour components.
Writes out/conventions.json.
"""
from pathlib import Path
import itertools, json, sys
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

QP, MK, MC, Exact = E.QP, E.MK, E.MC, E.Exact
NP, NAMES = E.NP, E.NAMES
SECTORS = ("pure_gauge", "gauge_matter")
sys.path.insert(0, str(ROOT / "stage24"))
from q1_analyze import SUB  # noqa: E402  (b_mu, c_mu -> holomorphic components bp_a, cp_a; minus parts 0)


def gen(md, name, mode):
    return md.idx[mode] * NP + NAMES.index(name)


def show(md, poly):
    return [{"fields": md.describe(m), "coefficient": str(sp.expand(c.sym()))} for m, c in poly.items() if c]


def main():
    md = QP.PairModes()
    S = md.S
    res = {}
    # (P) projector on single fields at p1
    proj = QP.projector(md)
    P = {}
    for name in ["bar_lambda_dot+", "bar_lambda_dot-", "V0", "V1", "V2", "V3", "c", "bar_phi", "psi_+",
                 "bar_F^ddagger", "lambda_-^ddagger", "D", "phi"]:
        img = S.clean(proj({(gen(md, name, "p1"),): Exact.const(1)}))
        P[name] = [{"fields": md.describe(m), "coefficient": str(sp.expand(c.sym().subs(SUB, simultaneous=True))),
                    "coefficient_full_momentum": str(sp.expand(c.sym()))} for m, c in img.items() if c]
    res["(P) projector Pi on single fields (b = momentum of p1; bp_a = b_{+a})"] = P
    # (M) free differential on V_mu and bar_lambda at p1
    M = E.free_derivation(md, ["p1"])
    res["(M) free differential M on single fields at p1"] = {
        name: show(md, S.clean(M({(gen(md, name, "p1"),): Exact.const(1)})))
        for name in ["V0", "V1", "V2", "V3", "bar_lambda_dot+", "bar_lambda_dot-", "c", "bar_phi"]}
    # holomorphic components of M V_{+adot} := sigma^mu_{+adot} V_mu
    SIG = MC.SIG
    hol = {}
    for a in range(2):
        tot = {}
        for mu in range(4):
            tot = S.add(tot, S.scale(Exact.const(SIG[mu][0, a]), M({(gen(md, f"V{mu}", "p1"),): Exact.const(1)})))
        hol[f"M V_(+,{a + 1})"] = [{"fields": md.describe(m), "coefficient": str(sp.expand(c.sym().subs(SUB, simultaneous=True)))}
                                    for m, c in S.clean(tot).items() if c]
    res["(M) M(sigma^mu_{+a} V_mu) on holomorphic momenta"] = hol
    # (B) order-g differential s^(1) X = {S_3, X} on letters at k1, outputs at k2 (momentum q-b) and p1 (b)
    edge1 = MC.edge_space(md, 1)
    out = {}
    for X, (cx, cases) in {"bar_phi": ((0, 1), [((0, 0), (0, 1)), ((1, 1), (0, 1)), ((0, 1), (1, 1)), ((0, 1), (0, 0))]),
                           "c": ((0, 1), [((0, 0), (0, 1)), ((1, 1), (0, 1)), ((0, 1), (1, 1)), ((0, 1), (0, 0))])}.items():
        rows = []
        for ck2, cp1 in cases:
            md.colour.update({"k1": cx, "-k1": cx[::-1], "k2": ck2, "-k2": ck2[::-1], "p1": cp1, "-p1": cp1[::-1]})
            I = E.vertex(md, ["-k1", "k2", "p1"], SECTORS)
            Xp = {(gen(md, X, "k1"),): Exact.const(1)}
            sX = S.clean(MC.physical_heat(md, edge1, I, Xp))
            rows.append({"colours": {"letter k1": cx, "k2": ck2, "p1": cp1}, "s1(X)": show(md, sX)})
        out[X] = rows
    res["(B) s^(1) X = {S_3, X} (physical_heat), letter at k1, outputs at k2, p1"] = out
    (HERE / "out" / "conventions.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1)[:6000])


if __name__ == "__main__":
    main()
