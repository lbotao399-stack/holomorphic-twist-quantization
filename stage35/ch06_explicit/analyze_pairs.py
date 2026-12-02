#!/usr/bin/env python3
"""Stage 35: per-graph classes and totals for every pair (output of pergraph.py).

For each aggregated graph (aggregate.py):
  * coupling order (powers of g, y, ybar);
  * raw output in holomorphic components (minus components checked absent), with its log(3/2) part;
  * class = engine projector pi (QP.projector) on both output legs, restricted to holomorphic momenta, written as a
    multiple of  E_{AB} := A(p1) B(p2) (bp1 cp2 - bp2 cp1)  for the zero-form letters A, B in {c, b, g, be};
  * weight = class / (split-gauge total class of the same letter pair and coupling).
Totals: std (G0) and split (GS) classes per letter pair; check class(G0) = class(GS); log(3/2) absent from classes.
Writes out/analysis_<tag>.json and prints a compact table.
"""
from pathlib import Path
import json, re, sys
import sympy as sp

import aggregate as A

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

QP, MC, Exact = E.QP, E.MC, E.Exact
NP = MC.NP
PAT = re.compile(r"(.+)\((p1|p2)\)")
REP_LETTER = {v: k for k, v in QP.LETTER_REP.items()}     # field index of the iota-column representative -> letter
WEDGE = A.bp[0] * A.cp[1] - A.bp[1] * A.cp[0]
MD = QP.PairModes()


def to_engine_poly(terms):
    """aggregated terms {fields tuple: sympy coefficient in bp, bm, cp, cm, g, y, ybar, log3_2} -> engine poly
    with coefficients in the external momenta b, c (exact), separately for the rational and log(3/2) parts."""
    S = MD.S
    inv = {}
    # back-substitution: bp, bm -> b_mu
    Bsym, Csym = sp.symbols("b0:4"), sp.symbols("c0:4")
    back = {}
    for a in range(2):
        back[A.bp[a]] = sum(A.SIG[mu][0, a] * Bsym[mu] for mu in range(4))
        back[A.bm[a]] = sum(A.SIG[mu][1, a] * Bsym[mu] for mu in range(4))
        back[A.cp[a]] = sum(A.SIG[mu][0, a] * Csym[mu] for mu in range(4))
        back[A.cm[a]] = sum(A.SIG[mu][1, a] * Csym[mu] for mu in range(4))
    out = {"rat": {}, "log": {}}
    for fields, v in terms.items():
        v = sp.expand(v)
        parts = {"log": sp.expand(v.coeff(A.L32)), "rat": sp.expand(v.subs(A.L32, 0))}
        for key, cf in parts.items():
            if cf == 0:
                continue
            cf = sp.expand(cf.subs(back, simultaneous=True))
            acc = {(): Exact.const(1)}
            for lab in fields:
                if lab == "eta":
                    gidx = MD.eta
                else:
                    m = PAT.fullmatch(lab)
                    gidx = MD.idx[m.group(2)] * NP + MC.NAMES.index(m.group(1))
                acc = S.mul(acc, {(gidx,): Exact.const(1)})
            # engine coefficient ring: b, c are BASE[4:12]; g, y, ybar BASE[12:15]
            sub = {Bsym[i]: E.BSYM[i] for i in range(4)} | {Csym[i]: E.CSYM[i] for i in range(4)}
            sub |= {A.g: E.GSYM, A.y: E.YSYM, A.yb: E.YBSYM}
            out[key] = S.add(out[key], S.scale(Exact.const(sp.expand(cf.subs(sub, simultaneous=True))), acc))
    return out


PROJ = QP.projector(MD)


def classify(poly):
    """pi on both legs -> {(A, B, eta?): coefficient (sympy in bp, cp after minus -> 0)}"""
    S = MD.S
    img = S.clean(PROJ(poly))
    res = {}
    for mono, c in img.items():
        lab = []
        for gg in mono:
            if gg == MD.eta:
                lab.append("eta")
                continue
            f = gg % NP
            lab.append(REP_LETTER.get(f, MC.NAMES[f]) + "(" + MD.modes[gg // NP] + ")")
        v = sp.expand(c.sym())
        v = A.parse(str(v))          # b_mu -> bp, bm
        v = sp.expand(v.subs({A.bm[0]: 0, A.bm[1]: 0, A.cm[0]: 0, A.cm[1]: 0}))
        v = sp.expand(v.subs({E.GSYM: A.g, E.YSYM: A.y, E.YBSYM: A.yb}))
        if v != 0:
            res[tuple(lab)] = sp.expand(res.get(tuple(lab), 0) + v)
    return res


def coupling(v):
    return sorted({(sp.degree(t, A.g), sp.degree(t, A.y), sp.degree(t, A.yb)) for t in sp.Add.make_args(sp.expand(v))})


def wedge_coeff(v):
    """v = w * (bp1 cp2 - bp2 cp1) -> w (assert)"""
    w = sp.simplify(v / WEDGE)
    assert not (w.free_symbols & set(A.bp + A.cp)), v
    return sp.expand(w)


def analyse(path):
    r, gs = A.load(path)
    X, Y = r["pair"][0], r["pair"][2]
    rows, totals = [], {}
    for gr in gs:
        gauge = gr["key"][0]
        polys = to_engine_poly(gr["terms"])
        cl = {}
        for part in ("rat", "log"):
            for k, v in classify(polys[part]).items():
                cl.setdefault(k, {"rat": 0, "log": 0})[part] = wedge_coeff(v)
        minus = any(v.free_symbols & set(A.bm + A.cm) for v in gr["terms"].values())
        rawlog = any(A.L32 in v.free_symbols for v in gr["terms"].values())
        rows.append({"key": gr["key"], "desc": A.describe_key(gr["key"]),
                     "raw": {" ".join(k): str(sp.factor(v)) for k, v in gr["terms"].items()},
                     "minus_components": minus, "raw_has_log32": rawlog,
                     "class": {" ".join(k): {p: str(c) for p, c in d.items()} for k, d in cl.items()}})
        for k, d in cl.items():
            for part in ("rat", "log"):
                tk = (gauge, k, part)
                totals[tk] = sp.expand(totals.get(tk, 0) + d[part])
    # weights relative to the split total
    split_tot = {k: v for (gg, k, part), v in totals.items() if gg == "GS" and part == "rat"}
    for row in rows:
        w = {}
        for k, d in row["class"].items():
            kk = tuple(k.split(" "))
            den = split_tot.get(kk)
            if den:
                w[k] = {p: str(sp.nsimplify(sp.simplify(sp.sympify(c) / den))) for p, c in d.items()}
        row["weight"] = w
    tot_out = {f"{gg} {' '.join(k)} {part}": str(v) for (gg, k, part), v in totals.items() if v != 0}
    keys = {(k) for (gg, k, part) in totals}
    gauge_indep = all(sp.expand(totals.get(("G0", k, p), 0) - totals.get(("GS", k, p), 0)) == 0
                      for k in keys for p in ("rat", "log"))
    no_log = all(sp.expand(totals.get((gg, k, "log"), 0)) == 0 for k in keys for gg in ("G0", "GS"))
    res = {"pair": r["pair"], "theory": r["theory"], "config": r["config"], "total_check": r["total_check"],
           "class_totals": tot_out, "class_G0_equals_GS": gauge_indep, "class_free_of_log32": no_log,
           "bubbles": r.get("bubbles"), "graphs": rows}
    return res


if __name__ == "__main__":
    for path in sys.argv[1:]:
        res = analyse(path)
        tag = Path(path).stem.replace("pg_", "")
        (HERE / "out" / f"analysis_{tag}.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
        print("==", tag, "class G0=GS:", res["class_G0_equals_GS"], "no log in class:", res["class_free_of_log32"])
        print("   totals:", res["class_totals"])
        for row in sorted(res["graphs"], key=lambda x: (x["key"][0], x["key"][1], x["desc"])):
            print("   ", row["desc"], "| weight", row["weight"], "| rawlog", row["raw_has_log32"], "| minus", row["minus_components"])
