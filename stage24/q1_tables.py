#!/usr/bin/env python3
"""Stage 24: tables for the Q_1 report, from stage24/out/q1_*.json (after q1_transport.py).

Per letter pair and derivative pattern, both gauges:
  class on holomorphic legs (must agree between G0 and GS, no log(3/2));
  raw output content [rational, log(3/2), 1/eps]; class per marked edge (cell shares);
  transport checks (Q_lin Delta = 0, class Delta = 0, Q_lin U_1 = Delta).
Physical translation of a class: monomial bp^i cp^j E(p1) E'(p2)  ->  (-i)^(|i|+|j|) tr(D^i E  D^j E'),
  D_{+a} c -> 2 lambdabar_a (first derivative peeled; others stay as D), g -> phibar, be -> Psi, b -> f.
Sign convention for odd operators (source eta): s_1(O) = - (coefficient of eta).  Units: 1/(16 pi^2), gl(2) reference
colours (E01 at p1, E10 at p2); for SU(N) adjoint letters divide by 2 and multiply by N (one index loop).
"""
from pathlib import Path
import json, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
from q1_analyze import hol_class, bp, cp

OUT = ROOT / "stage24" / "out"
PHYS = {"g": r"\bar\phi", "be": r"\Psi", "b": r"\mathfrak f", "c": "c"}
g = sp.Symbol("g")


def deriv_str(i, j):
    s = ""
    if i:
        s += r"D_{\dot +}" + (f"^{i}" if i > 1 else "")
    if j:
        s += r"D_{\dot -}" + (f"^{j}" if j > 1 else "")
    return s


def letter_tex(E, i, j):
    """(-i)^(i+j) absorbed by caller; returns (factor, tex) for D_+^i D_-^j E"""
    if E == "c":
        if i + j == 0:
            return 1, "c"
        if i:
            return 2, deriv_str(i - 1, j) + r"\bar\lambda_{\dot +}"
        return 2, deriv_str(0, j - 1) + r"\bar\lambda_{\dot -}"
    return 1, deriv_str(i, j) + PHYS[E]


def physical(cls, odd, unit=g**2):
    """class dict -> list of (coefficient, tex) with s_1(O) sign convention, g^2/(16 pi^2) factored out"""
    terms = []
    for (E, Ep), pol in cls.items():
        P = sp.Poly(sp.expand(pol / unit), *bp, *cp)
        for (i1, j1, i2, j2), c in P.terms():
            f1, t1 = letter_tex(E, i1, j1)
            f2, t2 = letter_tex(Ep, i2, j2)
            coef = sp.nsimplify(sp.expand(c * (-sp.I) ** (i1 + j1 + i2 + j2) * f1 * f2 * (-1 if odd else 1)))
            terms.append((coef, rf"\operatorname{{tr}}({t1}\,{t2})"))
    return terms


def main():
    rows = {}
    for p in sorted(OUT.glob("q1_*.json")):
        r = json.load(open(p))
        X, dX, Y, dY = r["pair"]
        row = {"odd": r["odd_source_eta"], "seconds": r["seconds"]}
        cls = {}
        for key, gr in r["gauges"].items():
            c, dropped = hol_class(gr["class"]["rational"])
            lc, _ = hol_class(gr["class"]["log(3/2)"])
            cls[key] = c
            row[key] = {"raw [rational, log(3/2), 1/eps]": [len(gr["raw"]["rational"]), len(gr["raw"]["log(3/2)"]), len(gr["raw"]["1/eps"])],
                        "class log(3/2) empty": not lc,
                        "edge shares": {m: {f"{a} {b}": str(sp.factor(v)) for (a, b), v in hol_class(pm["rational"])[0].items()}
                                        for m, pm in gr["class_per_marked_edge"].items()}}
        row["class G0 == GS"] = all(sp.expand(cls["G0"].get(k, 0) - cls["GS"].get(k, 0)) == 0 for k in set(cls["G0"]) | set(cls["GS"]))
        row["class"] = {f"{a} {b}": str(sp.factor(v)) for (a, b), v in cls["GS"].items()}
        row["physical (units g^2/16pi^2, reference colours)"] = [[str(c), t] for c, t in physical(cls["GS"], r["odd_source_eta"])]
        if "transport" in r:
            row["transport"] = {part: {k: v for k, v in o.items() if k != "U_1"} for part, o in r["transport"].items()}
            row["U_1 terms [rational, log(3/2)]"] = [len(r["transport"]["rational"]["U_1"]), len(r["transport"]["log(3/2)"]["U_1"])]
        rows[f"{X}{dX} {Y}{dY}"] = row
    summary = {
        "patterns": len(rows),
        "class G0 == GS for all": all(v["class G0 == GS"] for v in rows.values()),
        "no log(3/2) in any class": all(v[k]["class log(3/2) empty"] for v in rows.values() for k in ("G0", "GS")),
        "no 1/eps in any raw output": all(v[k]["raw [rational, log(3/2), 1/eps]"][2] == 0 for v in rows.values() for k in ("G0", "GS")),
        "split-gauge raw has no log(3/2)": all(v["GS"]["raw [rational, log(3/2), 1/eps]"][1] == 0 for v in rows.values()),
        "patterns with log(3/2) in the split-gauge raw output": sorted(k for k, v in rows.items() if v["GS"]["raw [rational, log(3/2), 1/eps]"][1]),
        "split-gauge raw log(3/2) only with the letter f": all(("b" in k.replace("be", "")) for k, v in rows.items() if v["GS"]["raw [rational, log(3/2), 1/eps]"][1]),
        "transport identities hold": all(all(all(x for k, x in o.items() if k != "Delta terms") for o in v["transport"].values()) for v in rows.values() if "transport" in v),
        "patterns with transport data": sum("transport" in v for v in rows.values()),
    }
    json.dump({"summary": summary, "rows": rows}, open(ROOT / "stage24" / "q1_tables.json", "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
