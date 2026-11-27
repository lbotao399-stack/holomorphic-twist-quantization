#!/usr/bin/env python3
"""Stage 24: analyse the two-site densities (q1_density.py outputs).

For every ordered pair X Y:
  * the class (pi-projection, holomorphic zero-form legs) for each value b of the inner face index: equal (planar);
  * G0 class == GS class; no log(3/2) in the class;
  * the single-attachment closed formula   d[X^{(dX)} Y^{(dY)}] = sum_{E,E'} D_{XY->EE'} eps(b,c) 2 int_{R_1} prod(i q0) prod(i q1)
    with D fitted on the order-0 pattern, tested on every other pattern;
  * physical form of the order-0 density, units g^2 N/(16 pi^2) (one face), matrix letters, s_1 sign convention.
Writes stage24/q1_density.json
"""
from pathlib import Path
import json, re, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import q1_analyze as QA
from q1_formula import cell_integral, EPS
from q1_tables import physical

OUT = ROOT / "stage24" / "out"
PAT = re.compile(r"(.+)\((p1|p2|p0)\)")


def hol_class(entries):
    """as q1_analyze.hol_class, ignoring the spectator at p0"""
    out = {}
    for e in entries:
        word, other = {}, False
        for f in e["fields"]:
            if f == "eta":
                continue
            m = PAT.fullmatch(f)
            name, mode = m.group(1), m.group(2)
            if mode == "p0":
                continue
            if name not in QA.FIELD_LETTER:
                other = True
            word[mode] = name
        if other or len(word) != 2:
            continue
        coef = sp.sympify(e["coefficient"], locals={"I": sp.I})
        key = (QA.FIELD_LETTER[word["p1"]], QA.FIELD_LETTER[word["p2"]])
        val = sp.expand(coef.subs(QA.SUB, simultaneous=True) * QA.OUT_NORM[key[0]] * QA.OUT_NORM[key[1]])
        if val != 0:
            out[key] = sp.expand(out.get(key, 0) + val)
    return {k: v for k, v in out.items() if v != 0}


def main():
    files = {}
    for p in OUT.glob("dens_*.json"):
        r = json.load(open(p))
        X, dX, Y, dY = r["pair"]
        files[(X, Y, dX, dY)] = r
    report, ok_all = {"pairs": {}}, True
    for X, Y in sorted({(a, b) for (a, b, _, _) in files}):
        entry = {}
        base = files.get((X, Y, "", ""))
        if base is None:
            continue
        for key in ("G0", "GS"):
            D0 = hol_class(base["gauges"][key]["b=1"]["class"]["rational"])
            Dk = {e: sp.simplify(v / EPS) for e, v in D0.items()}
            checks, ok = {}, True
            for (XX, YY, dX, dY), r in sorted(files.items()):
                if (XX, YY) != (X, Y):
                    continue
                g = r["gauges"][key]
                cls = {b: hol_class(g[b]["class"]["rational"]) for b in ("b=0", "b=1", "b=2")}
                logs = [hol_class(g[b]["class"]["log(3/2)"]) for b in ("b=0", "b=1", "b=2")]
                planar = all(set(cls[b]) == set(cls["b=1"]) and all(sp.expand(cls[b][e] - cls["b=1"][e]) == 0 for e in cls[b])
                             for b in cls)
                pred = {e: sp.expand(k * EPS * cell_integral(dX, dY)) for e, k in Dk.items()}
                c1 = cls["b=1"]
                formula = all(sp.expand(c1.get(e, 0) - pred.get(e, 0)) == 0 for e in set(c1) | set(pred))
                checks[f"{X}{dX} {Y}{dY}"] = {"planar (same for b=0,1,2)": planar, "no log(3/2) in class": not any(logs),
                                               "formula": formula}
                ok &= planar and formula and not any(logs)
            entry[key] = {"D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)": {f"{a} {b}": str(v) for (a, b), v in Dk.items()},
                          "patterns": checks, "all ok": ok}
            ok_all &= ok
        cG0 = hol_class(base["gauges"]["G0"]["b=1"]["class"]["rational"])
        cGS = hol_class(base["gauges"]["GS"]["b=1"]["class"]["rational"])
        entry["G0 == GS (order 0)"] = all(sp.expand(cG0.get(e, 0) - cGS.get(e, 0)) == 0 for e in set(cG0) | set(cGS))
        entry["physical (units N/16pi^2)"] = [[str(c), t] for c, t in physical(cGS, base["odd_source_eta"], unit=1)]
        ok_all &= entry["G0 == GS (order 0)"]
        report["pairs"][f"{X} {Y}"] = entry
    report["ALL OK"] = ok_all
    json.dump(report, open(ROOT / "stage24" / "q1_density.json", "w"), indent=1)
    for k, v in report["pairs"].items():
        print(k, v["G0"]["all ok"], v["GS"]["all ok"], v["G0 == GS (order 0)"], v["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"])
    print("ALL OK", ok_all)


if __name__ == "__main__":
    main()
