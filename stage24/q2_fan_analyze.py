#!/usr/bin/env python3
"""Stage 24 (s_2): compare the direct two-loop fan of the manuscript action (q2_fan.py, run_q2_fan.py) with the
calibrated Q_2 (s2_compute.py, s2_results.json).

For each of the 64 three-letter words, at derivative order 0:
  (i)   W_c / N_c is the same for the 5 positions of the heat kernel, the 2 momentum configurations and the 2 gauges
        (GS split, GH cohomology components only)  -> one constant C(word -> E E');
  (ii)  s-value  C_s = (-1)^odd * C  (s_n(O) = - eta coefficient for odd O);
  (iii) prediction from the flat-measure lemma with unit 1 per loop (fixed at one loop: W_c / N_c = 2 D = D / vol R_1):
        C_s = Q_2(word -> E E') / (eps(b,c)^2 vol R_2),  vol R_2 = 1/24.
Also the n = 1 normalization: q2_fan.py at n = 1 on all 16 pairs, W_c/N_c = D / vol R_1 (D = q1_density.json, raw).
Writes stage24/q2_fan.json
"""
from pathlib import Path
import json, itertools, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "stage24" / "out"
g, ybar = sp.symbols("g ybar")
bp, cp = sp.symbols("bp1 bp2"), sp.symbols("cp1 cp2")
EPS = bp[0] * cp[1] - bp[1] * cp[0]
LOC = {"I": sp.I, "g": g, "ybar": ybar, "bp1": bp[0], "bp2": bp[1], "cp1": cp[0], "cp2": cp[1]}
LET = ["c", "b", "g", "be"]


def one_loop():
    """n = 1: W_c/N_c (raw, eta) the same for 3 edges x 2 configurations x 2 gauges, and = D / vol R_1 = 2 D"""
    dens = json.load(open(ROOT / "stage24" / "q1_density.json"))["pairs"]
    rows, ok = {}, True
    for word in itertools.product(LET, repeat=2):
        w = " ".join(word)
        r = json.load(open(OUT / f"q2fan1_{'_'.join(word)}.json"))
        dicts = [{k: sp.sympify(v, locals=LOC) for k, v in C.items()} for pc in r["per_config"] for C in pc.values()]
        ref = {k: v for k, v in dicts[0].items() if sp.expand(v) != 0}
        same = all({k for k, v in d.items() if sp.expand(v) != 0} == set(ref) and all(sp.expand(d[k] - ref[k]) == 0 for k in ref)
                   for d in dicts)
        for key in ("GS", "G0"):
            D = {k: sp.expand(2 * sp.sympify(v, locals=LOC))
                 for k, v in dens[w][key]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"].items()}
            D = {k: v for k, v in D.items() if v != 0}
            match = set(D) == set(ref) and all(sp.expand(D[k] - ref[k]) == 0 for k in D)
            ok &= same and match
            if not (same and match):
                print("n=1 MISMATCH", w, key, ref, D)
        rows[w] = {"same for 3 edges x 2 configurations x 2 gauges": same, "W/N (raw)": {k: str(v) for k, v in ref.items()}}
    return rows, ok


def main():
    rows1, ok1 = one_loop()
    print("n = 1: W_c/N_c = 2 D (density of the standard and the split gauge) on all 16 pairs:", ok1)
    q2 = json.load(open(ROOT / "stage24" / "s2_results.json"))["Q_2 (momentum form)"]
    rows, ok_all, n_nonzero = {}, True, 0
    for word in itertools.product(LET, repeat=3):
        w = " ".join(word)
        r = json.load(open(OUT / f"q2fan_{'_'.join(word)}.json"))
        dicts = [{k: sp.sympify(v, locals=LOC) for k, v in C.items()} for pc in r["per_config"] for C in pc.values()]
        ref = dicts[0]
        same = all(set(d) == set(ref) and all(sp.expand(d[k] - ref[k]) == 0 for k in ref) for d in dicts)
        sign = -1 if r["odd_source_eta"] else 1
        Cs = {k: sp.expand(sign * v) for k, v in ref.items() if sp.expand(v) != 0}
        pred = {k: sp.expand(sp.sympify(v, locals=LOC) / EPS ** 2 * 24) for k, v in q2.get(w, {}).items()}
        pred = {k: v for k, v in pred.items() if v != 0}
        match = set(Cs) == set(pred) and all(sp.expand(Cs[k] - pred[k]) == 0 for k in Cs)
        ok_all &= same and match
        n_nonzero += bool(Cs)
        rows[w] = {"same for 5 edges x 2 configurations x 2 gauges": same, "equals 24 Q_2 / eps^2": match,
                   "C_s (graph)": {k: str(v) for k, v in Cs.items()}, "24 Q_2 / eps^2 (calibrated)": {k: str(v) for k, v in pred.items()},
                   "seconds": r["seconds"]}
        if not (same and match):
            print("MISMATCH", w, rows[w])
    res = {"n = 1: W_c/N_c = D / vol R_1 = 2 D on all 16 pairs (D of both gauges, q1_density.json)": ok1, "n = 1 rows": rows1,
           "words": 64, "words with a non-zero fan": n_nonzero, "all words: one constant, and equal to the calibrated Q_2": ok_all,
           "rows": rows}
    json.dump(res, open(ROOT / "stage24" / "q2_fan.json", "w"), indent=1)
    print("non-zero words:", n_nonzero, " ALL OK:", ok_all)


if __name__ == "__main__":
    main()
