#!/usr/bin/env python3
"""Stage 24: the five-loop fan of the holomorphic theory by exact Wick contraction (engine and conventions of
stage16/fan_wick.py, fan_wick_n4.py): six letters, six cubic vertices, eleven edges.  For each word and each of the
eleven positions c of the heat kernel, W_c = C * N_c with one C, and C = B_5 (the chain of brackets) with the sign
rule of Stage 16 (a sign -1 for each c or b in the input and output words).
Independent test of the induction of Proposition prop:Bn (report).  One word per process:
    python3 stage24/fan_wick_n5.py b,b,b,b,b,b      -> stage24/out/fan_wick_n5_<word>.json
"""
import sys, os, json, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "stage16"))
from fan_wick import Fan, CFG, Theory, Fr
from fan_wick_n3 import chain, HAT
import sympy as sp

MOM = CFG[0] + [(Fr(1, 9), Fr(-5, 6), Fr(3, 11), Fr(2, 13)), (Fr(-2, 11), Fr(3, 13), Fr(5, 7), Fr(-1, 8))]

if __name__ == "__main__":
    w = sys.argv[1].replace(",", " ")
    word = tuple(w.split())
    n = 5
    assert len(word) == n + 1
    t0 = time.time()
    fan = Fan(n, MOM[:n + 1], MOM[n + 1], Theory(1, "adjoint"))
    O = fan.operator(word)
    coeffs = {}
    for marked in fan.edges:
        Wc = fan.amplitude(O, marked)
        Nc = fan.numerator(marked)
        coeffs[marked] = {fan.word_of(m): cf / Nc for m, cf in Wc.items()}
        print(w, marked, len(Wc), f"[{time.time() - t0:.0f}s]", flush=True)
    ref = coeffs[fan.edges[0]]
    same = all(coeffs[e] == ref for e in fan.edges)
    got = {}
    for out, cf in ref.items():
        parts = out.split()
        E, E2 = parts[1].split("(")[0], parts[2].split("(")[0]
        if E in HAT and E2 in HAT:
            sgn = HAT[E] * HAT[E2]
            for L in word:
                sgn *= HAT[L]
            got[(E, E2)] = sgn * (sp.Rational(cf.re.numerator, cf.re.denominator) + sp.I * sp.Rational(cf.im.numerator, cf.im.denominator))
    want = chain(word)
    match = set(got) == set(want) and all(sp.simplify(got[k] - want[k]) == 0 for k in want)
    res = {"word": w, "same C for all 11 positions": same, "C equals B_5 (coefficient +1)": match,
           "C": {f"{a} {b}": str(v) for (a, b), v in got.items()}, "B_5": {f"{a} {b}": str(v) for (a, b), v in want.items()},
           "seconds": round(time.time() - t0)}
    json.dump(res, open(os.path.join(ROOT, "stage24", "out", f"fan_wick_n5_{w.replace(' ', '_')}.json"), "w"), indent=1)
    print(w, "| same for 11 positions:", same, "| equals B_5:", match, res["C"], f"[{time.time() - t0:.0f}s]", flush=True)
