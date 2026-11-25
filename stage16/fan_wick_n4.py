"""Stage 16: the four-loop fan graph by exact Wick contraction, on a selection of input words.

Same engine and conventions as fan_wick.py (n = 4: five letters, five cubic vertices, nine edges).
For each word and each of the nine positions c of the heat kernel:  W_c = C * N_c,  C compared with B_4.
Usage:  python3 fan_wick_n4.py [word ...]     (words as  c,b,b,b,b)
"""
import sys, os, json, time, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fan_wick import Fan, CFG, Theory, LETTERS, Fr
from fan_wick_n3 import chain, HAT
OUTDIR = HERE
import sympy as sp

MOM = CFG[0] + [(Fr(1, 9), Fr(-5, 6), Fr(3, 11), Fr(2, 13))]
WORDS = ["c b b b b", "b c b b b", "b b c b b", "b b b c b", "b b b b c", "b b b b b",      # gauge words
         "g be b b b", "b g be b b", "be be be b b", "b be b be b", "g b b b b", "be b b b b", "b b g b be",   # with matter letters
         "c c b b b", "b b g g b", "c b c b b", "g g be be b"]                               # B_4 = 0 (fewer than four antifield letters)

if __name__ == "__main__":
    words = [w.replace(",", " ") for w in sys.argv[1:]] or WORDS
    n = 4
    t0 = time.time()
    fan = Fan(n, MOM[:n + 1], MOM[n + 1], Theory(1, "adjoint"))
    print(f"setup done [{time.time() - t0:.0f}s]", flush=True)
    path = os.path.join(OUTDIR, "fan_wick_n4.json")
    log = json.load(open(path)) if os.path.exists(path) else {}
    for w in words:
        word = tuple(w.split())
        O = fan.operator(word)
        coeffs = {}
        for marked in fan.edges:
            Wc = fan.amplitude(O, marked)
            Nc = fan.numerator(marked)
            coeffs[marked] = {fan.word_of(m): cf / Nc for m, cf in Wc.items()}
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
        log[w] = {"engine": {k: repr(v) for k, v in ref.items()}, "same for all nine positions": same, "equals B_4 with coefficient +1": match,
                  "B_4": {f"{a} {b_}": str(v) for (a, b_), v in want.items()}}
        print(w, "| same for the 9 positions:", same, "| equals B_4:", match, "|", log[w]["engine"], f"[{time.time() - t0:.0f}s]", flush=True)
        json.dump(log, open(path, "w"), indent=1)
    print("all words: same for the nine positions:", all(v["same for all nine positions"] for v in log.values()),
          "| equal to B_4:", all(v["equals B_4 with coefficient +1"] for v in log.values()), flush=True)
