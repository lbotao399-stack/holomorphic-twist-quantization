"""Stage 16: the three-loop fan graph by exact Wick contraction, all 256 input words.

Same engine and conventions as fan_wick.py (n = 3: four letters, four cubic vertices, seven edges).
For each input word and each of the seven positions c of the heat kernel:   W_c = C * N_c,
and C is compared with the chain of brackets B_3 of stage 15 (translation engine -> paper: a sign -1 for
every letter c or b in the input and in the output word, as at one and two loops).
Usage:  python3 fan_wick_n3.py <configuration 0|1>
"""
import sys, os, json, time, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fan_wick import Fan, CFG, Theory, LETTERS
OUTDIR = HERE
import sympy as sp

S = {"c": {("c", "c"): 1}, "g": {("c", "g"): 1, ("g", "c"): -1},
     "be": {("c", "be"): 1, ("be", "c"): 1, ("g", "g"): 1},                      # lambda = 1 in the engine
     "b": {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}}
BR = {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}
HAT = {"c": -1, "b": -1, "g": 1, "be": 1}


def chain(letters):
    cur = dict(S[letters[0]])
    for L in letters[1:]:
        nxt = {}
        for (E, U), a in cur.items():
            for (V, W), b_ in S[L].items():
                if (U, V) in BR:
                    nxt[(E, W)] = nxt.get((E, W), 0) + a * b_ * BR[(U, V)]
        cur = nxt
    return {k: v for k, v in cur.items() if v != 0}


if __name__ == "__main__":
    ci = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    n, cfg = 3, CFG[ci]
    t0 = time.time()
    fan = Fan(n, cfg[:n + 1], cfg[n + 1], Theory(1, "adjoint"))
    table, same_all, match_all, nonzero = {}, True, True, 0
    for word in itertools.product(LETTERS, repeat=n + 1):
        O = fan.operator(word)
        if O is None:
            continue
        coeffs = {}
        for marked in fan.edges:
            Wc = fan.amplitude(O, marked)
            Nc = fan.numerator(marked)
            coeffs[marked] = {fan.word_of(m): cf / Nc for m, cf in Wc.items()}
        ref = coeffs[fan.edges[0]]
        same = all(coeffs[e] == ref for e in fan.edges)
        # translate to the paper's letters and compare with B_3
        got = {}
        for out, cf in ref.items():
            parts = out.split()                                  # R(x0) E(x1) E'(x2)
            E, E2 = parts[1].split("(")[0], parts[2].split("(")[0]
            if E in HAT and E2 in HAT:
                sgn = HAT[E] * HAT[E2]
                for L in word:
                    sgn *= HAT[L]
                z = sp.Rational(cf.re.numerator, cf.re.denominator) + sp.I * sp.Rational(cf.im.numerator, cf.im.denominator)
                got[(E, E2)] = sgn * z
        want = chain(word)
        match = set(got) == set(want) and all(sp.simplify(got[k] - want[k]) == 0 for k in want)
        same_all, match_all = same_all and same, match_all and match
        if ref:
            nonzero += 1
            table[" ".join(word)] = {"engine": {k: repr(v) for k, v in ref.items()}, "same for all seven positions": same, "equals B_3": match}
        print(" ".join(word), "| same for the 7 positions:", same, "| equals B_3:", match, "|", {k: repr(v) for k, v in ref.items()}, f"[{time.time() - t0:.0f}s]", flush=True)
    log = {f"n = 3, configuration {ci}: W_c / N_c is the same for all 7 positions of the heat kernel, all 256 words": same_all,
           f"n = 3, configuration {ci}: the coefficient equals the chain of brackets B_3 with coefficient +1, all 256 words": match_all,
           "number of input words with a non-zero result": nonzero, "number of non-zero words of B_3": sum(1 for w in itertools.product(LETTERS, repeat=4) if chain(w)),
           "table": table}
    for k, v in log.items():
        if not isinstance(v, dict):
            print(k, ":", v, flush=True)
    json.dump(log, open(os.path.join(OUTDIR, f"fan_wick_n3_config{ci}.json"), "w"), indent=1, default=str)
