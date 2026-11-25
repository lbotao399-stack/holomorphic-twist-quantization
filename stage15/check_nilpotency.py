"""Stage 15, check 1:  Q0^2 = 0,  [Q0,Q1] = 0,  and the value of Q1^2  (planar, matrix letters)."""
import itertools, json, os
import sympy as sp
from qops import *

OUT = os.path.dirname(os.path.abspath(__file__))
log = {}

# Q0^2 = 0 and {Q0,Q1} = 0 on all words of length 1, 2, 3, with a generic derivative polynomial
for n, deg in ((1, 3), (2, 2), (3, 1)):
    ok0, ok01, bad = True, True, []
    for word in itertools.product(LETTERS, repeat=n):
        st = {word: test_poly(n, deg)}
        ok0 = ok0 and not Q0(Q0(st))
        anti = comb(Q0(Q1(st)), Q1(Q0(st)))
        if anti:
            ok01 = False
            bad.append(" ".join(word))
    log[f"Q0^2 = 0 on all words of {n} letters, derivative polynomial of degree <= {deg}"] = ok0
    log[f"Q0 Q1 + Q1 Q0 = 0 on all words of {n} letters, derivative polynomial of degree <= {deg}"] = ok01
    if bad:
        log[f"   words of {n} letters on which it fails"] = bad

# Q1^2
for n in (2, 3):
    nz = {}
    for word in itertools.product(LETTERS, repeat=n):
        r = Q1(Q1({word: sp.Integer(1)}))
        if r:
            nz[" ".join(word)] = {" ".join(k): str(sp.factor(v)) for k, v in r.items()}
    log[f"Q1^2 on words of {n} letters without derivatives: number of words with Q1^2 != 0"] = len(nz)
    if n == 2:
        log["Q1^2 on pairs (values)"] = nz
    else:
        log["Q1^2 on triples: examples"] = {k: nz[k] for k in list(nz)[:4]}
        log["Q1^2 on triples: all words with non-zero value"] = sorted(nz)

for k, v in log.items():
    if isinstance(v, dict):
        print(k)
        for kk, vv in v.items():
            print("    ", kk, ":", vv)
    else:
        print(k, ":", v)
json.dump(log, open(os.path.join(OUT, "check_nilpotency.json"), "w"), indent=1, default=str)
