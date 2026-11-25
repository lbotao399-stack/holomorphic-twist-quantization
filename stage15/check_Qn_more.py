"""Stage 15, check 4: further orders of Q^2 = 0 for the closed formula (slower)."""
import itertools, json, os, time
import sympy as sp
from qops import *
from qn import *

OUT = os.path.dirname(os.path.abspath(__file__))
log, t0 = {}, time.time()
tests = [(3, 4, 0, LETTERS), (3, 4, 1, ["c", "b"]), (3, 5, 0, ["c", "b"]),
         (4, 4, 0, LETTERS), (4, 5, 0, ["c", "b"]), (4, 6, 0, ["c", "b"]), (5, 5, 0, ["c", "b"])]
for m, length, deg, alphabet in tests:
    ok, bad = True, []
    for word in itertools.product(alphabet, repeat=length):
        st = {word: test_poly(length, deg) if deg else sp.Integer(1)}
        if order(st, m):
            ok = False
            bad.append(" ".join(word))
    key = (f"order hbar^{m} of Q^2 vanishes on all words of {length} letters"
           f"{' (gauge letters c, b)' if len(alphabet) == 2 else ''}, derivative polynomial of degree <= {deg}")
    log[key] = ok
    if bad:
        log["   fails: " + key] = bad[:12]
    print(key, ":", ok, f"   [{time.time() - t0:.0f}s]", flush=True)
    json.dump(log, open(os.path.join(OUT, "check_Qn_more.json"), "w"), indent=1, default=str)
