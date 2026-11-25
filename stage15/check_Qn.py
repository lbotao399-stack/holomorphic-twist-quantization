"""Stage 15, check 3: the closed formula for Q_n against Q^2 = 0, order by order in hbar."""
import itertools, json, os, sys, time
import sympy as sp
from qops import *
from qn import *

OUT = os.path.dirname(os.path.abspath(__file__))
log = {}
t0 = time.time()

# the formula at n = 1 is the operator Q1 of the paper
same = True
for word in itertools.product(LETTERS, repeat=2):
    st = {word: test_poly(2, 2)}
    same = same and not comb(Qn(st, 1), scale(Q1(st), -1))
log["n = 1: the formula is Theorem 8.1 (all pairs, derivative polynomial of degree <= 2)"] = same

# volumes
log["volume of R_n, n = 1..4"] = [str(integrate_region(sp.Integer(1), n)) for n in (1, 2, 3, 4)]

def run(m, length, deg, alphabet=LETTERS):
    ok, bad = True, []
    for word in itertools.product(alphabet, repeat=length):
        st = {word: test_poly(length, deg) if deg else sp.Integer(1)}
        r = order(st, m)
        if r:
            ok = False
            bad.append(" ".join(word))
    return ok, bad

tests = [(2, 2, 2, LETTERS), (2, 3, 2, LETTERS), (2, 4, 0, LETTERS),
         (3, 3, 1, LETTERS), (3, 4, 1, LETTERS), (3, 5, 0, ["c", "b"]),
         (4, 5, 0, ["c", "b"]), (4, 4, 1, ["c", "b"])]
if len(sys.argv) > 1:
    tests = tests[:int(sys.argv[1])]
for m, length, deg, alphabet in tests:
    ok, bad = run(m, length, deg, alphabet)
    key = (f"order hbar^{m} of Q^2 vanishes on all words of {length} letters"
           f"{' (gauge letters c, b)' if len(alphabet) == 2 else ''}, derivative polynomial of degree <= {deg}")
    log[key] = ok
    if bad:
        log["   fails on " + key[:28]] = bad[:12]
    print(key, ":", ok, f"   [{time.time() - t0:.0f}s]", flush=True)

for k, v in log.items():
    print(k, ":", v)
json.dump(log, open(os.path.join(OUT, "check_Qn.json"), "w"), indent=1, default=str)
