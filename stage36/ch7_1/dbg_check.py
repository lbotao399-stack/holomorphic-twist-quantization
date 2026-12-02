import sys
sys.path.insert(0, '.')
from oneloop_check import *
import sympy as sp
fam, X, Y = sys.argv[1], sys.argv[2], sys.argv[3]
res, (Theta, uPp, uR, uQx_Pp, uQx_R) = RUN.run(fam, X, Y)
E = MarkedEngine(fam)
dT = s_derivative(Theta)
ii = term_ii(E, X, Y); iv = term_iv(E, X, Y)
CD = ColourData("su2_2+2+1")
xk, yk = LETTER_COLOUR[X], LETTER_COLOUR[Y]
P = {"dT": nsym(numeric_entries(ts_entries(dT), CD, xk, yk)),
     "QuPp": nsym(numeric_entries(ts_entries(Q2site(uPp)), CD, xk, yk)),
     "QuR": nsym(numeric_entries(ts_entries(Q2site(uR)), CD, xk, yk)),
     "ii": nsym(numeric_entries(ii, CD, xk, yk)),
     "iv": nsym(numeric_entries(iv, CD, xk, yk))}
names = ["q%d" % i for i in range(4)] + ["a%d" % i for i in range(4)] + ["b%d" % i for i in range(4)] + ["s"]
syms = sp.symbols(names)
def tosym(p):
    tot = 0
    for e, c in p.items():
        m = c.sym() if hasattr(c, "sym") else sp.sympify(str(c))
        for v, k in zip(syms, e):
            m *= v ** k
        tot += m
    return sp.expand(tot)
keys = sorted(set().union(*[set(v) for v in P.values()]), key=str)
for k in [kk for kk in keys if kk[0] != kk[1] or kk[0] != "c"][:10] + keys[:2]:
    print(k)
    for nm, N in P.items():
        if k in N:
            print("   ", nm, [str(sp.factor(tosym(p))) for p in N[k]])
