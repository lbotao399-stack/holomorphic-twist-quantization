"""Analysis of out/ff_deriv_perdiag.json: per-diagram densities on R_1 for f f -> (lambdabar, V) and their
derivative moments.  Prediction: diagram value with derivatives = K_S * 2 * int_{R1} rho * prod(weights),
weights for a derivative on B: i(r1 p1 + (r1+r2) p2), on A: i((1-r1) p1 + (1-r1-r2) p2)."""
import json, itertools
import sympy as sp
import pdiag as P
AN = P.AN
r1, r2 = sp.symbols("r1 r2", nonnegative=True)
def I(f):
    return sp.integrate(sp.integrate(sp.expand(f), (r2, 0, 1 - r1)), (r1, 0, 1))
b, c = AN.bp, AN.cp
u0 = sp.Symbol("u0")
S1 = json.dumps([[["A", "D", "x0"], ["B", "C", "x0"]], []])
S2 = json.dumps([[["A", "C", "x0"], ["B", "D", "x0"]], []])
# p1, p2 per structure (S1: f at x1 -> V leg momentum c; S2: c at x1 -> lambdabar momentum b)
mom = {S1: (c, b), S2: (b, c)}
dens = {("tri_gg", S1): r1, ("tri_gg", S2): 1 - r1 - r2, ("tri_3g", S1): 1 - r1, ("tri_3g", S2): r1 + r2}
data = json.load(open(P.HERE / "out" / "ff_deriv_perdiag.json"))
ext = [("L", 0, "C"), ("V", 1, "D")]
def kappa(e):
    k, gauge, ok, rest = AN.gauge_to_f(sp.expand(e), 1)
    return sp.factor(k), ok and rest == 0
base = {}
for k, v in data[str(((), ()))].items():
    d, ck = eval(k)
    kap, ok = kappa(sp.sympify(v))
    base.setdefault(ck, 0); base[ck] += sp.sympify(v)
K = {ck: kappa(v)[0] for ck, v in base.items()}
print("total base kappa:", K)
allok = True
for pat, ent in data.items():
    dA, dB = eval(pat)
    for k, v in ent.items():
        d, ck = eval(k)
        kap, ok = kappa(sp.sympify(v))
        p1, p2 = mom[ck]
        rho = dens[(d, ck)]
        w = 1
        for a in dB:
            w *= sp.I * (r1 * p1[a] + (r1 + r2) * p2[a])
        for a in dA:
            w *= sp.I * ((1 - r1) * p1[a] + (1 - r1 - r2) * p2[a])
        pred = sp.expand(K[ck] * 2 * I(rho * w))
        good = sp.simplify(kap - pred) == 0
        allok &= good and ok
        print(pat, d, "S1" if ck == S1 else "S2", "f-form", ok, "match", good)
print("ALL PER-DIAGRAM DENSITIES CONFIRMED:", allok)
