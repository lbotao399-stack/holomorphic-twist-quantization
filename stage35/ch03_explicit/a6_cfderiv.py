"""Analysis of out/cf_deriv.json: per diagram, the first-order derivative coefficients (on the two output momenta b, c)
relative to the zeroth order value, for the O(xi^2) boxes (channel L,L) and the O(xi) triangles (channel L,c)."""
import json, re
import numpy as np, sympy as sp
import pdiag as P
AN = P.AN
b, c = AN.bp, AN.cp
d = json.load(open(P.HERE / "out" / "cf_deriv.json"))
def grp(chan):
    out = {}
    for lab, ent in chan.items():
        k = P.canon(lab)
        k = (re.sub(r'd[01]', '', k[0]),) + k[1:]
        for ck, e in ent.items():
            cc = json.loads(ck); cc = (tuple(tuple(x) for x in cc[0]), tuple(tuple(x) for x in cc[1]))
            if ("A", "D") in cc[1] or ("A", "C") in cc[1]:
                continue           # one-site: c^A spectator
            key = (k, cc)
            out[key] = sp.expand(out.get(key, 0) + sp.sympify(e))
    return out
for ch in ["LL", "Lc"]:
    z = grp(d["() " + ch]); f0 = grp(d["(0,) " + ch]); f1 = grp(d["(1,) " + ch])
    print("==== channel", ch)
    keys = set(z) | set(f0) | set(f1)
    tot = {}
    for key in sorted(keys, key=str):
        E0 = z.get(key, 0); E1 = f0.get(key, 0); E2 = f1.get(key, 0)
        if E0 == 0 and E1 == 0 and E2 == 0: continue
        # fit E1 = i (al*b1 + be*c1) * E0 ,  E2 = i (al*b2 + be*c2) * E0  (valid when E0 has no momentum)
        al, be = sp.symbols("al be")
        eqs = sp.Poly(sp.expand(E1 - sp.I * (al * b[0] + be * c[0]) * E0), *sorted((E1 - E0).free_symbols | E0.free_symbols - {al, be}, key=str)).coeffs() if E0 != 0 else []
        sol = sp.solve(eqs, [al, be], dict=True) if eqs else None
        ok2 = None
        if sol:
            ok2 = sp.expand(E2 - sp.I * (sol[0].get(al, al) * b[1] + sol[0].get(be, be) * c[1]) * E0) == 0
        print(key[0][:4], key[1], "\n    E0 =", sp.factor(E0), "\n    fit (al, be) =", sol, " second direction consistent:", ok2)
