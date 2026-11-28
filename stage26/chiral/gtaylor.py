#!/usr/bin/env python3
"""gcompare in Taylor mode: per universal colour network, the class of every derivative pattern of total order <= N
(exact rationals, Dirichlet integrals).  Usage: python3 gtaylor.py MODEL N family ..."""
import sys, json
from math import factorial
from collections import defaultdict
import sympy as sp
import gcompare as GC
import exact as EX
import dpost as DP

def taylor_integrate(P, xs, Ls, N):
    """int_simplex P(x) exp(sum x_i L_i), truncated at total degree N in (al, be)"""
    n = len(xs)
    Pp = sp.Poly(sp.expand(P), *xs, *DP.al, *DP.be)
    tot = 0
    for mon, c in Pp.terms():
        a = mon[:n]; dab = sum(mon[n:])
        pref = c * sp.Mul(*[v ** e for v, e in zip((*DP.al, *DP.be), mon[n:])])
        for k in range(0, N - dab + 1):
            for m in DP.compositions(k, n):
                num = 1
                for ai, mi in zip(a, m):
                    num *= factorial(ai + mi)
                w = sp.Rational(num, factorial(n - 1 + sum(a) + k))
                lp = sp.Integer(1)
                for Li, mi in zip(Ls, m):
                    if mi:
                        lp *= Li ** mi / factorial(mi)
                tot += pref * w * lp
    return {sp.Integer(0): sp.expand(tot)}

if __name__ == "__main__":
    model, N = sys.argv[1], int(sys.argv[2])
    EX.integrate_simplex = lambda P, xs, Ls, N=N: taylor_integrate(P, xs, Ls, N)
    fams = {f"{a} {b}": (a, b, c) for a, b, c in [("f", "phib:P1", ["SbP1.L"]), ("phib:P1", "f", ["SbP1.L"]),
            ("f", "Psi:P1", ["LP1.L"]), ("Psi:P1", "f", ["LP1.L"]), ("phib:P1", "Psi:P1", ["L.L"]),
            ("Psi:P1", "phib:P1", ["L.L"]), ("f", "f", ["L.V", "SbP1.LP1"])]}
    out = {}
    for name in sys.argv[3:]:
        X, Y, chans = fams[name]
        res, one = GC.compare(model, X, Y, chans, ["P1"])
        allok = all(v["equal"] for v in res.values())
        out[name] = dict(N=N, networks=res, all_equal=allok)
        print(f"{X:9s} {Y:9s} general (g, R), patterns of order <= {N}: every network equal: {allok}  ({len(res)} networks)", flush=True)
        for k, v in res.items():
            print("     ", "EQUAL " if v["equal"] else "DIFFER", "DR" if v["DR"] else "--", "HK" if v["HK"] else "--", k[:150])
    json.dump(out, open(f"gtaylor_N{N}.json", "w"), indent=1)
