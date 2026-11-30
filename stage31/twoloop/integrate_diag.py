#!/usr/bin/env python3
"""Stage 31, two loops: integrate the holomorphic-plane numerators of symnum.py with the heat-kernel cut measure.

For each row (diagram, word, gauge, cut) and letter pair (E, E'):
  1. routing and Kirchhoff saddle (integ.py); n(t) = U^4 N(kap = KL/U), F = n / U^6 (degree -4);
  2. power counting of I(Lam) = int_{[1,Lam]^4} [F(1,u) - F(0,u)]: for every non-empty set S of propagator lines,
     omega_S = leading power of lambda in F(1, lambda u_S, u) - F(0, lambda u_S, u) (generic rational u);
     omega_S + |S| < 0 for all S  <=>  no log(L/eps) (no subdivergence) and a finite limit;
  3. I(oo) by cutint.cut_integral_sd at two grid sizes (error estimate);
  4. value = sign (quartic diagrams -1) * I, as a combination g^i ybar^j (exact coefficients, numerical integrals).
Output out/int_d<i>.json.   Usage: python3 integrate_diag.py diagram_index [n1,n2]
"""
from pathlib import Path
import itertools, json, random, sys, time
import numpy as np
import sympy as sp
import integ as IG
import cutint as CI

OUT = Path(__file__).resolve().parent / "out"
K1, K2, L1, L2 = sp.symbols("q0:4")
g, ybar = sp.symbols("g ybar")
LOC = {"I": sp.I, "g": g, "ybar": ybar, "q0": K1, "q1": K2, "q2": L1, "q3": L2, "sqrt": sp.sqrt}


def setup(rec):
    lines = [(lab, a[0], b[0]) for lab, a, b in rec["lines"]]
    verts = sorted({x for _, a, b in lines for x in (a, b)})
    E_at = rec["diagram"].split("E@")[1].split()[0]
    E2_at = rec["diagram"].split("E'@")[1].split()[0]
    ext = {"O": [(-1, -1)]}
    ext.setdefault(E_at, []).append((1, 0))
    ext.setdefault(E2_at, []).append((0, 1))
    free = []
    for name in rec["free"]:
        free.append(next(lab for lab, a, b in rec["lines"] if a == ["O", name]))
    route = IG.scalar_routing(lines, verts, ext, free)
    T = {lab: sp.Symbol("t_" + lab, positive=True) for lab, _, _ in lines}
    U, mom, KL = IG.saddle(route, T)
    return lines, route, T, U, KL


def n_of_t(Npoly, U, KL):
    """U^4 N(kap = KL/U) as a polynomial in t"""
    P = sp.Poly(sp.expand(Npoly), K1, K2, L1, L2)
    X = {K1: KL[0, 0], K2: KL[0, 1], L1: KL[1, 0], L2: KL[1, 1]}
    out = 0
    for mon, cf in P.terms():
        j = sum(mon)
        assert j <= 4, "numerator degree > 4 in the loop momenta"
        term = cf * U ** (4 - j)
        for v, e in zip((K1, K2, L1, L2), mon):
            term *= X[v] ** e
        out += term
    return sp.expand(out)


def power_counting(nexpr, U, T, cut, trials=2):
    """{S: omega_S + |S|} for all non-empty S of propagator lines"""
    t0 = T[cut]
    others = [lab for lab in T if lab != cut]
    lam = sp.Symbol("lam", positive=True)
    res = {}
    for r in range(1, len(others) + 1):
        for S in itertools.combinations(others, r):
            worst = None
            for _ in range(trials):
                vals = {T[l]: sp.Rational(random.randint(2, 40), random.randint(2, 17)) for l in others}
                sub = {T[l]: (lam * vals[T[l]] if l in S else vals[T[l]]) for l in others}
                n1 = sp.expand(nexpr.subs(sub).subs(t0, 1)); U1 = sp.expand(U.subs(sub).subs(t0, 1))
                n0 = sp.expand(nexpr.subs(sub).subs(t0, 0)); U0 = sp.expand(U.subs(sub).subs(t0, 0))
                num = sp.Poly(sp.expand(n1 * U0 ** 6 - n0 * U1 ** 6), lam)
                den = sp.Poly(sp.expand(U1 ** 6 * U0 ** 6), lam)
                om = (num.degree() - den.degree()) if not num.is_zero else -99
                worst = om if worst is None else max(worst, om)
            res[",".join(S)] = worst + len(S)
    return res


def split_couplings(expr):
    """{(i, j): numeric polynomial} for expr = sum g^i ybar^j N_ij"""
    P = sp.Poly(sp.expand(expr), g, ybar)
    return {m: c for m, c in P.terms()}


def main():
    idx = int(sys.argv[1])
    ns = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [30, 40]
    rec = json.load(open(OUT / f"sym_d{idx}.json"))
    lines, route, T, U, KL = setup(rec)
    path = OUT / f"int_d{idx}.json"
    res = json.load(open(path)) if path.exists() else {"diagram": rec["diagram"], "U": str(U), "route": {k: [str(x) for x in v] for k, v in route.items()}, "rows": {}}
    for tag, row in rec["rows"].items():
        cut = tag.split("cut ")[1]
        for pairname, Nstr in row["N / eps(b,c)^2"].items():
            key = f"{tag} | {pairname}"
            if key in res["rows"]:
                continue
            t1 = time.time()
            N = sp.sympify(Nstr, locals=LOC)
            parts = split_couplings(N)
            out = {"coupling parts": {}, "sign (quartic: -1)": row["sign (quartic: -1)"], "odd": row["odd"]}
            for (i, j), Nij in parts.items():
                nexpr = n_of_t(Nij, U, KL)
                pc = power_counting(nexpr, U, T, cut)
                bad = {S: v for S, v in pc.items() if v >= 0}
                vals = []
                if not bad:
                    re_, im_ = sp.expand(nexpr).as_real_imag()
                    for comp in (re_, im_):
                        if comp == 0:
                            vals.append([0.0 for _ in ns])
                            continue
                        dF = CI.make_dF(comp, U, T, cut)
                        vals.append([float(CI.cut_integral_sd(dF, n=n)) for n in ns])
                out["coupling parts"][f"g^{i} ybar^{j}"] = {
                    "subdivergent directions (omega_S+|S| >= 0)": bad,
                    "I (re) at n=" + ",".join(map(str, ns)): vals[0] if vals else None,
                    "I (im) at n=" + ",".join(map(str, ns)): vals[1] if vals else None}
            out["seconds"] = round(time.time() - t1, 1)
            res["rows"][key] = out
            print(key, json.dumps(out["coupling parts"]), out["seconds"], "s", flush=True)
            json.dump(res, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
