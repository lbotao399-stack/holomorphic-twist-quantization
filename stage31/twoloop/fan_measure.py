#!/usr/bin/env python3
"""Stage 31, two loops: the heat-kernel cut measure of the fan is the flat measure on R_2 (all derivative orders).

1. Identity (exact, sympy): with N_c the holomorphic fan numerator of cut c at the Kirchhoff saddle,
       U^-2 N_c(saddle) = eps(p1,p2)^2 * t_c t_k0 t_k1 t_k2 / U^4          for every cut line c.
   Hence the -K_0 (t_c = 0) part vanishes identically, and with the inverse Kirchhoff map of
   article_rewrite ch08 Prop. prop:sn-fan (t_r = tau/nu_r, u_r = tau mu_r/(nu_{r-1} nu_r), U = tau^2/prod nu,
   |d(t,u)/d(tau,alpha,beta)| = tau^4/prod nu^3) the slice t_c = eps carries  G d^4t = d^2alpha d^2beta:
       I_c[f] = int_{R_2, t_c <= t_e <= Lam t_c} f(alpha, beta),     sum_c I_c[f] -> int_{R_2} f    (Lam -> oo)
   for every test function f of the spoke currents q_r = alpha_r p1 + beta_r p2 (derivatives / exponential sources on
   the input letters).
2. Exact flat moments int_{R_2} m(alpha, beta) for all monomials of degree <= 2 (sympy; parametrization
   alpha_r = rho_r beta_r, rho_0 >= rho_1 >= rho_2 >= 0).
3. The same moments from the heat-kernel cut integrals (cutint.py, two grids), summed over the 5 cuts.
Writes out/fan_measure.json.   Usage: python3 fan_measure.py [n1,n2]
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp
import fan_ref_common as FC
import integ as IG
import cutint as CI

OUT = Path(__file__).resolve().parent / "out"
U, T = FC.U, FC.T
CUTS = ["k0", "k1", "k2", "r1", "r2"]


def identity_check():
    res = {}
    for c in CUTS:
        n = FC.Nc(c)                                   # = U^4 N_c(saddle) / eps^2
        res[c] = sp.expand(n - T[c] * T["k0"] * T["k1"] * T["k2"] * U ** 2) == 0
    return res


def spoke_coeffs():
    """alpha_r, beta_r as (numerator polynomial, U): q_{k_r} = (c1 p1 + c2 p2)/U"""
    route = IG.scalar_routing(FC.lines, FC.verts, FC.ext, ["k0", "k1"])
    U2, mom, _ = IG.saddle(route, T)
    assert sp.expand(U2 - U) == 0
    a = [sp.expand(mom[f"k{r}"][0]) for r in range(3)]
    b = [sp.expand(mom[f"k{r}"][1]) for r in range(3)]
    assert sp.expand(sum(a) - U) == 0 and sp.expand(sum(b) - U) == 0
    return a, b


def flat_moment(mon):
    """exact int_{R_2} prod alpha_r^i_r beta_r^j_r"""
    b1, b2, r1, r2 = sp.symbols("b1 b2 r1 r2", positive=True)
    b0 = 1 - b1 - b2
    al = [None, r1 * b1, r2 * b2]
    al[0] = 1 - al[1] - al[2]
    be = [b0, b1, b2]
    f = sp.Integer(1)
    for r in range(3):
        f *= al[r] ** mon[r] * be[r] ** mon[3 + r]
    f = sp.expand(f * b1 * b2)
    inner = sp.integrate(f, (r1, r2, (1 - r2 * b2) / (1 - b2)))
    inner = sp.integrate(sp.expand(inner), (r2, 0, 1))
    inner = sp.cancel(sp.together(inner))
    outer = sp.integrate(inner, (b1, 0, 1 - b2))
    outer = sp.integrate(sp.cancel(sp.together(outer)), (b2, 0, 1))
    return sp.nsimplify(sp.simplify(outer)) if False else sp.simplify(outer)


def monomials(deg):
    out = []
    for d in range(deg + 1):
        for mon in itertools.product(range(d + 1), repeat=6):
            if sum(mon) == d:
                out.append(mon)
    return out


def hk_moment(mon, a, b, ns):
    d = sum(mon)
    P = sp.Integer(1)
    for r in range(3):
        P *= a[r] ** mon[r] * b[r] ** mon[3 + r]
    vals = {}
    for c in CUTS:
        num = sp.expand(T[c] * T["k0"] * T["k1"] * T["k2"] * P)       # F = num / U^(4+d)
        dF = CI.make_dF_k(num, U, T, c, 4 + d)
        vals[c] = [float(CI.cut_integral_sd(dF, n=n)) for n in ns]
    tot = [sum(vals[c][i] for c in CUTS) for i in range(len(ns))]
    return vals, tot


def main():
    ns = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [30, 40]
    res = {"identity U^-2 N_c = t_c t_k0 t_k1 t_k2 / U^4 (all cuts)": identity_check()}
    print(res, flush=True)
    a, b = spoke_coeffs()
    rows = {}
    for mon in monomials(2):
        if sum(mon) == 0:
            continue
        # use alpha_0 = 1 - alpha_1 - alpha_2 etc.: keep only monomials without index 0 to avoid redundancy
        if mon[0] or mon[3]:
            continue
        t0 = time.time()
        exact = flat_moment(mon)
        per, tot = hk_moment(mon, a, b, ns)
        name = "*".join(f"{'ab'[k // 3]}{k % 3}^{e}" for k, e in enumerate(mon) if e)
        rows[name] = {"flat (exact)": str(exact), "flat (float)": float(exact), "HK sum over cuts": tot,
                      "HK - flat (finest grid)": tot[-1] - float(exact),
                      "HK per cut (finest grid)": {c: v[-1] for c, v in per.items()}, "seconds": round(time.time() - t0)}
        print(name, rows[name]["flat (exact)"], tot, rows[name]["HK - flat (finest grid)"], flush=True)
        json.dump(dict(res, moments=rows), open(OUT / "fan_measure.json", "w"), indent=1)
    res["moments"] = rows
    res["max |HK - flat|"] = max(abs(r["HK - flat (finest grid)"]) for r in rows.values())
    json.dump(res, open(OUT / "fan_measure.json", "w"), indent=1)
    print("max |HK - flat| =", res["max |HK - flat|"])


if __name__ == "__main__":
    main()
