#!/usr/bin/env python3
"""Stage 26 (chiral): all-order comparison of the generating functions at random points.

For random complex theta = (al1, al2, be1, be2) and external holomorphic momenta, both sides of the general-(g, R, W)
comparison are evaluated as complete functions (every derivative order at once), network by network, with
    int_{Delta_{n-1}} x^a exp(sum_i x_i L_i) dx = (prod_i a_i!) exp[L_1^(a_1+1), ..., L_n^(a_n+1)]
(Hermite-Genocchi; the confluent divided difference is the corner entry of exp of the bidiagonal matrix with the
nodes on the diagonal and ones above it).  The Duhamel parameter s is integrated by 24-point Gauss-Legendre
quadrature (the integrand is a polynomial times exp(linear in s)).
Usage: python3 nall.py "X Y" ...      (model gen; families and channels as in ntaylor.py)
"""
import gc, json, sys, time
from collections import defaultdict
from math import factorial
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import dpost as DP
import analyze as AN
import ccompare as CC
import gcompare as GC
import ntaylor as NT

GLX, GLW = np.polynomial.legendre.leggauss(24)
GLX, GLW = (GLX + 1) / 2, GLW / 2


def dd_exp(nodes, mult):
    """exp[z_1^(m_1), ..., z_n^(m_n)] via the bidiagonal matrix exponential"""
    z = np.concatenate([[v] * m for v, m in zip(nodes, mult)])
    K = len(z)
    J = np.diag(z.astype(complex)) + np.diag(np.ones(K - 1, dtype=complex), 1)
    return expm(J)[0, K - 1]


def simplex_moment(a, L):
    return np.prod([factorial(k) for k in a]) * dd_exp(L, [k + 1 for k in a])


def sym_terms(expr, gens):
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    return {m: complex(c) for m, c in sp.Poly(expr, *gens).terms()}


def dr_side(model, X, Y, chans, th, mom):
    sub = dict(zip((*AN.bp, *AN.cp), mom)); sub.update(dict(zip(NT.TH, th)))
    acc = defaultdict(lambda: defaultdict(complex))
    for code in chans:
        data = NT.load_channel(model, X, Y, code)
        ext = data["externals"]
        pre = DP.prefactors(data, list(data["results"].keys()))
        del data
        for (ck, sig), P in pre.items():
            if P == 0 or (ck[1] and any(set(p) & {"A", "B"} for p in ck[1])):
                continue
            n = sig[0]
            e = GC._onshell(P, ext).subs(sub)
            Ls = [sp.expand(L.subs(sub)) for L in DP.nodes(sig)]
            Lc = [(complex(L.subs(DP.s_, 0)), complex(sp.expand(L).coeff(DP.s_))) for L in Ls]
            terms = sym_terms(e, list(DP.xs[:n]) + [DP.s_] + list(NT.LETTERS))
            res = defaultdict(complex)
            for sk, wk in zip(GLX, GLW):
                Lv = np.array([c0 + c1 * sk for c0, c1 in Lc])
                cache = {}
                for m, c in terms.items():
                    a, js, lk = m[:n], m[n], m[n + 1:]
                    if a not in cache:
                        cache[a] = simplex_moment(a, Lv)
                    res[lk] += wk * c * sk ** js * cache[a]
            nets = []
            for c0, facl in GC.from_engine_key(ck):
                c = GC.canon(facl)
                if c is None:
                    continue
                for bk, coef in GC.reduce(*c).items():
                    nets.append((bk, complex(c0 * coef)))
            for lk, v in res.items():
                for bk, cf in nets:
                    acc[bk][lk] += cf * v
        del pre
        gc.collect()
    return acc


def hk_side(X, Y, chans, species, th, mom):
    sub = dict(zip((*AN.bp, *AN.cp), mom)); sub.update(dict(zip(NT.TH, th)))
    acc = defaultdict(lambda: defaultdict(complex))
    pre_in = sp.Integer(1)
    for k in (X.split(":")[0], Y.split(":")[0]):
        if k == "f":
            pre_in *= sp.I / 2
    # gaugino letters: lambdabar_a = (1/2) d_{+a} c, i.e. the c-letter kernel times (1/2) i q_a at that site
    lbX = int(X[2]) if X.startswith("lb") else None
    lbY = int(Y[2]) if Y.startswith("lb") else None
    terms = GC.hk_networks("c" if lbX is not None else X, "c" if lbY is not None else Y)
    if X == "f" and Y == "f":
        terms += GC.hk_networks_ff_matter(species)
    al, be = DP.al, DP.be
    for code in chans:
        ext = code.split(".")
        for coef, facs, E1, E2 in terms:
            e1, e2 = E1.split(":")[0], E2.split(":")[0]
            for assign in ((0, 1), (1, 0)):
                legE = {assign[0]: e1, assign[1]: e2}
                if not all(CC._field_matches(legE[l], ext[l]) for l in (0, 1)):
                    continue
                if any(":" in E and not ext[l].endswith(E.split(":")[1]) for l, E in ((assign[0], E1), (assign[1], E2))):
                    continue
                ren = {"K1": "C" if assign[0] == 0 else "D", "K2": "D" if assign[1] == 1 else "C"}
                c = GC.canon([tuple(ren.get(x, x) for x in f) for f in facs])
                if c is None:
                    continue
                U = AN.bp if assign[0] == 0 else AN.cp
                Vv = AN.cp if assign[1] == 1 else AN.bp
                sign = (-1) ** (CC.PAR[e1] * CC.PAR[e2]) if assign == (1, 0) else 1
                eps = U[0] * Vv[1] - U[1] * Vv[0]
                lett = sp.Integer(1)
                for site, E in ((assign[0], e1), (assign[1], e2)):
                    lett *= {"c": CC.cc[site], "phib": CC.PB[site], "Psi": CC.PS[site], "f": -2 * sp.I * CC.FF[site]}[E]
                UV = (U[0] + Vv[0], U[1] + Vv[1])
                ys = sp.symbols("y1:4")
                extra = sp.Integer(1)
                if lbX is not None:
                    extra *= sp.I / 2 * (ys[0] * U[lbX] + ys[2] * UV[lbX])
                if lbY is not None:
                    extra *= sp.I / 2 * (ys[0] * Vv[lbY] + ys[1] * UV[lbY])
                dens = sp.expand(coef * sp.Rational(-1, 2) * eps * lett * sign * pre_in * extra).subs(sub)
                nodes = np.array([complex(sp.expand(sp.I * sum(al[i] * q0[i] + be[i] * q1[i] for i in range(2))).subs(sub))
                                  for q0, q1 in ((U, Vv), ((0, 0), UV), (UV, (0, 0)))])
                for m, cv in sym_terms(dens, list(ys) + list(NT.LETTERS)).items():
                    a, lt = m[:3], m[3:]
                    I3 = simplex_moment(a, nodes)
                    for bk, cf in GC.reduce(*c).items():
                        acc[bk][lt] += complex(cf) * cv * I3
    return acc


def compare(model, X, Y, chans, species, seeds=(11, 12, 13)):
    out = {}
    for seed in seeds:
        rng = np.random.default_rng(seed)
        mom = [complex(*rng.normal(size=2)) for _ in range(4)]
        th = [complex(*rng.normal(size=2)) for _ in range(4)]
        dr = dr_side(model, X, Y, chans, th, mom)
        hk_chans = sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans})
        hk = hk_side(X, Y, hk_chans, species, th, mom)
        for bk in set(dr) | set(hk):
            for lk in set(dr.get(bk, {})) | set(hk.get(bk, {})):
                a, b = dr.get(bk, {}).get(lk, 0), hk.get(bk, {}).get(lk, 0)
                key = f"{bk} letters={lk}"
                r = out.setdefault(key, dict(equal=True, DR=0.0, HK=0.0, maxrel=0.0))
                scale = max(abs(a), abs(b))
                r["equal"] &= bool(abs(a - b) <= 1e-8 * max(scale, 1.0))
                r["DR"] = max(r["DR"], abs(a)); r["HK"] = max(r["HK"], abs(b))
                r["maxrel"] = max(r["maxrel"], abs(a - b) / max(scale, 1e-12))
    return out


if __name__ == "__main__":
    model = "gen"
    FAMS = NT.fams("P")
    names = sys.argv[1:] or list(FAMS)
    p = HERE / "nall_gen.json"
    old = json.load(open(p)) if p.exists() else {}
    for name in names:
        X, Y, chans = FAMS[name]
        chans = NT.with_ghost_channels(chans)
        try:
            for c in chans:
                NT.load_channel(model, X, Y, c)
        except FileNotFoundError as e:
            print(name, "incomplete:", e, flush=True); continue
        t0 = time.time()
        res = compare(model, X, Y, chans, ["P"])
        allok = all(v["equal"] for v in res.values())
        old[name] = dict(all_equal=allok, channels=chans, networks=res)
        print(f"{X:7s} {Y:7s} all orders (3 random theta, momenta): all networks equal: {allok}  channels {chans}"
              f"  ({time.time() - t0:.0f}s)", flush=True)
        for k, v in res.items():
            print("     ", "EQUAL " if v["equal"] else "DIFFER", "DR %.4g HK %.4g rel %.1e" % (v["DR"], v["HK"], v["maxrel"]),
                  k[:150], flush=True)
        json.dump(old, open(p, "w"), indent=1)
        gc.collect()
