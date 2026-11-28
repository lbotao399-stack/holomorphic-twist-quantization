#!/usr/bin/env python3
"""Stage 26 (chiral): fast general-(g, R) comparison, pattern by pattern.

Same comparison as gcompare.py (universal colour networks of F_{abc} and rho(a)_{IJ}, reduced with the representation
property and Jacobi only; no group is chosen), but the two external holomorphic momenta are set to random complex
numbers and the theta variables (al1, al2, be1, be2) stay symbolic: every derivative pattern of total order <= N is
compared separately.  The simplex integrals
    int_{Delta_{n-1}} x^a exp(sum_i x_i L_i) = sum_m  Dirichlet(a + m) prod_i L_i^{m_i}/m_i!
are evaluated on dense coefficient arrays over (al1, al2, be1, be2, s), truncated at total theta degree N.
Usage: python3 ntaylor.py MODEL N "X Y" ...      (MODEL only names the engine pickles)
"""
import itertools, json, pickle, sys, time
from collections import defaultdict
from math import factorial
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import dpost as DP
import analyze as AN
import ccompare as CC
import gcompare as GC

TH = (*DP.al, *DP.be)
S = DP.s_


class Dense:
    """coefficient arrays over theta exponents (4 axes, each 0..N) and s exponent (axis 5, 0..NS)"""

    def __init__(self, N, NS):
        self.N, self.NS = N, NS
        g = np.indices((N + 1,) * 4).sum(axis=0)
        self.mask = (g <= N)[..., None]

    def zero(self):
        return np.zeros((self.N + 1,) * 4 + (self.NS + 1,), dtype=complex)

    def from_terms(self, terms):
        """terms: {(e1, e2, e3, e4, es): complex}"""
        A = self.zero()
        for e, c in terms.items():
            if sum(e[:4]) <= self.N and e[4] <= self.NS:
                A[e] += c
        return A

    def mul_sparse(self, A, terms):
        """A * (sparse polynomial), truncated"""
        out = self.zero()
        N, NS = self.N, self.NS
        for e, c in terms.items():
            sl_out = tuple(slice(k, None) for k in e)
            sl_in = tuple(slice(0, (N if i < 4 else NS) + 1 - k) for i, k in enumerate(e))
            if any(k > (N if i < 4 else NS) for i, k in enumerate(e)):
                continue
            out[sl_out] += c * A[sl_in]
        return out * self.mask


def sparse(expr, gens):
    """sympy polynomial -> {exponent tuple: complex}"""
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    P = sp.Poly(expr, *gens)
    return {m: complex(c) for m, c in P.terms()}


def simplex_taylor(D, Pterms, Lterms, n, cache=None):
    """Pterms: {(a (n-tuple), letter monomial key): {(th4, s): complex}};  Lterms: list of n sparse linear forms.
    Returns {letter key: dense array} of int_simplex P exp(sum x_i L_i), truncated at theta degree N."""
    N = D.N
    comps = []
    for k in range(N + 1):
        comps += list(DP.compositions(k, n))
    prod = {tuple([0] * n): D.from_terms({(0, 0, 0, 0, 0): 1.0})}
    for m in comps:
        if sum(m) == 0:
            continue
        j = next(i for i, v in enumerate(m) if v)
        prev = list(m); prev[j] -= 1
        prod[m] = D.mul_sparse(prod[tuple(prev)], Lterms[j]) / m[j]
    out = defaultdict(D.zero)
    by_a = defaultdict(dict)
    for (a, lk), q in Pterms.items():
        by_a[a][lk] = q
    for a, lq in by_a.items():
        G = D.zero()
        for m in comps:
            num = 1
            for ai, mi in zip(a, m):
                num *= factorial(ai + mi)
            G += (num / factorial(n - 1 + sum(a) + sum(m))) * prod[m]
        for lk, q in lq.items():
            out[lk] += D.mul_sparse(G, q)
    return out


def s_integrate(A):
    w = np.array([1.0 / (k + 1) for k in range(A.shape[-1])])
    return A @ w


LETTERS = (*CC.cc, *CC.FF, *CC.PB, *CC.PS)


def split_letters(expr, xs_):
    """expr polynomial in xs_, theta, s, letters -> {(a, letter monomial): {(th4, s): c}}"""
    gens = list(xs_) + list(TH) + [S] + list(LETTERS)
    out = defaultdict(dict)
    n = len(xs_)
    for m, c in sparse(expr, gens).items():
        a = m[:n]; th = m[n:n + 4]; es = m[n + 4]; lk = m[n + 5:]
        key = th + (es,)
        out[(a, lk)][key] = out[(a, lk)].get(key, 0) + c
    return out


def load_channel(model, X, Y, code):
    """the engine output of one channel: a single pickle, or one pickle per part (merged)"""
    stem = f"{model}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}"
    one = HERE / "out" / f"{stem}.pkl"
    if one.exists():
        return pickle.load(open(one, "rb"))
    files = sorted((HERE / "out").glob(f"{stem}_*.pkl"))
    if not files:
        raise FileNotFoundError(stem)
    data = None
    for fn in files:
        d = pickle.load(open(fn, "rb"))
        if data is None:
            data = dict(d, results={})
        assert d["mons"] == data["mons"]
        data["results"].update(d["results"])
    data["parts_found"] = sorted(data["results"])
    missing = {"E", "DS", "DB", "DB_mix", "E_mix", "DS_mix"} - set(data["results"])
    if missing:
        raise FileNotFoundError(f"{stem}: parts {sorted(missing)} not computed")
    return data


def dr_side(model, X, Y, chans, N, mom):
    D = Dense(N, N + 3)
    acc, one = defaultdict(lambda: defaultdict(int)), defaultdict(int)
    msub = dict(zip((*AN.bp, *AN.cp), mom))
    for code in chans:
        data = load_channel(model, X, Y, code)
        ext = data["externals"]
        pre = DP.prefactors(data, list(data["results"].keys()))
        for (ck, sig), P in pre.items():
            if P == 0:
                continue
            if ck[1] and any(set(p) & {"A", "B"} for p in ck[1]):
                one[str(ck)] += 1
                continue
            n = sig[0]
            e = GC._onshell(P, ext).subs(msub)
            Ls = [sparse(L.subs(msub), list(TH) + [S]) for L in DP.nodes(sig)]
            res = simplex_taylor(D, split_letters(e, DP.xs[:n]), Ls, n)
            nets = []
            for c0, facl in GC.from_engine_key(ck):
                c = GC.canon(facl)
                if c is None:
                    continue
                for bk, coef in GC.reduce(*c).items():
                    nets.append((bk, complex(c0 * coef)))
            for lk, A in res.items():
                A = s_integrate(A)
                for bk, cf in nets:
                    acc[bk][lk] = acc[bk][lk] + cf * A
    return acc, dict(one)


def hk_side(X, Y, chans, species, N, mom):
    D = Dense(N, 0)
    acc = defaultdict(lambda: defaultdict(int))
    msub = dict(zip((*AN.bp, *AN.cp), mom))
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
    ys = sp.symbols("y1:4")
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
                extra = sp.Integer(1)
                if lbX is not None:
                    extra *= sp.I / 2 * (ys[0] * U[lbX] + ys[2] * UV[lbX])
                if lbY is not None:
                    extra *= sp.I / 2 * (ys[0] * Vv[lbY] + ys[1] * UV[lbY])
                dens = sp.expand(coef * sp.Rational(-1, 2) * eps * lett * sign * pre_in * extra).subs(msub)
                nodes = [sp.I * sum(al[i] * q0[i] + be[i] * q1[i] for i in range(2)) for q0, q1 in
                         ((U, Vv), ((0, 0), UV), (UV, (0, 0)))]
                Ls = [sparse(sp.expand(L).subs(msub), list(TH) + [S]) for L in nodes]
                res = simplex_taylor(D, split_letters(dens, ys), Ls, 3)
                for bk, cf in GC.reduce(*c).items():
                    for lk, A in res.items():
                        acc[bk][lk] = acc[bk][lk] + complex(cf) * s_integrate(A)
    return acc


def compare(model, X, Y, chans, species, N, seeds=(1, 2)):
    out = {}
    one_all = {}
    for seed in seeds:
        rng = np.random.default_rng(seed)
        mom = [complex(*rng.normal(size=2)) for _ in range(4)]
        dr, one = dr_side(model, X, Y, chans, N, mom)
        # the heat kernel is counted once per output assignment: ghost outputs c are represented by the gaugino
        # channel L (lambdabar -> d c / 2); the DR side sums every channel, c and L (d c - 2 lambdabar is s_0-exact)
        hk_chans = sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans})
        hk = hk_side(X, Y, hk_chans, species, N, mom)
        one_all.update(one)
        for bk in set(dr) | set(hk):
            lks = set(dr.get(bk, {})) | set(hk.get(bk, {}))
            for lk in lks:
                a = dr.get(bk, {}).get(lk, 0)
                b = hk.get(bk, {}).get(lk, 0)
                a = np.asarray(a); b = np.asarray(b)
                diff = np.abs(a - b).max() if (a.size > 1 or b.size > 1) else abs(a - b)
                scale = max(np.abs(a).max() if a.size else 0, np.abs(b).max() if b.size else 0, 1e-300)
                key = f"{bk} letters={lk}"
                r = out.setdefault(key, dict(equal=True, DR=0.0, HK=0.0, maxdiff=0.0, npat=0))
                r["equal"] &= bool(diff <= 1e-9 * max(scale, 1.0))
                r["DR"] = max(r["DR"], float(np.abs(a).max()) if a.size else 0.0)
                r["HK"] = max(r["HK"], float(np.abs(b).max()) if b.size else 0.0)
                r["maxdiff"] = max(r["maxdiff"], float(diff))
                arr = a if a.size > 1 else b
                if np.ndim(arr) == 4:
                    r["npat"] = max(r["npat"], int((np.abs(arr) > 1e-12).sum()))
    return out, one_all


def fams(m):
    return {f"{a} {b}": (a, b, c) for a, b, c in [
        ("f", f"phib:{m}", [f"Sb{m}.L"]), (f"phib:{m}", "f", [f"Sb{m}.L"]), ("f", f"Psi:{m}", [f"L{m}.L", f"Sb{m}.Sb{m}"]),
        (f"Psi:{m}", "f", [f"L{m}.L", f"Sb{m}.Sb{m}"]), (f"phib:{m}", f"Psi:{m}", ["L.L"]), (f"Psi:{m}", f"phib:{m}", ["L.L"]),
        ("f", "f", ["L.V", f"Sb{m}.L{m}"]), (f"Psi:{m}", f"Psi:{m}", [f"Sb{m}.L"]),
        (f"phib:{m}", f"phib:{m}", ["L.L", f"Sb{m}.L"]),
        ("c", f"phib:{m}", [f"Sb{m}.L"]), (f"phib:{m}", "c", [f"Sb{m}.L"]),
        ("c", f"Psi:{m}", [f"L{m}.L", f"Sb{m}.Sb{m}"]), (f"Psi:{m}", "c", [f"L{m}.L", f"Sb{m}.Sb{m}"]),
        ("c", "f", ["L.L"]), ("f", "c", ["L.L"]), ("c", "c", ["L.L"]),
        ("lb0", f"phib:{m}", [f"Sb{m}.L"]), (f"phib:{m}", "lb0", [f"Sb{m}.L"]),
        ("lb0", f"Psi:{m}", [f"L{m}.L", f"Sb{m}.Sb{m}"]), (f"Psi:{m}", "lb0", [f"L{m}.L", f"Sb{m}.Sb{m}"]),
        ("f", "lb0", ["L.L"]), ("lb0", "f", ["L.L"]), ("lb0", "c", ["L.L"]), ("c", "lb0", ["L.L"]),
        ("lb0", "lb0", ["L.L"]), ("lb0", "lb1", ["L.L"])]}


def with_ghost_channels(chans):
    out = []
    for c in chans:
        legs = c.split(".")
        opts = [["L", "c"] if f == "L" else [f] for f in legs]
        out += [".".join(x) for x in __import__("itertools").product(*opts)]
    return out

if __name__ == "__main__":
    model, N = sys.argv[1], int(sys.argv[2])
    SP = "P" if model == "gen" else "P1"
    FAMS = fams(SP)
    names = sys.argv[3:] or list(FAMS)
    p = HERE / f"ntaylor_{model}_N{N}.json"
    old = json.load(open(p)) if p.exists() else {}
    for name in names:
        X, Y, chans = FAMS[name]
        chans = with_ghost_channels(chans)
        t0 = time.time()
        try:
            chans = [c for c in chans if list((HERE / "out").glob(f"{model}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{c}*.pkl"))]
            if not chans:
                raise FileNotFoundError(name)
            res, one = compare(model, X, Y, chans, [SP], N)
        except FileNotFoundError:
            print(name, "not yet computed", flush=True); continue
        allok = all(v["equal"] for v in res.values())
        old[name] = dict(N=N, all_equal=allok, networks=res, one_site_keys=len(one))
        print(f"{X:9s} {Y:9s} general (g, R), every pattern of order <= {N}: all networks equal: {allok}"
              f"  ({len(res)} network x letter entries, {time.time() - t0:.0f}s)", flush=True)
        for k, v in res.items():
            print("     ", "EQUAL " if v["equal"] else "DIFFER", "DR %.3g HK %.3g diff %.2g" % (v["DR"], v["HK"], v["maxdiff"]),
                  k[:150], flush=True)
        json.dump(old, open(p, "w"), indent=1)
