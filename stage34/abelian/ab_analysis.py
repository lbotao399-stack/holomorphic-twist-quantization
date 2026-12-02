#!/usr/bin/env python3
"""Stage 34 / abelian: assemble the reductive models from the per-internal-line kernels of ab_kernels.py and test them.

Models (sums over the colour K and multiplet of the internal line k2, see ab_kernels.py):
  full2  gl(2), all K;                   u1    gl(2) Cartan: U(1) x U(1)_trace, matter charges +-1 and two singlets;
  full3  gl(3), all K;                   su2u1 gl(2)+gl(1) in gl(3): SU(2) x U(1) x U(1)_trace;
                                         u1sq  gl(3) Cartan: U(1)^2 x U(1)_trace (kinetic mixing in the basis h1, h2).
A model is valid on a configuration when its input gauge letters (c, b) have allowed colours; outputs are kept on the
channels whose gauge letters have allowed colours.

Checks, per model, configuration, letter pair:
  (A) class(G0) = class(GS) (the class is gauge independent), no log(3/2) in the class, no 1/eps in the raw output,
      bubbles (quartic and 2->1) zero;
  (B) colour locality: every per-(K, block) contribution equals sum_s kappa_s s(K) with the vertex colour tensors
      s in {ff, fd, df, dd}, f(A,B,C) = tr(A[B,C]), d(A,B,C) = tr(A{B,C}), evaluated on (X~, K, Z) and (K~, Y~, W),
      one constant kappa_s per (pair, output channel, block), common to gl(2) and gl(3) and to all configurations;
      hence each model total is sum_s kappa_s sum_{K allowed} s(K): the general kernel with the reductive colour
      tensors (C restricted to the subalgebra, t to its action on gl(N));
  (C) the vector-block contributions of the abelian models vanish identically (C^a_{bc} = 0 on the Cartan).
Writes out/analysis.json.
"""
from pathlib import Path
import itertools, json, re
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
bp = sp.symbols("bp1 bp2")
cp = sp.symbols("cp1 cp2")
g, y, yb = sp.symbols("g y ybar")
LOC = {"I": sp.I, "sqrt": sp.sqrt, "g": g, "y": y, "ybar": yb, "bp1": bp[0], "bp2": bp[1], "cp1": cp[0], "cp2": cp[1]}
EPSBC = bp[0] * cp[1] - bp[1] * cp[0]
GAUGE_LETTERS = {"c", "b"}
LETTERS = ["c", "b", "g", "be"]

MODELS = {
    "full2": (2, lambda K: True),
    "u1": (2, lambda K: K[0] == K[1]),
    "full3": (3, lambda K: True),
    "su2u1": (3, lambda K: (K[0] < 2 and K[1] < 2) or K == (2, 2)),
    "u1sq": (3, lambda K: K[0] == K[1]),
}


def S(x):
    return sp.sympify(x, locals=LOC)


def load_all():
    runs = {}
    for p in sorted(OUT.glob("kern_*.json")):
        r = json.load(open(p))
        runs[(r["pair"][0], r["pair"][1], r["config"])] = r
    return runs


def model_total(r, model, gauge, part="class_rational"):
    N, allowed = MODELS[model]
    if r["N"] != N:
        return None
    col = r["colours"]
    for letter, c in ((r["pair"][0], col["X"]), (r["pair"][1], col["Y"])):
        if letter in GAUGE_LETTERS and not allowed(tuple(c)):
            return None
    tot = {}
    for v in r["per_internal_line"].values():
        if v["gauge"] != gauge:
            continue
        if v["block"] == "v" and not allowed(tuple(v["K"])):
            continue
        for ch, val in v[part].items():
            e1, e2 = ch.split()
            if (e1 in GAUGE_LETTERS and not allowed(tuple(col["p1"]))) or \
               (e2 in GAUGE_LETTERS and not allowed(tuple(col["p2"]))):
                continue
            tot[ch] = sp.expand(tot.get(ch, 0) + S(val))
    return {k: v for k, v in tot.items() if v != 0}


def raw_div_total(r, model, gauge):
    """sum of the raw 1/eps polynomials over the allowed internal lines (all external channels)"""
    N, allowed = MODELS[model]
    tot = {}
    for v in r["per_internal_line"].values():
        if v["gauge"] != gauge or (v["block"] == "v" and not allowed(tuple(v["K"]))):
            continue
        for e in v["raw_1/eps"]:
            k = tuple(e["fields"])
            tot[k] = sp.expand(tot.get(k, 0) + S(e["coefficient"]))
    return {k: v for k, v in tot.items() if v != 0}


# ------------------------------------------------------------------------------------------------- colour tensors
def Emat(i, j, N):
    m = sp.zeros(N)
    m[i, j] = 1
    return m


def tensors(cfg, K, N):
    Xt, Yt = Emat(*cfg["X"][::-1], N), Emat(*cfg["Y"][::-1], N)
    Z, W = Emat(*cfg["p1"], N), Emat(*cfg["p2"], N)
    Km, Kt = Emat(K[0], K[1], N), Emat(K[1], K[0], N)
    f = lambda A, B, C: (A * (B * C - C * B)).trace()
    d = lambda A, B, C: (A * (B * C + C * B)).trace()
    f1, d1 = f(Xt, Km, Z), d(Xt, Km, Z)
    f2, d2 = f(Kt, Yt, W), d(Kt, Yt, W)
    return {"ff": f1 * f2, "fd": f1 * d2, "df": d1 * f2, "dd": d1 * d2}


def coeff_vector(expr):
    """expr polynomial in bp, cp, g, y, ybar (complex rational coefficients incl sqrt2) -> dict monomial -> coefficient"""
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    P = sp.Poly(expr, *bp, *cp, g, y, yb)
    return {m: c for m, c in P.terms()}


def fit_locality(runs):
    """for each (pair, channel, block, gauge): solve contribution = sum kappa_s s(K) over all runs and K"""
    data = {}
    for (X, Y, cfgname), r in runs.items():
        N = r["N"]
        cfg = {k: tuple(v) for k, v in r["colours"].items()}
        allK = list(itertools.product(range(N), repeat=2))
        for blk in ("v", "c"):
            for gauge in r["gauges"]:
                contrib = {}
                for K in allK:
                    key = f"{K[0]}{K[1]}{blk}{gauge}"
                    v = r["per_internal_line"].get(key)
                    contrib[K] = {ch: S(val) for ch, val in v["class_rational"].items()} if v else {}
                chans = set().union(*[set(c) for c in contrib.values()]) if contrib else set()
                for K in allK:
                    T = tensors(cfg, K, N)
                    for ch in chans | {"__any__"}:
                        if ch == "__any__":
                            continue
                        data.setdefault((X, Y, ch, blk, gauge), []).append((T, contrib[K].get(ch, 0)))
    fits = {}
    for key, rows in data.items():
        names = ["ff", "fd", "df", "dd"]
        ks = sp.symbols("k_ff k_fd k_df k_dd")
        # all monomials appearing
        mons = set()
        for T, val in rows:
            mons |= set(coeff_vector(val))
        sol_all, ok, uniq_all = {}, True, True
        for mon in mons:
            eqs = []
            for T, val in rows:
                cv = coeff_vector(val).get(mon, 0)
                eqs.append(sp.expand(sum(k * T[n] for k, n in zip(ks, names)) - cv))
            sol = sp.solve(eqs, ks, dict=True)
            if not sol:
                ok = False
                break
            s0 = sol[0]
            free = {k: 0 for k in ks}
            vals = {n: sp.nsimplify(sp.sympify(s0.get(k, k)).subs(free)) for k, n in zip(ks, names)}
            unique = all(k in s0 and not (sp.sympify(s0[k]).free_symbols & set(ks)) for k in ks)
            uniq_all = uniq_all and unique
            sol_all[mon] = vals
        if not mons:
            continue
        # reassemble kappa_s as polynomials
        kap = {n: sp.expand(sum(sol_all[m][n] * sp.Mul(*[v ** e for v, e in zip((*bp, *cp, g, y, yb), m)])
                                for m in sol_all)) if ok else None for n in names}
        fits[key] = {"local (one kappa per structure fits all K and configurations)": ok,
                     "equations": len(rows), "kappa unique (structures independent on the data)": uniq_all,
                     "kappa": {n: str(sp.factor(v)) for n, v in kap.items() if ok and v != 0}}
    return fits


def main():
    runs = load_all()
    rep = {"runs": len(runs)}
    # (A) per-model checks
    A = {}
    for model in MODELS:
        rows = {}
        for (X, Y, cfgname), r in sorted(runs.items()):
            t0 = model_total(r, model, "G0")
            if t0 is None:
                continue
            tS = model_total(r, model, "GS")
            l0 = model_total(r, model, "G0", "class_log(3/2)")
            dv = raw_div_total(r, model, "G0")
            dvS = raw_div_total(r, model, "GS")
            bub = any(b["finite"] or b["1/eps"] for b in r["bubbles"].values())
            same = (all(sp.expand(t0.get(k, 0) - tS.get(k, 0)) == 0 for k in set(t0) | set(tS))
                    if "GS" in r["gauges"] else "G0 only")
            sign = -1 if r["odd_source_eta"] else 1
            rows[f"{X} {Y} {cfgname}"] = {
                "s_1 class G0 (units 1/16pi^2, engine letters)": {k: str(sp.factor(sign * v)) for k, v in t0.items()},
                "class G0 == GS": same, "no log(3/2) in class": not l0, "no raw 1/eps (G0, GS)": (not dv) and (not dvS),
                "bubbles zero": not bub}
        A[model] = rows
        A[model + " all checks pass"] = all(v["class G0 == GS"] in (True, "G0 only") and v["no log(3/2) in class"] and
                                            v["no raw 1/eps (G0, GS)"] and v["bubbles zero"] for v in rows.values())
    rep["(A) model totals and checks"] = A
    # W decoupling: no class of any model contains the chiral coupling y
    ycl = [k for m in MODELS for k, v in A[m].items() if isinstance(v, dict)
           for val in v["s_1 class G0 (units 1/16pi^2, engine letters)"].values() if y in S(val).free_symbols]
    rep["(A') chiral superpotential W decouples: no y in any class"] = not ycl
    # (C) vector-block contributions in the abelian models
    C = {}
    for model in ("u1", "u1sq"):
        N, allowed = MODELS[model]
        nz = []
        for (X, Y, cfgname), r in runs.items():
            if r["N"] != N:
                continue
            col = r["colours"]
            if any(l in GAUGE_LETTERS and not allowed(tuple(c)) for l, c in ((X, col["X"]), (Y, col["Y"]))):
                continue
            for k, v in r["per_internal_line"].items():
                if v["block"] == "v" and allowed(tuple(v["K"])):
                    chans = {ch: val for ch, val in v["class_rational"].items()
                             if not any(e in GAUGE_LETTERS and not allowed(tuple(col[p]))
                                        for e, p in zip(ch.split(), ("p1", "p2")))}
                    if chans:
                        nz.append([X, Y, cfgname, k, chans])
        C[model] = {"nonzero vector-line contributions on allowed channels": nz}
    rep["(C) abelian vector lines"] = C
    # (B) colour locality
    fits = fit_locality(runs)
    rep["(B) colour locality fits"] = {" ".join(k): v for k, v in sorted(fits.items())}
    rep["(B) all local"] = all(v["local (one kappa per structure fits all K and configurations)"] for v in fits.values())
    (OUT / "analysis.json").write_text(json.dumps(rep, indent=1, default=str) + "\n")
    print("runs", len(runs), "| (A)", {m: A[m + " all checks pass"] for m in MODELS}, "| (B) all local:", rep["(B) all local"])
    print("(C)", {m: len(v["nonzero vector-line contributions on allowed channels"]) for m, v in C.items()})


if __name__ == "__main__":
    main()
