#!/usr/bin/env python3
"""Stage 34 / complex_rep: compare the engine's open-index classes (cr_kernels.py) with the article's printed kernel
eq:all-16-general (article_rewrite/ch03_dr.tex, Table tab:all-16-pairs of ch06), entry by entry.

Prediction.  For the single attachment X_eng^{cX}(x') Y_eng^{cY}(x''), translate the engine letters into the article
letters (art.py / tree_dict.py: c_eng = -c, phibar_eng^K = kappa^{KI} phibar_I, Psi = psihat, b = fhat/GAMMA with
GAMMA = -2i, lambdabar_adot = -1/2 d_{+adot} c), apply
    s_1[X(x')Y(x'')] = (1/32 pi^2) int_{R_1} dr1 dr2  entry(X, Y),   x1 = x' + r1(x''-x'),  x2 = x' + (r1+r2)(x''-x'),
with Wbar^{IJK} = -ybar (tr(E^I E^J E^K) + tr(E^I E^K E^J)) (tree_dict.py), the output of X's side at x1 -> p1 (momentum
b), of Y's side at x2 -> p2 (momentum c); d_{+adot} A d_+^{adot} B := d_1 A d_2 B - d_2 A d_1 B (Stage 33 convention),
d_{+a} -> i bp_a on p1, i cp_a on p2; input derivatives d'_{+a} -> (1-r1) i bp_a + (1-r1-r2) i cp_a,
d''_{+a} -> r1 i bp_a + (r1+r2) i cp_a.  Units 1/(16 pi^2): the overall factor is (1/2) int_{R_1}.
Engine side: class (pi on both legs), holomorphic momenta, letters c, b (rep lambda_-^dd), g, be (rep psi_+ = Psi/3);
odd O: s_1(O) = -(eta coefficient).
Usage: python3 compare.py [kernel json files]   (default: all out/kern_*.json) -> out/compare_*.json + summary
"""
import glob, itertools, json, re, sys
from pathlib import Path
import sympy as sp

import cr_engine as CE
import art as AR

E = CE.E
sys.path.insert(0, str(CE.ROOT / "stage24"))
from q1_analyze import SUB, bp, cp  # noqa: E402

g, y, yb = E.GSYM, E.YSYM, E.YBSYM
r1, r2 = sp.symbols("r1 r2")
GAMMA = -2 * sp.I
WNORM = -1
I_, SQ2 = sp.I, sp.sqrt(2)
LOC = {"I": sp.I, "sqrt": sp.sqrt, "log3_2": sp.Symbol("log3_2"), "log2": sp.Symbol("log2")}
for s_ in E.BASE:
    LOC[str(s_)] = s_
PAT = re.compile(r"(.+)\((-?\w+)\)")
REP = {"c": ("c", 1), "lambda_-^ddagger": ("b", 1), "bar_phi": ("g", 1), "psi_+": ("be", sp.Rational(1, 3))}
PARITY = {"c": 1, "b": 0, "g": 0, "be": 1}


def Wbar(T, Iu, J, K):
    EI, EJ, EK = [{CE.rev(a): -1} for a in (Iu, J, K)]
    v = T.tr(T.mul(T.mul(EI, EJ), EK)) + T.tr(T.mul(T.mul(EI, EK), EJ))
    return WNORM * yb * v


def formula(T, X, Y):
    """eq:all-16-general: X = (name, idx), Y = (name, idx); names c (upper), phibar (lower), psihat (upper),
    fhat (lower).  Returns [(coef, (name1, idx1), (name2, idx2))]: coef * d_{+a} L1|x1 d_+^a L2|x2, overall 1/32pi^2."""
    GA, MI = T.GA, T.MI
    t, C, W = T.t, T.C, (lambda a, b, c: Wbar(T, a, b, c))
    (nx, ix), (ny, iy) = X, Y
    out = []

    def add(c, L1, L2):
        c = sp.expand(c)
        if c != 0:
            out.append((c, L1, L2))
    if (nx, ny) == ("phibar", "psihat"):
        for Cc, Ee, K in itertools.product(GA, GA, MI):
            add(I_ * SQ2 * g**2 * t(Cc, K, ix) * t(Ee, iy, K), ("c", Cc), ("c", Ee))
    elif (nx, ny) == ("psihat", "phibar"):
        for Cc, Ee, K in itertools.product(GA, GA, MI):
            add(I_ * SQ2 * g**2 * t(Cc, ix, K) * t(Ee, K, iy), ("c", Cc), ("c", Ee))
    elif (nx, ny) == ("c", "fhat"):
        for F, Cc, Ee in itertools.product(GA, GA, GA):
            add(-4 * g**2 * C(ix, F, Cc) * C(F, iy, Ee), ("c", Cc), ("c", Ee))
    elif (nx, ny) == ("fhat", "c"):
        for F, Cc, Ee in itertools.product(GA, GA, GA):
            add(-4 * g**2 * C(F, ix, Cc) * C(iy, F, Ee), ("c", Cc), ("c", Ee))
    elif (nx, ny) == ("phibar", "fhat"):
        for Ee, L, K in itertools.product(GA, MI, MI):
            add(-4 * g**2 * t(Ee, L, ix) * t(iy, K, L), ("c", Ee), ("phibar", K))
        for F, K, Ee in itertools.product(GA, MI, GA):
            add(4 * I_ * g**2 * t(F, K, ix) * C(F, iy, Ee), ("phibar", K), ("c", Ee))
    elif (nx, ny) == ("fhat", "phibar"):
        for F, Ee, K in itertools.product(GA, GA, MI):
            add(-4 * I_ * g**2 * C(F, ix, Ee) * t(F, K, iy), ("c", Ee), ("phibar", K))
        for K, L, Ee in itertools.product(MI, MI, GA):
            add(4 * g**2 * t(ix, K, L) * t(Ee, L, iy), ("phibar", K), ("c", Ee))
    elif (nx, ny) == ("psihat", "fhat"):
        for Ee, L, K in itertools.product(GA, MI, MI):
            add(-4 * g**2 * t(Ee, ix, L) * t(iy, L, K), ("c", Ee), ("psihat", K))
        for F, K, Ee in itertools.product(GA, MI, GA):
            add(4 * I_ * g**2 * t(F, ix, K) * C(F, iy, Ee), ("psihat", K), ("c", Ee))
        for K, M, L in itertools.product(MI, MI, MI):
            add(-4 * SQ2 * g * W(ix, K, M) * t(iy, L, M), ("phibar", K), ("phibar", L))
    elif (nx, ny) == ("fhat", "psihat"):
        for F, Ee, K in itertools.product(GA, GA, MI):
            add(4 * I_ * g**2 * C(F, ix, Ee) * t(F, iy, K), ("c", Ee), ("psihat", K))
        for L, K, Ee in itertools.product(MI, MI, GA):
            add(-4 * g**2 * t(ix, L, K) * t(Ee, iy, L), ("psihat", K), ("c", Ee))
        for K, M, L in itertools.product(MI, MI, MI):
            add(4 * SQ2 * g * t(ix, K, M) * W(M, iy, L), ("phibar", K), ("phibar", L))
    elif (nx, ny) == ("psihat", "psihat"):
        for Ee, M, K in itertools.product(GA, MI, MI):
            add(2 * I_ * g * t(Ee, ix, M) * W(M, iy, K), ("c", Ee), ("phibar", K))
        for K, M, Ee in itertools.product(MI, MI, GA):
            add(2 * I_ * g * W(ix, K, M) * t(Ee, iy, M), ("phibar", K), ("c", Ee))
    elif (nx, ny) == ("fhat", "fhat"):
        for Ee, F, G in itertools.product(GA, GA, GA):
            add(4 * g**2 * C(Ee, ix, F) * C(F, iy, G), ("fhat", Ee), ("c", G))
        for F, Ee, G in itertools.product(GA, GA, GA):
            add(-4 * g**2 * C(F, ix, Ee) * C(G, iy, F), ("c", Ee), ("fhat", G))
        for M, K, L in itertools.product(MI, MI, MI):
            add(-8 * SQ2 * I_ * g**2 * t(ix, M, K) * t(iy, L, M), ("psihat", K), ("phibar", L))
            add(8 * SQ2 * I_ * g**2 * t(ix, K, M) * t(iy, M, L), ("phibar", K), ("psihat", L))
    # all other pairs vanish: (c,c), (c,phibar), (phibar,c), (c,psihat), (psihat,c), (phibar,phibar)
    return out


def eng_in_art(X, cX):
    """engine input letter -> [(article name, idx, factor, extra derivative index or None)]"""
    if X == "c":
        return [("c", cX, -1, None)]
    if X == "g":
        return [("phibar", CE.rev(cX), -1, None)]
    if X == "be":
        return [("psihat", cX, 1, None)]
    if X == "b":
        return [("fhat", CE.rev(cX), -1 / GAMMA, None)]
    if X in ("lb1", "lb2"):
        return [("c", cX, -sp.Rational(1, 2), int(X[-1]))]
    raise KeyError(X)


def art_out_in_eng(name, idx):
    """article output letter -> (engine letter, colour, factor)"""
    if name == "c":
        return ("c", idx, -1)
    if name == "phibar":
        return ("g", CE.rev(idx), -1)
    if name == "psihat":
        return ("be", idx, 1)
    if name == "fhat":
        return ("b", CE.rev(idx), -GAMMA)
    raise KeyError(name)


def hol(v, which):
    return {1: bp, 2: cp}[which]


def deriv_factor(dots_x, dots_y):
    """input derivatives -> polynomial in r1, r2, bp, cp (generating weights on the segment)"""
    f = sp.Integer(1)
    for a in dots_x:
        a = int(a) - 1
        f *= (1 - r1) * I_ * bp[a] + (1 - r1 - r2) * I_ * cp[a]
    for a in dots_y:
        a = int(a) - 1
        f *= r1 * I_ * bp[a] + (r1 + r2) * I_ * cp[a]
    return f


def simplex(expr):
    return sp.expand(sp.integrate(sp.integrate(sp.expand(expr), (r2, 0, 1 - r1)), (r1, 0, 1)))


def predict(T, X, dX, Y, dY, cX, cY):
    """{(L1, c1, L2, c2): coefficient (units 1/16pi^2, holomorphic momenta)}"""
    out = {}
    K = (I_ * bp[0]) * (I_ * cp[1]) - (I_ * bp[1]) * (I_ * cp[0])      # d_a L1 d^a L2 at (p1, p2)
    for (nx, ix, fx, ex), (ny, iy, fy, ey) in itertools.product(eng_in_art(X, cX), eng_in_art(Y, cY)):
        dx = dX + (str(ex) if ex else "")
        dy = dY + (str(ey) if ey else "")
        weight = simplex(deriv_factor(dx, dy))           # int_{R_1} of the derivative weights
        if weight == 0:
            continue
        for coef, (n1, i1), (n2, i2) in formula(T, (nx, ix), (ny, iy)):
            L1, c1, f1 = art_out_in_eng(n1, i1)
            L2, c2, f2 = art_out_in_eng(n2, i2)
            key = (L1, c1, L2, c2)
            # (1/32 pi^2) int = (1/2)(1/16 pi^2) int
            out[key] = out.get(key, 0) + sp.Rational(1, 2) * fx * fy * f1 * f2 * coef * weight * K
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def parse_class(entries, odd):
    out, other = {}, []
    for e in entries:
        fl = [f for f in e["fields"] if f != "eta"]
        coef = sp.expand(sp.sympify(e["coefficient"], locals=LOC).subs(SUB, simultaneous=True))
        if coef == 0:
            continue
        names = [PAT.fullmatch(f).group(1) for f in fl]
        if any(n not in REP for n in names) or len(fl) != 2:
            other.append((e["fields"], str(coef)))
            continue
        (L1, n1), (L2, n2) = REP[names[0]], REP[names[1]]
        if odd:
            coef = -coef
        out[(L1, L2)] = sp.expand(out.get((L1, L2), 0) + coef * n1 * n2)
    return {k: v for k, v in out.items() if v != 0}, other


def su_project(dct, NG):
    """project gauge outputs (letters c, b) on diagonal colours onto su(NG): c_ii -> sum_j (delta_ij - 1/NG) c_jj"""
    out = {}
    for (L1, c1, L2, c2), v in dct.items():
        terms1 = [(c1, 1)]
        if L1 in ("c", "b") and c1[0] == c1[1]:
            terms1 = [((j, j), (1 if (j, j) == c1 else 0) - sp.Rational(1, NG)) for j in range(NG)]
        terms2 = [(c2, 1)]
        if L2 in ("c", "b") and c2[0] == c2[1]:
            terms2 = [((j, j), (1 if (j, j) == c2 else 0) - sp.Rational(1, NG)) for j in range(NG)]
        for (a1, w1), (a2, w2) in itertools.product(terms1, terms2):
            k = (L1, a1, L2, a2)
            out[k] = sp.expand(out.get(k, 0) + w1 * w2 * v)
    return {k: v for k, v in out.items() if v != 0}


def analyse(path):
    d = json.load(open(path))
    SU = "su_" in Path(path).name
    X, dX, Y, dY = d["pair"]
    NG, NT = d["NG"], d["NT"]
    CE.configure(NG, NT)
    T = AR.Tensors(NG, NT)
    rows = {}
    summary = {"configs": 0, "agree G0": 0, "agree GS": 0, "class(G0) == class(GS)": 0, "class log(3/2) free": 0,
               "no 1/eps": 0, "quartic bubbles zero": 0, "non-zero-form class outputs": 0,
               "W (y) in class": 0, "y in raw (chain level)": 0, "2->1 cut outputs": 0, "nonzero predictions": 0}
    for key, conf in d["configs"].items():
        cX, cY = [tuple(int(ch) for ch in part) for part in key.split("|")]
        odd = conf["odd_source_eta"]
        pred = predict(T, X, dX, Y, dY, cX, cY)
        eng = {"G0": {}, "GS": {}}
        others = {"G0": [], "GS": []}
        logs_free, nodiv, qzero, yraw, yclass, b1 = True, True, True, False, False, []
        for oc, rec in conf["outputs"].items():
            if oc.startswith("B1"):
                fin = [e for k in ("G0", "GS") for e in rec.get(f"B1 cut finite {k}", [])]
                if fin or rec.get("B1 cut 1/eps G0") or rec.get("B1 cut 1/eps GS"):
                    b1.append({oc: {k: v for k, v in rec.items() if "cut" in k}})
                continue
            c1, c2 = [tuple(int(ch) for ch in part) for part in oc.split("|")]
            for k in ("G0", "GS"):
                cl, ot = parse_class(rec.get(f"T class rational {k}", []), odd)
                for (L1, L2), v in cl.items():
                    eng[k][(L1, c1, L2, c2)] = sp.expand(eng[k].get((L1, c1, L2, c2), 0) + v)
                others[k] += ot
                if rec.get(f"T class log(3/2) {k}"):
                    logs_free = False
                if rec.get(f"T raw 1/eps {k}") or rec.get(f"Q cut 1/eps {k}"):
                    nodiv = False
                if rec.get(f"Q cut finite {k}"):
                    qzero = False
                for part in ("T raw rational", "T raw log(3/2)"):
                    for e in rec.get(f"{part} {k}", []):
                        if y in sp.sympify(e["coefficient"], locals=LOC).free_symbols:
                            yraw = True
        if SU:
            assert CE.LETTER_KIND[X] == "matter" and CE.LETTER_KIND[Y] == "matter"
            pred = su_project(pred, NG)
            eng = {k: su_project(v, NG) for k, v in eng.items()}
        for k in ("G0", "GS"):
            eng[k] = {kk: v for kk, v in eng[k].items() if v != 0}
            if any(y in v.free_symbols for v in eng[k].values()):
                yclass = True
        diff = {k: {kk: sp.expand(eng[k].get(kk, 0) - pred.get(kk, 0)) for kk in set(eng[k]) | set(pred)} for k in eng}
        diff = {k: {kk: v for kk, v in dd.items() if v != 0} for k, dd in diff.items()}
        same = not {kk for kk in set(eng["G0"]) | set(eng["GS"]) if sp.expand(eng["G0"].get(kk, 0) - eng["GS"].get(kk, 0)) != 0}
        rows[key] = {"prediction": {str(kk): str(v) for kk, v in pred.items()},
                     "engine class G0": {str(kk): str(v) for kk, v in eng["G0"].items()},
                     "difference G0": {str(kk): str(v) for kk, v in diff["G0"].items()},
                     "difference GS": {str(kk): str(v) for kk, v in diff["GS"].items()},
                     "non-zero-form class outputs": others, "2->1 cut outputs": b1}
        summary["configs"] += 1
        summary["agree G0"] += not diff["G0"]
        summary["agree GS"] += not diff["GS"]
        summary["class(G0) == class(GS)"] += same
        summary["class log(3/2) free"] += logs_free
        summary["no 1/eps"] += nodiv
        summary["quartic bubbles zero"] += qzero
        summary["non-zero-form class outputs"] += bool(others["G0"] or others["GS"])
        summary["W (y) in class"] += yclass
        summary["y in raw (chain level)"] += yraw
        summary["2->1 cut outputs"] += bool(b1)
        summary["nonzero predictions"] += bool(pred)
    res = {"pair": d["pair"], "NG": NG, "NT": NT, "summary": summary, "rows": rows}
    name = Path(path).name.replace("kern_", "compare_")
    CE.dump(CE.OUT / name, res)
    return res


if __name__ == "__main__":
    files = sys.argv[1:] or sorted(glob.glob(str(CE.OUT / "kern_*.json")))
    for f in files:
        r = analyse(f)
        print(Path(f).name, json.dumps(r["summary"]), flush=True)
