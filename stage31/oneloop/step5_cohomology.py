#!/usr/bin/env python3
"""Stage 31, Step 5 at one loop: d_1 = [s_1] on the two-letter sector of BPS_1 = H(s_0), and the first page E_2.

Data: the letter-preserving (2 -> 2) class of s_1 on tr(D^a X D^b Y) for all ordered letter pairs X, Y in
{c, f(=b), phibar(=g), Psi(=be)} and holomorphic derivative patterns of total order <= 2, standard gauge G_0,
from stage24/out/q1_*.json (Stage 24 engine; recomputed and confirmed at order 0 in out/op_*_matter.json).
Everything is written in the holomorphic class representation: an operator is its polynomial in
E(p1) E'(p2) bp^i cp^j (bp_a = p1_{+a}, cp_a = p2_{+a}; D_{+a} -> i p_{+a}); E_1 two-letter space V_n = span of the
tree classes of words with n derivatives in which every c carries at least one derivative (Dc = 2 lambdabar mod
s_0); d_1: V_n -> V_{n+2}.  Overall sign: s_1 = -(engine) (README, sign note); kernels and images do not depend on it.

Computed: ker d_1 on V_0 and V_1 (no incoming d_1), and E_2 on V_2 = ker(d_1|V_2) / d_1(V_0), for the adjoint
benchmark with y, ybar formal and for pure SYM (letters c, f only, pure-gauge loops: the phibar Psi outputs of f f
removed), plus the three-letter words built from the two-site density (planar sum over adjacent pairs).
"""
import itertools, json, sys
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
sys.path.insert(0, str(ROOT / "stage23"))
import q1_analyze as QA                                           # noqa: E402

bp, cp = QA.bp, QA.cp
g, y, yb = sp.symbols("g y ybar")
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}          # f = lambda_-^dd + ... is even
LETTERS = ["c", "b", "g", "be"]
PATS = ["", "1", "2", "11", "12", "22"]


def dmono(var, pat):
    out = sp.Integer(1)
    for a in pat:
        out *= sp.I * var[int(a) - 1]
    return out


def tree_class(X, dX, Y, dY):
    """class polynomial of tr(D^dX X D^dY Y) (both attachments, as q1_pairs.operator_pair) -> {(E,E'): poly}"""
    out = {}
    out[(X, Y)] = sp.expand(out.get((X, Y), 0) + dmono(bp, dX) * dmono(cp, dY))
    sign = -1 if (PAR[X] and PAR[Y]) else 1
    out[(Y, X)] = sp.expand(out.get((Y, X), 0) + sign * dmono(cp, dX) * dmono(bp, dY))
    return {k: v for k, v in out.items() if v != 0}


def load_s1(X, dX, Y, dY):
    p = ROOT / "stage24" / "out" / f"q1_{X}{dX}_{Y}{dY}.json"
    if not p.exists():
        return None
    r = json.load(open(p))
    cls, _ = QA.hol_class(r["gauges"]["G0"]["class"]["rational"])
    odd = r["odd_source_eta"]
    # s_1 = -engine for the even product; for odd O, s_1(O) = +(eta coefficient of the engine)
    fac = 1 if odd else -1
    return {k: sp.expand(fac * v) for k, v in cls.items() if v != 0}


def admissible(X, dX, Y, dY):
    return not ((X == "c" and dX == "") or (Y == "c" and dY == ""))


NUM = {g: 1, yb: sp.Rational(3, 7), y: sp.Rational(5, 11)}      # generic values for ranks and kernels


def basis_vector(cls, keys, num=False):
    vec = []
    for (E, Ep) in keys["pairs"]:
        P = sp.Poly(cls.get((E, Ep), 0), *bp, *cp)
        d = dict(P.terms()) if cls.get((E, Ep), 0) != 0 else {}
        for mon in keys["monos"]:
            v = sp.expand(d.get(mon, 0))
            vec.append(sp.expand(v.subs(NUM)) if num else v)
    return vec


def monos_of_degree(n):
    out = []
    for e in itertools.product(range(n + 1), repeat=4):
        if sum(e) == n:
            out.append(e)
    return out


def words(n, letters):
    ws = []
    for X, Y in itertools.product(letters, repeat=2):
        for dX in PATS:
            for dY in PATS:
                if len(dX) + len(dY) != n:
                    continue
                if not admissible(X, dX, Y, dY):
                    continue
                ws.append((X, dX, Y, dY))
    return ws


def space(n, letters):
    """independent tree classes of degree n (cyclicity and derivative symmetry removed) -> list of (word, class)"""
    keys = {"pairs": [(a, b) for a in letters for b in letters], "monos": monos_of_degree(n)}
    chosen, vecs = [], []
    for w in words(n, letters):
        v = basis_vector(tree_class(*w), keys)
        M = sp.Matrix(vecs + [v])
        if M.rank() > len(vecs):
            chosen.append(w)
            vecs.append(v)
    return chosen, keys


def d1_matrix(ws, keys_out, pure):
    cols, missing = [], []
    for w in ws:
        s = load_s1(*w)
        if s is None:
            missing.append(w)
            cols.append([0] * (len(keys_out["pairs"]) * len(keys_out["monos"])))
            continue
        if pure:
            s = {k: v for k, v in s.items() if set(k) <= {"c", "b"}}
        cols.append(basis_vector(s, keys_out, num=True))
    return sp.Matrix(cols).T if cols else sp.zeros(0, 0), missing


def d1_symbolic(w, keys_out, pure):
    s = load_s1(*w) or {}
    if pure:
        s = {k: v for k, v in s.items() if set(k) <= {"c", "b"}}
    return sp.Matrix(basis_vector(s, keys_out))


def show_word(w):
    X, dX, Y, dY = w
    nm = {"c": "c", "b": "f", "g": "phibar", "be": "Psi"}
    f = lambda L, d: (("D" + d + " ") if d else "") + nm[L]
    return f"tr({f(X, dX)} {f(Y, dY)})"


def run(pure):
    letters = ["c", "b"] if pure else LETTERS
    res = {"theory": "pure SYM" if pure else "adjoint chiral multiplet (y, ybar formal)"}
    for n in (0, 1, 2):
        ws, keys = space(n, letters)
        keys_out = {"pairs": keys["pairs"], "monos": monos_of_degree(n + 2)}
        D, missing = d1_matrix(ws, keys_out, pure)
        ker = D.nullspace() if D.shape[0] else [sp.eye(len(ws))[:, i] for i in range(len(ws))]
        entry = {"dimension": len(ws), "words": [show_word(w) for w in ws], "missing_data": [show_word(w) for w in missing],
                 "rank d1": D.rank() if D.shape[0] else 0, "dim ker d1": len(ker),
                 "kernel": [{show_word(w): str(sp.nsimplify(v)) for w, v in zip(ws, vec) if v != 0} for vec in ker]}
        # images: d_1 of each word, written in words of degree n+2 when possible
        ws2, keys2 = space(n + 2, letters) if n == 0 else (None, None)
        if n == 0:
            T = sp.Matrix([basis_vector(tree_class(*w), keys2) for w in ws2]).T
            imgs = {}
            for j, w in enumerate(ws):
                col = d1_symbolic(w, keys_out, pure)
                if all(x == 0 for x in col):
                    imgs[show_word(w)] = "0"
                    continue
                sol = sp.symbols(f"x0:{len(ws2)}")
                eqs = list(T * sp.Matrix(sol) - col)
                s = sp.solve(eqs, sol, dict=True)
                if s:
                    s = s[0]
                    imgs[show_word(w)] = " + ".join(f"({sp.factor(s.get(x, x))})*{show_word(w2)}"
                                                   for x, w2 in zip(sol, ws2) if s.get(x, x) != 0)
                else:
                    imgs[show_word(w)] = "not in span of degree-2 tree classes"
            entry["d1 images (in degree-2 words)"] = imgs
            entry["d1 image rank"] = D.rank()
            res["V0"] = entry
            res["image_in_V2_matrix_rank"] = D.rank()
            res["_D0"] = D
        else:
            res[f"V{n}"] = entry
            if n == 2:
                D0 = res.pop("_D0")
                # E_2 on V_2: ker(d1|V2) / im(d1|V0); im(d1|V0) is expressed in V2 tree coordinates
                T = sp.Matrix([basis_vector(tree_class(*w), keys) for w in ws]).T
                imcoords = []
                for j in range(D0.shape[1]):
                    col = D0[:, j]
                    if all(x == 0 for x in col):
                        continue
                    sol = sp.Matrix(sp.symbols(f"z0:{len(ws)}"))
                    s = sp.solve(list(T * sol - col), list(sol), dict=True)
                    imcoords.append([s[0].get(z, 0) for z in sol] if s else None)
                good = [v for v in imcoords if v is not None]
                kerM = sp.Matrix.hstack(*ker) if ker else sp.zeros(len(ws), 0)
                imM = sp.Matrix(good).T if good else sp.zeros(len(ws), 0)
                both = sp.Matrix.hstack(kerM, imM) if good else kerM
                res["E2 on V2"] = {"dim ker d1|V2": len(ker), "dim im d1(V0)": imM.rank() if good else 0,
                                   "im contained in ker": both.rank() == kerM.rank(),
                                   "dim E2 (two-letter, 2 derivatives)": len(ker) - (imM.rank() if good else 0),
                                   "image vectors (V2 word coordinates)": [
                                       {show_word(w): str(sp.factor(c)) for w, c in zip(ws, v) if c != 0} for v in good]}
    res.pop("_D0", None)
    return res


if __name__ == "__main__":
    out = {"pure": run(True), "matter": run(False)}
    (HERE / "out" / "step5_cohomology.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    for k, v in out.items():
        print("==", k)
        for n in ("V0", "V1", "V2"):
            e = v[n]
            print(n, "dim", e["dimension"], "rank", e["rank d1"], "ker", e["dim ker d1"], "missing", e["missing_data"])
        print("V0 images:", json.dumps(v["V0"]["d1 images (in degree-2 words)"], indent=1))
        print("E2 on V2:", json.dumps({kk: vv for kk, vv in v["E2 on V2"].items() if kk != "image vectors (V2 word coordinates)"}))
