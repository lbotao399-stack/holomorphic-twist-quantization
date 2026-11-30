#!/usr/bin/env python3
"""Stage 31, Step 5: the letter-preserving part of d_1 on three-letter single-trace words without derivatives,
from the Stage 24 two-site density (stage24/q1_density.json, order-0 constants D_{XY->EE'}, one planar face):

    d_1 tr(X_1 X_2 X_3) = sum over the three cyclically adjacent pairs (X_i X_{i+1}) of
                          (-1)^{|X_1|+..+|X_{i-1}|} sum_{EE'} D_{X_i X_{i+1} -> E E'} eps^{ab} tr(.. D_a E D_b E' ..),
with D_{+a}c = 2 lambdabar_a.  (Stage 24 verified planarity: the density does not depend on the spectator face.)
Overall sign as in Stage 24 (kernels do not depend on it).  Words are reduced to a canonical cyclic form with the
Koszul sign of the rotation; a word equal to minus itself is zero.
Letter-raising (2 -> 3) parts of s_1, which can also map into this sector, are not included (see README).
"""
import itertools, json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DENS = json.load(open(ROOT / "stage24" / "q1_density.json"))["pairs"]
KEY = "D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}
NM = {"c": "c", "b": "f", "g": "phibar", "be": "Psi"}
LOC = {"I": sp.I, "sqrt": sp.sqrt, "g": sp.Symbol("g"), "ybar": sp.Symbol("ybar"), "y": sp.Symbol("y")}


def canon(word):
    """word: tuple of (letter, deriv) ; returns (sign, canonical rotation) or (0, None)"""
    n = len(word)
    best = None
    for r in range(n):
        rot = word[r:] + word[:r]
        a = word[:r]
        sa = sum(PAR[x[0]] for x in a) % 2
        sb = sum(PAR[x[0]] for x in word[r:]) % 2
        sign = -1 if (sa and sb) else 1
        if best is None or rot < best[1]:
            best = (sign, rot)
        elif rot == best[1] and sign != best[0]:
            return 0, None
    # self-consistency: a word fixed by a rotation with sign -1 vanishes
    for r in range(1, n):
        rot = best[1][r:] + best[1][:r]
        if rot == best[1]:
            a = best[1][:r]
            sa = sum(PAR[x[0]] for x in a) % 2
            sb = sum(PAR[x[0]] for x in best[1][r:]) % 2
            if sa and sb:
                return 0, None
    return best


def d1(word):
    out = {}
    n = len(word)
    for i in range(n):
        j = (i + 1) % n
        if j == 0:          # pair (X_n, X_1): rotate the word so that the pair is adjacent at the front
            s0, w = canon(word[-1:] + word[:-1])
            if s0 == 0:
                continue
            base = w
            ii = 0
        else:
            s0, base, ii = 1, word, i
        X, Y = base[ii][0], base[ii + 1][0]
        D = DENS.get(f"{X} {Y}", {}).get("G0", {}).get(KEY, {})
        pre = sum(PAR[x[0]] for x in base[:ii]) % 2
        for pair, coef in D.items():
            E, Ep = pair.split()
            c = sp.sympify(coef, locals=LOC) * (-1 if pre else 1) * s0
            for a, b, sg in ((1, 2, 1), (2, 1, -1)):          # eps^{12} = +1
                new = list(base)
                new[ii] = (E, str(a))
                new[ii + 1] = (Ep, str(b))
                s, cw = canon(tuple(new))
                if s == 0:
                    continue
                out[cw] = sp.expand(out.get(cw, 0) + s * sg * c)
    return {k: v for k, v in out.items() if v != 0}


def show(w):
    return "tr(" + " ".join((("D" + d + " ") if d else "") + NM[L] for L, d in w) + ")"


def main():
    res = {}
    for theory, letters in (("pure SYM", ["b"]), ("adjoint matter", ["b", "g", "be"])):
        seen, rows = set(), []
        for w in itertools.product(letters, repeat=3):
            word = tuple((x, "") for x in w)
            s, cw = canon(word)
            if s == 0 or cw in seen:
                continue
            seen.add(cw)
            img = d1(cw)
            if theory == "pure SYM":
                img = {k: v for k, v in img.items() if all(L in ("c", "b") for L, _ in k)}
            rows.append({"word": show(cw), "d1": {show(k): str(v) for k, v in img.items()},
                         "annihilated": not img})
        res[theory] = rows
        # kernel of d_1 (letter-preserving) on the span of these words, generic numerical couplings
        outs = sorted({k for r in rows for k in r["d1"]})
        num = {LOC["g"]: 1, LOC["ybar"]: sp.Rational(3, 7)}
        Mx = sp.Matrix([[sp.sympify(r["d1"].get(o, "0"), locals=LOC).subs(num) for r in rows] for o in outs]) \
            if outs else sp.zeros(1, len(rows))
        ker = Mx.nullspace()
        res[theory + " kernel"] = [{r["word"]: str(v) for r, v in zip(rows, vec) if v != 0} for vec in ker]
        res[theory + " ybar=0 kernel"] = [{r["word"]: str(v) for r, v in zip(rows, vec) if v != 0} for vec in
            (sp.Matrix([[sp.sympify(r["d1"].get(o, "0"), locals=LOC).subs({LOC["g"]: 1, LOC["ybar"]: 0})
                         for r in rows] for o in outs]).nullspace() if outs else [])]
    (HERE / "out" / "step5_threeletter.json").write_text(json.dumps(res, indent=1) + "\n")
    for t, rows in res.items():
        print("==", t)
        if t.endswith("kernel"):
            print(rows)
            continue
        for r in rows:
            print(r["word"], "->", "0" if r["annihilated"] else len(r["d1"]), "terms")


if __name__ == "__main__":
    main()
