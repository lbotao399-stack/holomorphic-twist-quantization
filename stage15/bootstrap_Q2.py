"""Stage 15, check 2: what Q^2 = 0 forces on the two-loop term.

Q2 (planar, matrix letters) maps three adjacent letters to two letters and adds four holomorphic
derivatives.  On letters without derivatives its kernel is a number times eps(k,k')^2:
        X Y Z  ->  sum  C[XYZ -> E E']  eps(k,k')^2  E(k) E'(k')        (units (N/16 pi^2)^2).
(The part of Q2 that maps two letters to one letter vanishes: a single output momentum admits
no eps.)  The unknown numbers C are constrained by the order hbar^2 of Q^2 = 0,
        Q1^2 + Q0 Q2 + Q2 Q0 = 0,
on words of two and three letters without derivatives, which involves only these numbers.
"""
import itertools, json, os
from fractions import Fraction as Fr
import sympy as sp
from qops import *

OUT = os.path.dirname(os.path.abspath(__file__))
DEG = {"c": 3, "b": 0, "g": 2, "be": 1}        # 3 x twisted degree at r = 2/3;  Q raises it by 3
WT = {"c": 3, "b": 6, "g": 4, "be": 5}         # 3 x weight; a derivative has 3; Q raises it by 3
NB = {"c": 0, "b": 1, "g": 0, "be": 1}         # letters of antifield type

# ---- the unknowns
UNK = {}
for tri in itertools.product(LETTERS, repeat=3):
    for out in itertools.product(LETTERS, repeat=2):
        if sum(DEG[l] for l in out) != sum(DEG[l] for l in tri) + 3:
            continue
        if sum(WT[l] for l in out) + 12 != sum(WT[l] for l in tri) + 3:
            continue
        drop = sum(NB[l] for l in tri) - sum(NB[l] for l in out)
        vw = drop - 2                       # number of superpotential vertices = power of lam
        if vw < 0:
            continue
        UNK[(tri, out)] = (sp.Symbol("C_" + "".join(tri) + "__" + "".join(out)), vw)
syms = [s for s, _ in UNK.values()]


def Q2(state):
    out = {}
    for word, F in state.items():
        assert sp.sympify(F).free_symbols <= {lam}, "Q2 is implemented on letters without derivatives"
        for i in range(len(word) - 2):
            tri = word[i:i + 3]
            k, kp = qv(i), qv(i + 1)
            for o in itertools.product(LETTERS, repeat=2):
                if (tri, o) in UNK:
                    s, vw = UNK[(tri, o)]
                    add(out, word[:i] + o + word[i + 3:], sign_left(word, i) * s * lam ** vw * eps(k, kp) ** 2 * F)
    return out


def equations(n):
    eqs = []
    for word in itertools.product(LETTERS, repeat=n):
        st = {word: sp.Integer(1)}
        tot = comb(Q1(Q1(st)), Q0(Q2(st)), Q2(Q0(st)))
        for w, expr in tot.items():
            gens = sorted(expr.free_symbols - set(syms), key=str)
            P = sp.Poly(expr, *gens) if gens else None
            for cf in (P.coeffs() if P else [expr]):
                eqs.append(sp.expand(cf))
    return eqs


def solve(eqs):
    """exact Gaussian elimination over Q; returns (particular solution, kernel basis) or None"""
    rows = []
    for e in eqs:
        P = sp.Poly(e, *syms)
        row = [Fr(0)] * (len(syms) + 1)
        for mon, cf in P.terms():
            cf = sp.Rational(cf)
            if sum(mon) == 0:
                row[-1] = -Fr(int(cf.p), int(cf.q))
            else:
                row[mon.index(1)] = Fr(int(cf.p), int(cf.q))
        if any(row):
            rows.append(row)
    piv, r = [], 0
    for cidx in range(len(syms)):
        p = next((i for i in range(r, len(rows)) if rows[i][cidx] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = 1 / rows[r][cidx]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][cidx] != 0:
                f = rows[i][cidx]
                rows[i] = [a - f * b_ for a, b_ in zip(rows[i], rows[r])]
        piv.append(cidx); r += 1
    if any(row[-1] != 0 and not any(row[:-1]) for row in rows):
        return None
    free = [i for i in range(len(syms)) if i not in piv]
    part = {syms[c]: rows[i][-1] for i, c in enumerate(piv)}
    part.update({syms[f]: Fr(0) for f in free})
    kern = []
    for f in free:
        v = {syms[f]: Fr(1)}
        for i, c in enumerate(piv):
            if rows[i][f] != 0:
                v[syms[c]] = -rows[i][f]
        kern.append(v)
    return part, kern, len(rows)


if __name__ == "__main__":
    log = {"number of unknown coefficients allowed by degree, weight and antifield number": len(syms)}
    eqs = equations(2) + equations(3)
    log["number of linear equations from words of 2 and 3 letters"] = len(eqs)
    sol = solve(eqs)
    log["the equations are consistent"] = sol is not None
    part, kern, _ = sol
    log["dimension of the solution space (free parameters)"] = len(kern)
    name = lambda s: str(s)[2:].replace("__", " -> ")
    log["particular solution (free parameters set to zero), non-zero coefficients"] = {
        name(s): str(v) for s, v in sorted(part.items(), key=lambda t: str(t[0])) if v != 0}
    log["free directions"] = [{name(s): str(v) for s, v in sorted(k.items(), key=lambda t: str(t[0]))} for k in kern]
    fixed = [s for s in syms if all(s not in k for k in kern)]
    log["coefficients fixed uniquely by Q^2 = 0"] = {name(s): str(part[s]) for s in sorted(fixed, key=str)}
    # verification on words of 4 letters with the particular solution
    subs = {s: sp.Rational(v.numerator, v.denominator) for s, v in part.items()}
    ok4 = True
    for word in itertools.product(["c", "b"], repeat=4):
        st = {word: sp.Integer(1)}
        tot = comb(Q1(Q1(st)), Q0(Q2(st)), Q2(Q0(st)))
        ok4 = ok4 and all(sp.expand(v.xreplace(subs)) == 0 for v in tot.values())
    log["with the solution, Q1^2 + {Q0,Q2} = 0 also on all words of 4 gauge letters"] = ok4
    for k, v in log.items():
        if isinstance(v, dict):
            print(k)
            for kk, vv in v.items():
                print("    ", kk, ":", vv)
        elif isinstance(v, list):
            print(k)
            for it in v:
                print("    ", it)
        else:
            print(k, ":", v)
    json.dump(log, open(os.path.join(OUT, "bootstrap_Q2.json"), "w"), indent=1, default=str)
