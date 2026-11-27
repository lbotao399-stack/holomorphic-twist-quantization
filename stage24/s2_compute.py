#!/usr/bin/env python3
"""Stage 24 (s_2): Q_2 on all three-letter words in the manuscript normalization.

1. Map from the Stage 15 conventions to ours (s2_calibrate.py): letters X_ours = s_X X_15 (s_c = -1/g,
   s_f = -sqrt2 g s_be s_g; s_g, s_be free), lam = ell * ybar, odd-source sign absorbed.  Derivative symbols:
   Stage 15 q (a derivative operator) = A (i p) with p our plane-wave momentum and A in {identity, swap} x {+, -};
   the overall per-loop factor lambda0 and A are fixed on ALL order <= 1 density patterns (q1_density data).
2. Q_n(ours) = lambda0^n T[ Q_n^{15} ], T = letter scaling + momentum map; Q_2^{15} = the fan formula of Stage 15
   (proved for all n: only fans, flat measure on R_n; letter structure B_n checked by contraction for n <= 3).
3. Independence of the free scalings s_g, s_be: Q_2 computed for two choices must agree.
4. Q_2 on all 64 words of three letters at derivative order 0, and its physical covariant form
   (units (N/16pi^2)^2, couplings explicit; D_{+a} c = 2 lambdabar_a).
Writes stage24/s2_results.json
"""
from pathlib import Path
import json, sys, itertools
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage15"))
sys.path.insert(0, str(ROOT / "stage24"))
import qops as QO
import qn as QN
from q1_analyze import bp, cp
from q1_density_analyze import hol_class
from q1_tables import physical

g, ybar = sp.symbols("g ybar")
LET = ["c", "b", "g", "be"]
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}
OUT = ROOT / "stage24" / "out"


def scalings(sg_val, sbe_val):
    s = {"g": sp.Integer(sg_val), "be": sp.Integer(sbe_val), "c": -1 / g}
    s["b"] = -sp.sqrt(2) * g * s["be"] * s["g"]
    ell = -sp.sqrt(2) * sp.I * s["g"] ** 2 / s["be"]
    return s, ell


def to_ours(state15, s, ell, A, lam0, n, nletters_out=2):
    """state15: Stage 15 output dict word -> polynomial in q's of the OUTPUT letters (positions 0..len-1).
    Returns dict (E, E') -> polynomial in our momenta bp (first output), cp (second)."""
    out = {}
    for word, F in state15.items():
        if len(word) != nletters_out:
            continue
        k, kp = QO.qv(0), QO.qv(1)
        sub = {}
        for (qq, mom) in ((k, bp), (kp, cp)):
            v = [sp.I * mom[0], sp.I * mom[1]]
            w = [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]
            sub[qq[0]], sub[qq[1]] = w[0], w[1]
        G = sp.expand(sp.sympify(F).subs(QO.lam, ell * ybar).xreplace(sub))
        fac = sp.Integer(1) / (s[word[0]] * s[word[1]])
        out[word] = sp.expand(out.get(word, 0) + lam0 ** n * fac * G)
    return out


def input_state(word, s, derivs, A):
    """Stage 15 input state representing OUR word (letters with derivatives D_{+a} given as dotted digits).
    Our X_ours = s_X X_15; our derivative D_{+a} acts as i p_a; Stage 15 q = A (i p), so p = A^{-1} q / i."""
    Ainv = sp.Matrix(A).inv()
    F = sp.Integer(1)
    for i, (L, d) in enumerate(zip(word, derivs)):
        q = QO.qv(i)
        p = [sum(Ainv[a, b_] * q[b_] for b_ in range(2)) / sp.I for a in range(2)]
        for ch in d:
            F *= sp.I * p[int(ch) - 1]
        F *= s[L]
    return {tuple(word): sp.expand(F)}


def fit_lambda0():
    """fix A and lambda0 on all density patterns of order <= 1 (both gauges agree; GS used)"""
    data = {}
    for p in OUT.glob("dens_*.json"):
        r = json.load(open(p))
        X, dX, Y, dY = r["pair"]
        cls = hol_class(r["gauges"]["GS"]["b=1"]["class"]["rational"])
        if r["odd_source_eta"]:
            cls = {k: -v for k, v in cls.items()}           # s_1(O) = - eta-coefficient
        data[(X, Y, dX, dY)] = cls
    lam0 = sp.Symbol("lambda0")
    s, ell = scalings(1, 1)
    best = None
    for A in ([[1, 0], [0, 1]], [[0, 1], [1, 0]], [[1, 0], [0, -1]], [[0, 1], [-1, 0]],
              [[-1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, -1], [-1, 0]]):
        eqs = []
        for (X, Y, dX, dY), cls in data.items():
            st = input_state((X, Y), s, (dX, dY), A)
            pred = to_ours(QO.Q1(st), s, ell, A, lam0, 1)
            for EE in set(cls) | set(pred):
                d = sp.expand(cls.get(EE, 0) - pred.get(EE, 0))
                if d != 0:
                    eqs.extend(sp.Poly(d, *bp, *cp, ybar).coeffs())
        sol = sp.solve(eqs, [lam0], dict=True) if eqs else [{lam0: None}]
        if sol and all(sp.simplify(e.subs(sol[0])) == 0 for e in eqs):
            best = (A, sol[0][lam0], len(data))
            break
    return best


def main():
    A, lam0, npat = fit_lambda0()
    res = {"momentum map A (Stage15 q = A i p)": A, "lambda0 (per loop)": str(lam0), "density patterns used": npat}
    print("A", A, "lambda0", lam0, "patterns", npat)
    q2 = {}
    for choice in ((1, 1), (2, 3)):
        s, ell = scalings(*choice)
        lam_c = sp.nsimplify(lam0 / (choice[0] * choice[1]))     # lambda0 carries the pairing normalization ~ 1/(s_g s_be)
        tab = {}
        for word in itertools.product(LET, repeat=3):
            st = input_state(word, s, ("", "", ""), A)
            r = to_ours(QN.Qn(st, 2), s, ell, A, lam_c, 2)
            r = {k: v for k, v in r.items() if v != 0}
            if r:
                tab[" ".join(word)] = r
        q2[choice] = tab
    same = set(q2[(1, 1)]) == set(q2[(2, 3)]) and all(
        sp.expand(q2[(1, 1)][w].get(EE, 0) - q2[(2, 3)][w].get(EE, 0)) == 0
        for w in q2[(1, 1)] for EE in set(q2[(1, 1)][w]) | set(q2[(2, 3)][w]))
    res["Q_2 independent of the free letter scalings"] = same
    # Q_1 check for the second choice with its lambda0
    s2_, ell2 = scalings(2, 3)
    ok1 = True
    for p in OUT.glob("dens_*.json"):
        r = json.load(open(p)); X, dX, Y, dY = r["pair"]
        cls = hol_class(r["gauges"]["GS"]["b=1"]["class"]["rational"])
        if r["odd_source_eta"]:
            cls = {k: -v for k, v in cls.items()}
        pred = to_ours(QO.Q1(input_state((X, Y), s2_, (dX, dY), A)), s2_, ell2, A, sp.nsimplify(lam0 / 6), 1)
        ok1 &= all(sp.expand(cls.get(E, 0) - pred.get(E, 0)) == 0 for E in set(cls) | set(pred))
    res["Q_1 reproduced for the second scaling choice"] = ok1
    tab = q2[(1, 1)]
    res["three-letter words with Q_2 != 0 (order 0)"] = len(tab)
    res["Q_2 (momentum form)"] = {w: {" ".join(k): str(sp.factor(v)) for k, v in r.items()} for w, r in tab.items()}
    res["Q_2 (physical, units (N/16pi^2)^2)"] = {w: [[str(c), t] for c, t in physical(r, False, unit=1)] for w, r in tab.items()}
    json.dump(res, open(ROOT / "stage24" / "s2_results.json", "w"), indent=1)
    print("independent of free scalings:", same, " nonzero words:", len(tab))
    for w in list(tab)[:6]:
        print(w, res["Q_2 (physical, units (N/16pi^2)^2)"][w][:4])


if __name__ == "__main__":
    main()
