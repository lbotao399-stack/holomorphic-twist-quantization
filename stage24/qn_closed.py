#!/usr/bin/env python3
"""Stage 24: the closed formula for every Q_n in the manuscript (physical) normalization, as a product of 4x4 matrices.

Letters in the order (c, f, phibar, Psi) = (c, b, g, be).
  S_X[E,U]   = coefficient of E U in Q_0 X (tree level, manuscript action; s2_q0_letters.json)
  M[W,V]     = lambda_0 s_W s_V {W,V}_15   (one-loop pairing; lambda_0 and the letter map of s2_calibrate/s2_compute)
  Bhat_n(X_0 ... X_n -> E E') = [ S_{X_0} M S_{X_1} M ... M S_{X_n} ]_{E E'}
  Q_n[X_0(z_0)...X_n(z_n)] = (N/16pi^2)^n sum_{E,E'} Bhat_n int_{R_n} d^n a d^n b (eps^{ab} D_{+a} (x) D_{+b})^n E(zeta) E'(zeta'),
  at derivative order 0: coefficient of eps(b,c)^n E(p1) E'(p2) = (-1)^n Bhat_n / (n! n! (n+1)!)   (s-values).
Checks:
  (i)   M does not depend on the two free letter scalings;
  (ii)  n = 1: all 16 ordered pairs, every output, against the manuscript densities (q1_density.json, both gauges);
  (iii) n = 2: all 64 words against the direct two-loop graphs (q2_fan.json via s2_results.json);
  (iv)  n <= 6: Bhat_n = lambda_0^n T[B_n] (the Stage 15/16 chain read through the letter map) on all words;
  (v)   counts of non-zero words for n = 3, 4.
Writes stage24/qn_closed.json
"""
from pathlib import Path
import itertools, json, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage15"))
sys.path.insert(0, str(ROOT / "stage24"))
import qops as QO
from s2_compute import scalings

L = ["c", "b", "g", "be"]
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}
g, ybar = sp.symbols("g ybar")
LOC = {"I": sp.I, "g": g, "ybar": ybar, "bp1": sp.Symbol("bp1"), "bp2": sp.Symbol("bp2"), "cp1": sp.Symbol("cp1"), "cp2": sp.Symbol("cp2")}
LAM0 = -sp.sqrt(2) * sp.I / 2
BR15 = {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}


def S_matrices():
    q0 = json.load(open(ROOT / "stage24" / "s2_q0_letters.json"))
    S = {}
    for X in L:
        m = sp.zeros(4, 4)
        for k, v in q0[X]["{X, I}"].items():
            E, U = k.split()
            m[L.index(E), L.index(U)] = sp.sympify(v, locals=LOC)
        S[X] = m
    return S


def M_matrix(choice=(1, 1)):
    s, ell = scalings(*choice)
    lam = sp.nsimplify(LAM0 / (choice[0] * choice[1]))
    m = sp.zeros(4, 4)
    for (W, V), v in BR15.items():
        m[L.index(W), L.index(V)] = sp.simplify(lam * s[W] * s[V] * v)
    return m


def Bhat(word, S, M):
    P = S[word[0]]
    for X in word[1:]:
        P = P * M * S[X]
    return P.applyfunc(sp.expand)


def chain15(word, lam):
    """Stage 15/16 chain B_n with lam the superpotential coupling (fan_original_coeff.chain)"""
    S_ = {"c": {("c", "c"): 1}, "g": {("c", "g"): 1, ("g", "c"): -1},
          "be": {("c", "be"): 1, ("be", "c"): 1, ("g", "g"): lam},
          "b": {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}}
    cur = dict(S_[word[0]])
    for X in word[1:]:
        nxt = {}
        for (E, U), a in cur.items():
            for (V, W), b_ in S_[X].items():
                if (U, V) in BR15:
                    nxt[(E, W)] = nxt.get((E, W), 0) + a * b_ * BR15[(U, V)]
        cur = nxt
    return cur


def main():
    S, M = S_matrices(), M_matrix()
    res = {"letters": L, "S_X (Q_0 on letters)": {X: str(S[X].tolist()) for X in L}, "M (one-loop pairing)": str(M.tolist())}
    res["(i) M independent of the free scalings"] = (M - M_matrix((2, 3))).applyfunc(sp.simplify) == sp.zeros(4, 4)
    # (ii) n = 1
    dens = json.load(open(ROOT / "stage24" / "q1_density.json"))["pairs"]
    ok1 = True
    for X, Y in itertools.product(L, repeat=2):
        B = Bhat((X, Y), S, M)
        for key in ("GS", "G0"):
            D = dens[f"{X} {Y}"][key]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
            sign = -1 if (PAR[X] + PAR[Y]) % 2 else 1
            for E, Ep in itertools.product(L, repeat=2):
                want = sign * sp.sympify(D.get(f"{E} {Ep}", 0), locals=LOC)
                got = -B[L.index(E), L.index(Ep)] / 2
                ok1 &= sp.expand(got - want) == 0
    res["(ii) n = 1: all 16 pairs x 16 outputs, both gauges"] = ok1
    # (iii) n = 2
    q2 = json.load(open(ROOT / "stage24" / "s2_results.json"))["Q_2 (momentum form)"]
    eps2 = (sp.Symbol("bp1") * sp.Symbol("cp2") - sp.Symbol("bp2") * sp.Symbol("cp1")) ** 2
    ok2 = True
    for w in itertools.product(L, repeat=3):
        B = Bhat(w, S, M)
        ref = q2.get(" ".join(w), {})
        for E, Ep in itertools.product(L, repeat=2):
            want = sp.expand(sp.sympify(ref.get(f"{E} {Ep}", 0), locals=LOC) / eps2)
            got = sp.expand(B[L.index(E), L.index(Ep)] / 24)
            ok2 &= sp.expand(got - want) == 0
    res["(iii) n = 2: all 64 words x 16 outputs (= the direct two-loop graphs)"] = ok2
    # (iv) n <= 6 against the mapped Stage 15/16 chain
    s, ell = scalings(1, 1)
    ok4, counts = True, {}
    for n in range(1, 7):
        nz = 0
        words = itertools.product(L, repeat=n + 1) if n <= 4 else \
            [w for w in itertools.product(L, repeat=n + 1) if sum(x in ("b", "be") for x in w) >= n]
        for w in words:
            B = Bhat(w, S, M)
            ch = chain15(w, ell * ybar)
            pref = LAM0 ** n * sp.Mul(*[s[x] for x in w])
            for E, Ep in itertools.product(L, repeat=2):
                want = sp.expand(pref * ch.get((E, Ep), 0) / (s[E] * s[Ep]))
                ok4 &= sp.expand(B[L.index(E), L.index(Ep)] - want) == 0
            nz += any(B[i, j] != 0 for i in range(4) for j in range(4))
        counts[n] = nz
        print("n =", n, "non-zero words:", nz, "| chain identity so far:", ok4, flush=True)
    res["(iv) Bhat_n = lambda_0^n T[B_n] for n <= 6 (all words for n <= 4; n = 5, 6 on all words with >= n antifield letters)"] = ok4
    res["non-zero words (n = 1..6; n = 5, 6 among words with >= n antifield letters)"] = counts
    # tables for n = 3 (all non-zero words)
    tab3 = {}
    for w in itertools.product(L, repeat=4):
        B = Bhat(w, S, M)
        ent = {f"{E} {Ep}": str(sp.factor(B[L.index(E), L.index(Ep)])) for E, Ep in itertools.product(L, repeat=2) if B[L.index(E), L.index(Ep)] != 0}
        if ent:
            tab3[" ".join(w)] = ent
    res["Bhat_3 (all non-zero words)"] = tab3
    json.dump(res, open(ROOT / "stage24" / "qn_closed.json", "w"), indent=1)
    for k, v in res.items():
        if not k.startswith("Bhat_3"):
            print(k, ":", v)


if __name__ == "__main__":
    main()
