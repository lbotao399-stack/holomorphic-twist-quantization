"""Stage 15: the quantum supercharge on words of letters, as explicit operators.

Holomorphic theory, matrix-valued letters c, b, g (gamma), be (beta), planar part.
A state is a dict  word -> F,  where word is a tuple of letters and F is a polynomial in the
holomorphic momenta q_i = (q{i}x, q{i}y) of the letters: the letter in position i carries the
derivative operator F(.., d -> q_i, ..).  (A letter with momentum q is a plane wave; products of
plane waves generate all derivatives.)

Q0: the classical BV operator s (a derivation, no derivatives added)
       letter of momentum q  ->  s(letter), the two new letters with momenta k, k', q = k + k'.
Q1: Theorem 8.1 of the paper, planar part, in units of N/(16 pi^2):
       X(q) Y(q')  ->  sum {sX,sY}-coefficients  eps(k,k')  int_{0<=x<=y<=1}
                       with  q = (1-x) k + (1-y) k',  q' = x k + y k'.
Signs: an odd operator acting at position i picks up (-1)^(parity of the letters to its left).
"""
import itertools
import sympy as sp

lam = sp.Symbol("lam")
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}
S = {"c": {("c", "c"): 1},
     "g": {("c", "g"): 1, ("g", "c"): -1},
     "be": {("c", "be"): 1, ("be", "c"): 1, ("g", "g"): lam},
     "b": {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}}
BR = {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}
X_, Y_ = sp.symbols("x_ y_")


def qv(i):
    return sp.Symbol(f"q{i}x"), sp.Symbol(f"q{i}y")


def eps(a, b):
    return a[0] * b[1] - a[1] * b[0]


def planar_bracket(X, Y):
    out = {}
    for (E1, U), a in S[X].items():
        for (V, E2), b_ in S[Y].items():
            if (U, V) in BR:
                out[(E1, E2)] = out.get((E1, E2), 0) + a * b_ * BR[(U, V)]
    return {k: v for k, v in out.items() if v != 0}


def add(d, k, v):
    v = sp.expand(d.get(k, 0) + v)
    if v == 0:
        d.pop(k, None)
    else:
        d[k] = v


def sign_left(word, i):
    return -1 if sum(PAR[l] for l in word[:i]) % 2 else 1


def Q0(state):
    out = {}
    for word, F in state.items():
        n = len(word)
        for i, L in enumerate(word):
            sub = {}
            for j in range(n - 1, i, -1):
                a, b_ = qv(j); a2, b2 = qv(j + 1)
                sub[a], sub[b_] = a2, b2
            a, b_ = qv(i); a2, b2 = qv(i + 1)
            sub[a], sub[b_] = a + a2, b_ + b2
            G = F.xreplace(sub) if hasattr(F, "xreplace") else F
            for (E, E2), cf in S[L].items():
                add(out, word[:i] + (E, E2) + word[i + 1:], sign_left(word, i) * cf * G)
    return out


def simplex(expr):
    """integral over 0 <= x_ <= y_ <= 1"""
    expr = sp.expand(expr)
    if expr == 0:
        return 0
    P = sp.Poly(expr, X_, Y_)
    tot = 0
    for (a, b_), cf in P.terms():
        tot += cf / ((a + 1) * (a + b_ + 2))
    return sp.expand(tot)


def Q1(state):
    out = {}
    for word, F in state.items():
        for i in range(len(word) - 1):
            rules = planar_bracket(word[i], word[i + 1])
            if not rules:
                continue
            k, kp = qv(i), qv(i + 1)
            sub = {k[0]: (1 - X_) * k[0] + (1 - Y_) * kp[0], k[1]: (1 - X_) * k[1] + (1 - Y_) * kp[1],
                   kp[0]: X_ * k[0] + Y_ * kp[0], kp[1]: X_ * k[1] + Y_ * kp[1]}
            G = F.xreplace(sub) if hasattr(F, "xreplace") else F
            G = simplex(eps(k, kp) * G)
            if G == 0:
                continue
            for (E1, E2), cf in rules.items():
                add(out, word[:i] + (E1, E2) + word[i + 2:], sign_left(word, i) * cf * G)
    return out


def comb(*states):
    out = {}
    for st in states:
        for k, v in st.items():
            add(out, k, v)
    return out


def scale(st, c):
    return {k: sp.expand(c * v) for k, v in st.items()}


def test_poly(n, deg, tag="f"):
    """generic polynomial of degree <= deg in the momenta of n letters, symbolic coefficients"""
    vs = [v for i in range(n) for v in qv(i)]
    F, cs = 0, []
    for d in range(deg + 1):
        for mono in itertools.combinations_with_replacement(vs, d):
            c = sp.Symbol(f"{tag}{len(cs)}")
            cs.append(c)
            F += c * sp.Mul(*mono)
    return F


LETTERS = list(S)
