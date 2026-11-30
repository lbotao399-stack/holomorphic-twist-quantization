#!/usr/bin/env python3
"""Stage 31 sign audit: decisive exact toys for the overall sign of s_1 in the article's conventions.

Article conventions (article_rewrite/ch04_costello.tex):
  weight exp(-S/hbar);  Delta = sum_Lambda (-1)^{|phi|+1} d_l/dphi d_l/dphi^dd   (eq:costello-Delta-tau);
  {F,G} = (-1)^{|F|} (Delta(FG) - (Delta F) G - (-1)^{|F|} F Delta G)             (derived bracket);
  Q = {S_free, -};  shat = e^{S/hbar} (Q - hbar Delta) e^{-S/hbar} = {S,-} - hbar Delta  (Lemma lem:costello-shat).

T1  zero-dimensional Schwinger-Dyson identity, exact Gaussian moments to O(g^4):
      int e^{-S/hbar} (shat X)|_{x^dd=0} = 0  holds for shat = {S,-} - hbar Delta and fails for {S,-} + hbar Delta;
      the same identity fixes the vertex factor -S/hbar (expanding e^{-S_int/hbar} with +S_int/hbar fails).
T2  propagator sign: the Gaussian contraction d_G of e^{-S_free/hbar} obeys [Q, d_G] = -Delta for either overall
      sign convention of the bracket/Laplacian pair; hence an operator P with [M, P] = +Delta (Stage 23 engine,
      check_conventions.py (ii)) is P = -d_G, the Gaussian of e^{+S/hbar}.
T3  one-loop cut triangle in 4d (one cubic vertex): exact sign and value of the operator-vertex cut graph,
      article rule vs engine rule.
T4  run separately (engine_checks.py): the Stage 23 engine propagator and the Stage 25 colour basis.
"""
import json
from pathlib import Path
import sympy as sp

OUT = Path(__file__).resolve().parent / "out"
OUT.mkdir(exist_ok=True)

# ------------------------------------------------------------------ minimal superalgebra: even x, odd X = x^dd
# element = dict {(n, e): coeff} meaning coeff * x^n * X^e, e in {0,1}; X^2 = 0.  X odd, x even: no reordering signs.
def mul(A, B):
    out = {}
    for (n1, e1), c1 in A.items():
        for (n2, e2), c2 in B.items():
            if e1 + e2 > 1:
                continue
            k = (n1 + n2, e1 + e2)
            out[k] = sp.expand(out.get(k, 0) + c1 * c2)
    return {k: v for k, v in out.items() if v != 0}


def add(*As):
    out = {}
    for A in As:
        for k, v in A.items():
            out[k] = sp.expand(out.get(k, 0) + v)
    return {k: v for k, v in out.items() if v != 0}


def scale(c, A):
    return {k: sp.expand(c * v) for k, v in A.items() if sp.expand(c * v) != 0}


def dx(A):          # d/dx (even)
    return {(n - 1, e): n * c for (n, e), c in A.items() if n > 0}


def dX(A):          # left d/dX (X is the only odd letter, always leftmost in our normal form X^e x^n)
    return {(n, 0): c for (n, e), c in A.items() if e == 1}


def parity(A):
    ps = {e for (n, e) in A}
    assert len(ps) <= 1, "inhomogeneous"
    return ps.pop() if ps else 0


def Delta(A, sgn=1):
    """article: (-1)^{|x|+1} d/dx d/dX = - d/dx d/dX for even x; sgn=-1 gives the opposite convention"""
    return scale(-sgn, dx(dX(A)))


def bracket(F, G, sgn=1):
    eF = -1 if parity(F) else 1
    t = add(Delta(mul(F, G), sgn), scale(-1, mul(Delta(F, sgn), G)), scale(-eF, mul(F, Delta(G, sgn))))
    return scale(eF, t)


def X_(n=0):
    return {(n, 1): sp.Integer(1)}


def x_(n=1):
    return {(n, 0): sp.Integer(1)}


a, g, h = sp.symbols("a g hbar", positive=True)


def gauss_moment(n):
    """<x^n>_0 for weight exp(-a x^2/(2 hbar))"""
    if n % 2:
        return 0
    return sp.factorial2(n - 1) * (h / a) ** (n // 2) if n else 1


def expect(poly_x, vertex_sign=-1, order=4):
    """<poly>_S / <1>_S with S = a x^2/2 + g x^3/6, interaction weight exp(vertex_sign*S_int/hbar), to O(g^order)"""
    Sint = g * sp.Symbol("x") ** 3 / 6
    xs = sp.Symbol("x")
    w = sum((vertex_sign * Sint / h) ** k / sp.factorial(k) for k in range(order + 1))
    def ev(expr):
        p = sp.Poly(sp.expand(expr), xs)
        return sp.expand(sum(c * gauss_moment(m[0]) for m, c in zip(p.monoms(), p.coeffs())))
    num, den = ev(poly_x * w), ev(w)
    return sp.expand(sp.series(num / den, g, 0, order + 1).removeO())


def to_expr(A):
    xs = sp.Symbol("x")
    assert all(e == 0 for (n, e) in A), A
    return sum(c * xs ** n for (n, e), c in A.items())


def T1():
    S = add(scale(a / 2, x_(2)), scale(g / 6, x_(3)))
    res = {}
    for name, f in (("X x", x_(1)), ("X x^2", x_(2)), ("X x^3", x_(3))):
        Xop = mul(X_(), f)
        br = bracket(S, Xop)                      # {S, X f(x)}
        lap = Delta(Xop)                          # Delta(X f) = -f'(x)
        minus = to_expr(add(br, scale(-h, lap)))  # {S,X} - hbar Delta X
        plus = to_expr(add(br, scale(h, lap)))    # {S,X} + hbar Delta X
        res[name] = {
            "{S,X}": str(sp.factor(to_expr(br))),
            "-hbar Delta X": str(sp.factor(to_expr(scale(-h, lap)))),
            "<{S,X} - hbar Delta X>, vertex -S/hbar": str(expect(minus, -1)),
            "<{S,X} + hbar Delta X>, vertex -S/hbar": str(expect(plus, -1)),
            "<{S,X} - hbar Delta X>, vertex +S/hbar": str(expect(minus, +1)),
        }
    res["Q x^dd (article, eq:costello-free-scalar: -(-nabla^2) phi)"] = str(to_expr(bracket(scale(a / 2, x_(2)), X_())))
    return res


def T2():
    """[Q, d_G] on X x for both Laplacian sign conventions; d_G = (1/(2a)) d^2/dx^2 is the Gaussian of e^{-a x^2/2}"""
    out = {}
    for sgn in (1, -1):
        Sfree = scale(a / 2, x_(2))
        Q = lambda A: bracket(Sfree, A, sgn)
        dG = lambda A: scale(1 / (2 * a), dx(dx(A)))
        test = mul(X_(), x_(1))
        comm = add(Q(dG(test)), scale(-1, dG(Q(test))))   # Q odd, d_G even: commutator
        lap = Delta(test, sgn)
        out[f"bracket sign {sgn:+d}"] = {"[Q,d_G](X x)": str(to_expr(comm)), "Delta(X x)": str(to_expr(lap)),
                                         "[Q,d_G] = -Delta": sp.simplify(to_expr(comm) + to_expr(lap)) == 0}
    return out


def T3():
    """4d: fields phi, chi (+ antifields), S_int = (g/2) int phi chi^2, O = int phi^dd chi.
    The cut adjacent to O comes from +{S_int,O}_Kcheck = -(g/2) int chi(x)^2 Kcheck(x-y) chi(y)  ({S,phi^dd} = -dS/dphi);
    the loop closes through one vertex -S_int/hbar and two lines hbar d_P:  4 contractions, (hbar d_P)^2/2! x 2 orders = 1.
    Coefficient of hbar g^2 int phi chi times the integral I = int d^4q/(2pi)^4 Kcheck_eps(q) D_{eps,L}(q)^2 at p = 0."""
    u, v = sp.symbols("u v", positive=True)
    inner = sp.integrate(1 / (1 + u + v) ** 2 - 1 / (u + v) ** 2, (u, 1, sp.oo))
    I_proper = sp.simplify(sp.integrate(sp.simplify(inner), (v, 1, sp.oo)))   # times 1/(16 pi^2)
    article = sp.Rational(-1, 2) * (-sp.Rational(1, 2)) * 4      # (+bracket: -g/2) x (vertex: -g/2) x 4 contractions
    engine = sp.Rational(-1, 2) * (+sp.Rational(1, 2)) * 4 * (-1) ** 2   # vertex +S_int, two lines P_phys = -d_P
    return {"int_[1,oo)^2 [1/(1+u+v)^2 - 1/(u+v)^2] du dv": str(I_proper),
            "article rule: s_1(int phi^dd chi) contains (coef) * g^2/(16pi^2) * I * int phi chi, coef": str(article),
            "article value": str(sp.simplify(article * I_proper)) + " * g^2/(16 pi^2) int phi chi",
            "engine rule (vertex +S, propagator -d_P, s_1 = +graph) coef": str(engine),
            "engine value": str(sp.simplify(engine * I_proper)) + " * g^2/(16 pi^2) int phi chi",
            "ratio article/engine": str(sp.simplify(article / engine))}


if __name__ == "__main__":
    res = {"T1 zero-dimensional Schwinger-Dyson": T1(), "T2 propagator sign": T2(), "T3 4d cut triangle": T3()}
    print(json.dumps(res, indent=1))
    (OUT / "toy_sign.json").write_text(json.dumps(res, indent=1) + "\n")
