#!/usr/bin/env python3
"""Stage 36 / ch3_2_3_5: a small operator algebra for tree-level matrix elements of candidate local operators in the
ENGINE conventions of lib36 (nabla = d + g[V,.] with colour F_abc, g = 1, d -> i p on every leg).

An adjoint-valued operator is a Python function  lab -> list of terms;  a term is (coef, colour, factors) with
colour a list of ('F', x, y, z) / ('d', x, y) over colour labels, and factors a list of dicts
    {t: 'lbN'|'L'|'Vp'|'Vm'|'c', i: component, d: [(sgn, adot), ...], lab: colour label}.
'lbN' adot is the article-normalized antichiral gaugino  lambdabar_N := -1/2 Q V_{+adot}  (engine Q);
'Vp'/'Vm' adot are V_{+adot}/V_{-adot};  d entries ('+', a) / ('-', a) are d_{+a}/d_{-a}.
Spinor raising: eps^{01} = +1, so X_{adot} Y^{adot} = X_0 Y_1 - X_1 Y_0 (the article's own sign drops out of every
identity checked here, each being bilinear in eps).
"""
import itertools
import numpy as np
import sympy as sp
import lib36 as L

I = sp.I
_cnt = itertools.count()


def fresh():
    return f"_u{next(_cnt)}"


# lambdabar_N,adot = -1/2 sigma^mu_{+adot} (Q V_mu),  Q V_mu = i Xi^T C gamma_mu Lambda
_QV = L.MD.QV_bar_spinor()                         # [mu][j]
LBN = [[L.q(-0.5 * sum(L.SIGN[mu][0, a] * _QV[mu][j] for mu in range(4))) for j in range(4)] for a in range(2)]

EPS = {(0, 1): 1, (1, 0): -1}


# ------------------------------------------------------------------------------------------------ elementary letters
def _letter(t, i):
    def f(lab):
        u = fresh()
        return [(1, [("d", lab, u)], [dict(t=t, i=i, d=[], lab=u)])]
    return f


def lbN(a):
    return _letter("lbN", a)


def Vp(a):
    return _letter("Vp", a)


def Vm(a):
    return _letter("Vm", a)


def ghost():
    return _letter("c", 0)


def Lraw(i):
    return _letter("L", i)


def Ldd(i):
    """antifield Lambda^dd_i (engine index; i = 1 is the antifield of lambda_-)"""
    return _letter("Ld", i)


# ------------------------------------------------------------------------------------------------ algebra
def scale(op, c):
    return lambda lab: [(c * k, col, fs) for (k, col, fs) in op(lab)]


def add(*ops):
    return lambda lab: [t for o in ops for t in o(lab)]


def d(op, sgn, a):
    """partial_{sgn a} by Leibniz"""
    def f(lab):
        out = []
        for (k, col, fs) in op(lab):
            for i in range(len(fs)):
                fs2 = [dict(x) for x in fs]
                fs2[i]["d"] = list(fs2[i]["d"]) + [(sgn, a)]
                out.append((k, col, fs2))
        return out
    return f


def bracket(A, Bop):
    """[A, B]^lab = F_{lab y z} A^y B^z  (engine Lie bracket, g = 1)"""
    def f(lab):
        y, z = fresh(), fresh()
        out = []
        for (k1, c1, f1) in A(y):
            for (k2, c2, f2) in Bop(z):
                out.append((k1 * k2, [("F", lab, y, z)] + c1 + c2, f1 + f2))
        return out
    return f


def nabla(op, sgn, a, g=1):
    """covariant derivative (adjoint): d op + g [V_{sgn a}, op]"""
    Vc = Vp(a) if sgn == "+" else Vm(a)
    return add(d(op, sgn, a), scale(bracket(Vc, op), g))


def contract(A, Bop):
    """scalar  A^x B^x  (kappa -> delta)"""
    def f(_lab=None):
        x = fresh()
        out = []
        for (k1, c1, f1) in A(x):
            for (k2, c2, f2) in Bop(x):
                out.append((k1 * k2, c1 + c2, f1 + f2))
        return out
    return f


def eps_sum(fn):
    """sum_{a,b} eps^{ab} fn(a, b) for scalar-valued fn (returns term lists)"""
    def f(lab=None):
        out = []
        for (a, b), e in EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in fn(a, b)(lab)]
        return out
    return f


def times(A, Bop):
    """product of two operators sharing the same free label? -> use for scalar x adjoint"""
    def f(lab):
        out = []
        for (k1, c1, f1) in A(None):
            for (k2, c2, f2) in Bop(lab):
                out.append((k1 * k2, c1 + c2, f1 + f2))
        return out
    return f


def with_colour(op, colour, labels):
    """attach an explicit colour tensor to a product of letters: op(labels) -> scalar"""
    return op


# ------------------------------------------------------------------------------------------------ matrix elements
def factor_value(fc, j):
    leg = L.LEGS[j]
    t = fc["t"]
    if t == "lbN":
        v = sum(LBN[fc["i"]][k] * leg["L"][k] for k in range(4))
    elif t == "L":
        v = leg["L"][fc["i"]]
    elif t == "Vp":
        v = leg["V"][fc["i"]]
    elif t == "Vm":
        v = leg["V"][2 + fc["i"]]
    elif t == "c":
        v = leg["c"]
    elif t == "Ld":
        v = leg["Ld"][fc["i"]]
    else:
        raise ValueError(t)
    for (sgn, a) in fc["d"]:
        v = v * I * leg["p"][a if sgn == "+" else 2 + a]
    return v


FTYPE = {"lbN": "L", "L": "L", "Vp": "V", "Vm": "V", "c": "c", "Ld": "Ld"}
ODD = {"L": True, "V": False, "c": True, "Ld": False}


def matrix_element(terms, ext):
    """terms (scalar operator) and external legs [(type, j, colour name)] -> {ck: expr}"""
    out = {}
    n = len(ext)
    for (k, col, fs) in terms:
        if len(fs) != n:
            continue
        for perm in itertools.permutations(range(n)):
            # factor i -> leg perm[i]
            if any(FTYPE[fs[i]["t"]] != ext[perm[i]][0] for i in range(n)):
                continue
            ferm_legs = [perm[i] for i in range(n) if ODD[FTYPE[fs[i]["t"]]]]
            inv = sum(1 for x in range(len(ferm_legs)) for y in range(x + 1, len(ferm_legs)) if ferm_legs[x] > ferm_legs[y])
            sgn = -1 if inv % 2 else 1
            val = sgn * k
            for i in range(n):
                val *= factor_value(fs[i], perm[i])
            names = {fs[i]["lab"]: ext[perm[i]][2] for i in range(n)}
            Fs, ds = [], []
            for c in col:
                if c[0] == "F":
                    Fs.append(tuple(names.get(x, x) for x in c[1:]))
                else:
                    ds.append(tuple(names.get(x, x) for x in c[1:]))
            # a factor whose label is a fixed external-operator name (e.g. 'A') gets a delta to its leg
            ck = (tuple(Fs), tuple(ds))
            out[ck] = sp.expand(out.get(ck, 0) + val)
    return {c: e for c, e in out.items() if e != 0}


def me(op, ext, lab=None):
    return matrix_element(op(lab), ext)


# ------------------------------------------------------------------------------------------------ standard objects
def fN(g=1):
    """article-normalized self-dual curvature f_N = d_{+0}V_{+1} - d_{+1}V_{+0} + g[V_{+0}, V_{+1}]"""
    return add(d(Vp(1), "+", 0), scale(d(Vp(0), "+", 1), -1), scale(bracket(Vp(0), Vp(1)), g))


def Elam(g=1):
    """lambda_- EOM  E = nabla_{+adot} lambdabar_N^adot = sum eps^{ab} nabla_{+a} lambdabar_{N,b}"""
    return add(nabla(lbN(1), "+", 0, g), scale(nabla(lbN(0), "+", 1, g), -1))


def raise_contract(X, Y):
    """X_{adot} Y^{adot} for adjoint-valued families X(a), Y(a) contracted in colour:  sum eps^{ab} X_a^x Y_b^x"""
    def f(_lab=None):
        out = []
        for (a, b), e in EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in contract(X(a), Y(b))()]
        return out
    return f


# ------------------------------------------------------------------------------------------------ open-colour pairs
def pair(X, Y, colour_fn):
    """scalar  T_{..}(x, y) X^x Y^y  with an explicit colour tensor colour_fn(x, y) -> list of colour entries"""
    def f(_lab=None):
        x, y = fresh(), fresh()
        out = []
        for (k1, c1, f1) in X(x):
            for (k2, c2, f2) in Y(y):
                out.append((k1 * k2, colour_fn(x, y) + c1 + c2, f1 + f2))
        return out
    return f


def eps_pair(Xa, Yb, colour_fn):
    """sum_{ab} eps^{ab} T(x,y) X_a^x Y_b^y"""
    def f(_lab=None):
        out = []
        for (a, b), e in EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in pair(Xa(a), Yb(b), colour_fn)()]
        return out
    return f


def triple(X, Y, Z, colour_fn):
    def f(_lab=None):
        x, y, z = fresh(), fresh(), fresh()
        out = []
        for (k1, c1, f1) in X(x):
            for (k2, c2, f2) in Y(y):
                for (k3, c3, f3) in Z(z):
                    out.append((k1 * k2 * k3, colour_fn(x, y, z) + c1 + c2 + c3, f1 + f2 + f3))
        return out
    return f


# open-colour two-leg tensors (free operator colours A, B; x = first factor, y = second factor)
def COL2():
    def c1(x, y): return [("d", "A", x), ("d", "B", y)]
    def c2(x, y): return [("d", "A", y), ("d", "B", x)]
    def c3(x, y): return [("d", "A", "B"), ("d", x, y)]
    def c4(x, y):
        u = fresh(); return [("F", "A", x, u), ("F", u, "B", y)]
    def c5(x, y):
        u = fresh(); return [("F", "A", y, u), ("F", u, "B", x)]
    return [("dAx dBy", c1), ("dAy dBx", c2), ("dAB dxy", c3), ("F_Axu F_uBy", c4), ("F_Ayu F_uBx", c5)]
