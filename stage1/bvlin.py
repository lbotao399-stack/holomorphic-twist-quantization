"""Minimal graded-commutative engine for *free* BV theories on flat R^4.

Two-mode truncation: every field is evaluated on Phi(x) = X e^{iqx} + Y e^{-iqx},
the action is the zero-momentum part per unit volume.  Generators are the mode
amplitudes X_A, Y_A of fields and XS_A, YS_A of antifields.  The BV pairing
int Phi^+_A Phi^A = XS_A Y_A + YS_A X_A makes (X_A, YS_A) and (Y_A, XS_A)
conjugate pairs.  Everything needed for a free theory is a linear or a
quadratic form in the generators, with coefficients polynomial in q.

Antibracket (right/left derivatives, fields of either parity):
    (F,G) = d_r F/d Phi^A  d_l G/d Phi^+_A  -  d_r F/d Phi^+_A  d_l G/d Phi^A
"""
import sympy as sp

q1, q2, q3, q4 = Q = sp.symbols("q1 q2 q3 q4")
I = sp.I


class Alg:
    def __init__(self):
        self.names, self.par, self.conj = [], [], {}

    def gen(self, name, parity):
        self.names.append(name)
        self.par.append(parity % 2)
        return len(self.names) - 1

    # ---------- linear forms: {i: c}, quadratic forms: {(i,j): c}, i<=j ----------
    @staticmethod
    def ladd(*forms):
        out = {}
        for f in forms:
            for k, c in f.items():
                out[k] = out.get(k, 0) + c
        return {k: sp.expand(c) for k, c in out.items() if sp.expand(c) != 0}

    @staticmethod
    def lscale(c, f):
        return {k: sp.expand(c * v) for k, v in f.items() if sp.expand(c * v) != 0}

    @staticmethod
    def qadd(*forms):
        out = {}
        for f in forms:
            for k, c in f.items():
                out[k] = out.get(k, 0) + c
        return {k: sp.expand(c) for k, c in out.items() if sp.expand(c) != 0}

    @staticmethod
    def qscale(c, f):
        return {k: sp.expand(c * v) for k, v in f.items() if sp.expand(c * v) != 0}

    def mul(self, a, b):
        """ordered product of two linear forms -> quadratic form"""
        out = {}
        for i, ci in a.items():
            for j, cj in b.items():
                c = ci * cj
                if i == j:
                    if self.par[i]:
                        continue
                    key = (i, i)
                elif i < j:
                    key = (i, j)
                else:
                    key = (j, i)
                    if self.par[i] and self.par[j]:
                        c = -c
                out[key] = out.get(key, 0) + c
        return {k: sp.expand(c) for k, c in out.items() if sp.expand(c) != 0}

    def dl(self, F, g):
        """left derivative of a quadratic form w.r.t. generator g -> linear form"""
        out = {}
        for (i, j), c in F.items():
            if i == j:
                if g == i:
                    out[i] = out.get(i, 0) + 2 * c
                continue
            if g == i:
                out[j] = out.get(j, 0) + c
            if g == j:
                s = -1 if (self.par[i] and self.par[j]) else 1
                out[i] = out.get(i, 0) + s * c
        return {k: sp.expand(c) for k, c in out.items() if sp.expand(c) != 0}

    def dr(self, F, g):
        """right derivative of a quadratic form w.r.t. generator g -> linear form"""
        out = {}
        for (i, j), c in F.items():
            if i == j:
                if g == i:
                    out[i] = out.get(i, 0) + 2 * c
                continue
            if g == j:
                out[i] = out.get(i, 0) + c
            if g == i:
                s = -1 if (self.par[i] and self.par[j]) else 1
                out[j] = out.get(j, 0) + s * c
        return {k: sp.expand(c) for k, c in out.items() if sp.expand(c) != 0}

    def pair(self, field_gen, antifield_gen):
        self.conj[field_gen] = antifield_gen

    def bracket(self, F, G):
        """(F,G) for two quadratic forms -> quadratic form"""
        out = {}
        for f, a in self.conj.items():
            t1 = self.mul(self.dr(F, f), self.dl(G, a))
            t2 = self.mul(self.dr(F, a), self.dl(G, f))
            out = self.qadd(out, t1, self.qscale(-1, t2))
        return out

    def D(self, S, g):
        """(S, z_g) for a generator z_g -> linear form"""
        out = {}
        for f, a in self.conj.items():
            if g == a:      # d_l z/d Phi^+ = 1
                out = self.ladd(out, self.dr(S, f))
            if g == f:      # d_l z/d Phi = 1
                out = self.ladd(out, self.lscale(-1, self.dr(S, a)))
        return out

    def substitute(self, F, sub):
        """replace generators by linear forms inside a quadratic form"""
        out = {}
        for (i, j), c in F.items():
            a = sub.get(i, {i: 1})
            b = sub.get(j, {j: 1})
            out = self.qadd(out, self.qscale(c, self.mul(a, b)))
        return out

    def show(self, form):
        if not form:
            return "0"
        parts = []
        for k, c in form.items():
            nm = self.names[k] if isinstance(k, int) else self.names[k[0]] + "*" + self.names[k[1]]
            parts.append(f"({c})*{nm}")
        return " + ".join(parts)


class Fld:
    """A (possibly composite, linear) field: X-mode and Y-mode linear forms."""

    def __init__(self, x=None, y=None):
        self.x, self.y = dict(x or {}), dict(y or {})

    def __add__(self, o):
        return Fld(Alg.ladd(self.x, o.x), Alg.ladd(self.y, o.y))

    def __sub__(self, o):
        return self + (-1) * o

    def __rmul__(self, c):
        return Fld(Alg.lscale(c, self.x), Alg.lscale(c, self.y))

    def d(self, mu):
        """partial_mu : +i q_mu on the X mode, -i q_mu on the Y mode"""
        return Fld(Alg.lscale(I * Q[mu], self.x), Alg.lscale(-I * Q[mu], self.y))


ZERO = Fld()


def new_field(alg, name, parity):
    """create a field and its antifield; returns (Fld field, Fld antifield, ids)"""
    x = alg.gen(name, parity)
    y = alg.gen(name + "~", parity)
    xs = alg.gen(name + "^+", parity + 1)
    ys = alg.gen(name + "^+~", parity + 1)
    alg.pair(x, ys)
    alg.pair(y, xs)
    return Fld({x: 1}, {y: 1}), Fld({xs: 1}, {ys: 1}), (x, y, xs, ys)


def lag(alg, a, b):
    """zero-momentum part of the product a(x) b(x)"""
    return alg.qadd(alg.mul(a.x, b.y), alg.mul(a.y, b.x))


# ---------------- two-component Euclidean spinor algebra ----------------
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -I], [I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])
one = sp.eye(2)
SIG = [s1, s2, s3, I * one]          # sigma^mu  : dotted -> undotted
SIGB = [-s1, -s2, -s3, I * one]      # sigmabar^mu : undotted -> dotted
EPS = sp.Matrix([[0, 1], [-1, 0]])


def sig2(mu, nu):
    """sigma^{mu nu} acting on undotted spinors"""
    return (SIG[mu] * SIGB[nu] - SIG[nu] * SIGB[mu]) / 4


def mat_on(Mx, spinor):
    """2x2 numeric matrix acting on a spinor of Fld"""
    out = []
    for a in range(2):
        acc = ZERO
        for b in range(2):
            if Mx[a, b] != 0:
                acc = acc + Mx[a, b] * spinor[b]
        out.append(acc)
    return out


def num_dot(u, spinor):
    """u^T eps spinor for a commuting numeric spinor u -> Fld"""
    row = (sp.Matrix(u).T * EPS)
    acc = ZERO
    for b in range(2):
        if row[0, b] != 0:
            acc = acc + row[0, b] * spinor[b]
    return acc


def lag_eps(alg, sa, sb):
    """zero-momentum part of sa^T eps sb for two spinor fields"""
    out = {}
    for a in range(2):
        for b in range(2):
            if EPS[a, b] != 0:
                out = alg.qadd(out, alg.qscale(EPS[a, b], lag(alg, sa[a], sb[b])))
    return out
