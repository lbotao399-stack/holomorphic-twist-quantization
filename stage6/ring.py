"""Polynomial coefficients (in momentum components) for the exact engine."""
import sys, os
HERE6 = os.path.dirname(os.path.abspath(__file__))
for sub in ("stage1", "stage2", "stage3", "stage4"):
    sys.path.insert(0, os.path.join(HERE6, "..", sub))
from fractions import Fraction as Fr
import sympy as sp
from superpoly import GQ, gq, Space

NV = 12
BASE = sp.symbols("q0:4 b0:4 c0:4")          # loop momentum q, external momenta b = p_B, c = p_C


class Poly:
    is_ring = True
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {e: c for e, c in (t or {}).items() if c}

    @staticmethod
    def const(c):
        return Poly({(0,) * NV: gq(c)})

    @staticmethod
    def var(i):
        e = [0] * NV; e[i] = 1
        return Poly({tuple(e): gq(1)})

    def _co(self, o):
        return o if isinstance(o, Poly) else Poly.const(o)

    def __add__(s, o):
        o = s._co(o); out = dict(s.t)
        for e, c in o.t.items():
            out[e] = out[e] + c if e in out else c
        return Poly(out)
    __radd__ = __add__

    def __neg__(s):
        return Poly({e: -c for e, c in s.t.items()})

    def __sub__(s, o):
        return s + (-s._co(o))

    def __rsub__(s, o):
        return s._co(o) - s

    def __mul__(s, o):
        if isinstance(o, (int, Fr, GQ)):
            o = gq(o)
            return Poly({e: c * o for e, c in s.t.items()})
        if not isinstance(o, Poly):
            return NotImplemented
        out = {}
        for e1, c1 in s.t.items():
            for e2, c2 in o.t.items():
                e = tuple(x + y for x, y in zip(e1, e2))
                v = c1 * c2
                out[e] = out[e] + v if e in out else v
        return Poly(out)
    __rmul__ = __mul__

    def __bool__(s):
        return bool(s.t)

    def __eq__(s, o):
        return not (s - s._co(o)).t

    def __repr__(s):
        return repr(s.sym())

    def sym(s):
        out = 0
        for e, c in s.t.items():
            mon = sp.Integer(1)
            for v, k in zip(BASE, e):
                mon *= v**k
            out += (sp.Rational(c.re.numerator, c.re.denominator) + sp.I * sp.Rational(c.im.numerator, c.im.denominator)) * mon
        return sp.expand(out)


def from_sym(expr):
    """sympy polynomial in BASE with Gaussian-rational coefficients -> Poly"""
    expr = sp.expand(expr)
    if expr == 0:
        return Poly()
    P = sp.Poly(expr, *BASE)
    return Poly({tuple(int(k) for k in e): gq(sp.nsimplify(c)) for e, c in P.terms()})


def matrix_at(Mx, subs):
    """sympy matrix -> column-wise dict of Poly after substituting momentum symbols"""
    Mn = Mx.subs(subs, simultaneous=True)
    cols = {}
    for j in range(Mn.shape[1]):
        col = {}
        for i in range(Mn.shape[0]):
            if Mn[i, j] != 0:
                pv = from_sym(Mn[i, j])
                if pv:
                    col[i] = pv
        cols[j] = col
    return cols
