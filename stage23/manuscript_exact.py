"""Exact Q(i,sqrt(2))[q_0,...,q_3,p_0,...,p_3,g,y,ybar] arithmetic.

The square root is represented by a pair a+b*sqrt(2), where a and b use the
repository's existing Gaussian-rational polynomial ring.  Multiplication uses
sqrt(2)^2=2 exactly.  No field rescaling, floating point, or fitted coefficients
enter this extension.  Existing BV algebra routines accept it via is_ring.
"""
from fractions import Fraction
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage6"))
from ring import Poly, BASE, from_sym as gaussian_polynomial
from superpoly import GQ


class Exact:
    is_ring = True
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Poly) else Poly.const(a)
        self.b = b if isinstance(b, Poly) else Poly.const(b)

    @staticmethod
    def const(value):
        if isinstance(value, Exact):
            return value
        if isinstance(value, (Poly, GQ, int, Fraction)):
            return Exact(value)
        value = sp.expand(value)
        a = sp.expand(value.subs(sp.sqrt(2), 0))
        b = sp.expand((value - a) / sp.sqrt(2))
        # gaussian_polynomial rejects any remaining irrational coefficient.
        answer = Exact(gaussian_polynomial(a), gaussian_polynomial(b))
        assert sp.expand(answer.sym() - value) == 0
        return answer

    @staticmethod
    def var(index):
        return Exact(Poly.var(index))

    def __add__(self, other):
        other = self.const(other)
        return Exact(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Exact(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-self.const(other))

    def __rsub__(self, other):
        return self.const(other) - self

    def __mul__(self, other):
        if not isinstance(other, (Exact, Poly, GQ, int, Fraction, sp.Basic)):
            return NotImplemented
        other = self.const(other)
        return Exact(self.a * other.a + 2 * self.b * other.b,
                     self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def __bool__(self):
        return bool(self.a) or bool(self.b)

    def __eq__(self, other):
        return not (self - other)

    def sym(self):
        return sp.expand(self.a.sym() + sp.sqrt(2) * self.b.sym())

    def __repr__(self):
        return str(self.sym())

    @property
    def coefficient_terms(self):
        return len(self.a.t) + len(self.b.t)


def matrix_at(matrix, substitutions):
    """Column-wise exact matrix on one physical Fourier mode."""
    matrix = matrix.subs(substitutions, simultaneous=True)
    return {j: {i: Exact.const(matrix[i, j]) for i in range(matrix.rows)
                if matrix[i, j] != 0} for j in range(matrix.cols)}


def arithmetic_checks():
    sqrt2 = Exact.const(sp.sqrt(2))
    imaginary = Exact.const(sp.I)
    q, p = Exact.var(0), Exact.var(4)
    assert sqrt2 * sqrt2 == 2
    assert imaginary * imaginary == -1
    assert (q + sqrt2 * p) * (q - sqrt2 * p) == q * q - 2 * p * p
    assert Exact.const((1 + sp.I) / sp.sqrt(2)) * sqrt2 == 1 + sp.I
    return {"sqrt2_squared": True, "i_squared": True,
            "quadratic_field_polynomial_identity": True,
            "exact_reciprocal_sqrt2": True}
