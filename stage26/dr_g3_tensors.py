#!/usr/bin/env python3
"""Exact Gaussian-rational tensors with checked integer contractions.

Each tensor is (real + i*imaginary)/denominator, with integer arrays.
Before every machine-integer arithmetic operation a Python-integer bound
proves that every product and every partial sum is strictly below 2**62.
Thus no integer overflow or floating arithmetic enters a graph coefficient.
The final dimensional polynomial is handled separately in QQ(i)[n].
"""
from math import lcm, prod
import numpy as np
import sympy as sp
from sympy.polys.domains import QQ_I

LIMIT = 2**62
MAX_CHECKED_BOUND = 0
CHECKED_OPERATIONS = 0


def bound(value):
    global MAX_CHECKED_BOUND, CHECKED_OPERATIONS
    value = int(value)
    assert 0 <= value < LIMIT, ("exact integer range exhausted", value)
    MAX_CHECKED_BOUND = max(MAX_CHECKED_BOUND, value)
    CHECKED_OPERATIONS += 1


def scalar_parts(value):
    if isinstance(value, QQ_I.dtype):
        real, imaginary = value.x, value.y
        den = lcm(int(real.denominator), int(imaginary.denominator))
        return (int(real.numerator) * (den // int(real.denominator)),
                int(imaginary.numerator) * (den // int(imaginary.denominator)),
                den)
    expression = sp.sympify(value)
    assert not expression.atoms(sp.Float), expression
    real, imaginary = expression.as_real_imag()
    assert real.is_Rational and imaginary.is_Rational, expression
    den = lcm(int(real.q), int(imaginary.q))
    return int(real.p) * (den // int(real.q)), int(imaginary.p) * (den // int(imaginary.q)), den


class Tensor:
    __array_priority__ = 10000

    def __init__(self, real, imaginary, denominator=1):
        assert isinstance(denominator, int) and denominator > 0
        def storage(values):
            raw = np.asarray(values)
            if raw.dtype.kind in "iu":
                maximum = max(abs(int(np.min(raw, initial=0))),
                              abs(int(np.max(raw, initial=0))))
            else:
                assert raw.dtype.kind == "O", raw.dtype
                assert all(isinstance(value, (int, np.integer))
                           for value in raw.flat)
                maximum = max((abs(int(value)) for value in raw.flat), default=0)
            # Check in Python integers BEFORE a signed dtype conversion or
            # machine abs can wrap (in particular for -2**63 and uint64).
            bound(maximum)
            return raw.astype(np.int64, copy=False), maximum

        self.real, real_maximum = storage(real)
        self.imaginary, imaginary_maximum = storage(imaginary)
        assert self.real.shape == self.imaginary.shape
        self.denominator = denominator
        self._maximum = max(real_maximum, imaginary_maximum)
        bound(self._maximum)

    @classmethod
    def from_values(cls, values):
        if isinstance(values, cls):
            return values
        raw = np.asarray(values, dtype=object)
        entries = [scalar_parts(value) for value in raw.flat]
        den = lcm(*(value[2] for value in entries))
        re = [a * (den // q) for a, b, q in entries]
        im = [b * (den // q) for a, b, q in entries]
        bound(max(map(abs, re + im), default=0))
        return cls(np.array(re, dtype=np.int64).reshape(raw.shape),
                   np.array(im, dtype=np.int64).reshape(raw.shape), den)

    @classmethod
    def zeros(cls, shape):
        return cls(np.zeros(shape, dtype=np.int64),
                   np.zeros(shape, dtype=np.int64))

    @property
    def shape(self):
        return self.real.shape

    @property
    def ndim(self):
        return self.real.ndim

    @property
    def is_zero(self):
        return self._maximum == 0

    def __getitem__(self, index):
        a, b = self.real[index], self.imaginary[index]
        if np.ndim(a):
            return Tensor(a, b, self.denominator)
        return QQ_I.from_sympy((sp.Integer(int(a)) + sp.I * int(b)) / self.denominator)

    def __setitem__(self, index, value):
        # Only used when constructing basis/momentum tensors.
        a, b, q = scalar_parts(value)
        common = lcm(self.denominator, q)
        multiplier = common // self.denominator
        bound(max(self._maximum * multiplier, abs(a) * (common // q),
                  abs(b) * (common // q)))
        if multiplier != 1:
            self.real = self.real * multiplier
            self.imaginary = self.imaginary * multiplier
        self.real[index] = a * (common // q)
        self.imaginary[index] = b * (common // q)
        self.denominator = common
        self._maximum = max(abs(int(np.min(self.real, initial=0))),
                            abs(int(np.max(self.real, initial=0))),
                            abs(int(np.min(self.imaginary, initial=0))),
                            abs(int(np.max(self.imaginary, initial=0))))

    def objects(self):
        result = np.empty(self.shape, dtype=object)
        for index in np.ndindex(self.shape):
            result[index] = self[index]
        return result

    def __array__(self, dtype=None, copy=None):
        assert dtype is None or np.dtype(dtype) == np.dtype(object), dtype
        return self.objects()

    def __array_function__(self, func, types, args, kwargs):
        if func is np.transpose:
            value = args[0]
            axes = args[1] if len(args) > 1 else kwargs.get("axes")
            return Tensor(np.transpose(value.real, axes),
                          np.transpose(value.imaginary, axes), value.denominator)
        return NotImplemented

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        if ufunc is np.multiply and method == "outer" and not kwargs:
            left, right = (Tensor.from_values(value) for value in inputs)
            return left.contract(right, (), ())
        return NotImplemented

    def __add__(self, other):
        if not isinstance(other, Tensor):
            if other == 0:
                return self
            other = Tensor.from_values(other)
        assert self.shape == other.shape
        den = lcm(self.denominator, other.denominator)
        left = den // self.denominator
        right = den // other.denominator
        bound(self._maximum * left + other._maximum * right)
        return Tensor(self.real * left + other.real * right,
                      self.imaginary * left + other.imaginary * right, den)

    __radd__ = __add__

    def __neg__(self):
        return Tensor(-self.real, -self.imaginary, self.denominator)

    def __mul__(self, scalar):
        a, b, den = scalar_parts(scalar)
        bound(self._maximum * (abs(a) + abs(b)))
        return Tensor(self.real * a - self.imaginary * b,
                      self.real * b + self.imaginary * a,
                      self.denominator * den)

    __rmul__ = __mul__

    def contract(self, other, left_axes, right_axes):
        assert len(left_axes) == len(right_axes)
        assert all(self.shape[a] == other.shape[b]
                   for a, b in zip(left_axes, right_axes))
        summands = prod(self.shape[a] for a in left_axes)
        # Each real/imaginary output is a sum of 2*summands integer products.
        # This bounds every multiplication, partial dot-product sum and
        # final real/imaginary combination before NumPy is called.
        bound(2 * summands * self._maximum * other._maximum)
        axes = (left_axes, right_axes)
        real = np.tensordot(self.real, other.real, axes=axes) - np.tensordot(
            self.imaginary, other.imaginary, axes=axes)
        imaginary = np.tensordot(self.real, other.imaginary, axes=axes) + np.tensordot(
            self.imaginary, other.real, axes=axes)
        return Tensor(real, imaginary, self.denominator * other.denominator)


def validation():
    """Compare the integer kernel with independently evaluated QQ(i) arrays."""
    from itertools import product
    checks = []
    cases = [((), (), (), ()), ((4,), (), (), ()),
             ((4,), (4,), (0,), (0,)),
             ((4, 4), (4, 4), (1,), (0,)),
             ((4, 4, 4), (4, 4), (0, 2), (1, 0)),
             ((4, 4), (4, 4, 4), (0,), (1,)),
             ((4, 4), (4, 4), (), ())]
    for ls, rs, ia, ib in cases:
        for seed in range(5):
            left = np.zeros(ls, dtype=object)
            right = np.zeros(rs, dtype=object)
            for index in np.ndindex(ls):
                v = (sum((j+1)*x for j,x in enumerate(index)) + seed) % 5
                left[index] = sp.Rational(v-2, 2) + sp.I * sp.Rational(seed % 3, 4)
            for index in np.ndindex(rs):
                v = (sum((j+2)*x for j,x in enumerate(index)) + seed) % 7
                right[index] = sp.Rational(v-3, 8) - sp.I * sp.Rational(seed % 2, 2)
            a, b = Tensor.from_values(left), Tensor.from_values(right)
            expected = np.tensordot(a.objects(), b.objects(), axes=(ia, ib))
            actual = a.contract(b, ia, ib).objects()
            checks.append(bool(np.array_equal(expected, actual)))
    for seed in range(5):
        a = Tensor.from_values([[sp.Rational(1, 2), sp.I / 4], [0, seed]])
        b = Tensor.from_values([[sp.I / 8, 0], [sp.Rational(seed, 4), 1]])
        checks.append(bool(np.array_equal((a+b).objects(), a.objects()+b.objects())))
        coefficient = sp.Rational(seed, 2) - sp.I / 8
        checks.append(bool(np.array_equal((a*coefficient).objects(),
                                         a.objects()*QQ_I.from_sympy(coefficient))))
    assert all(checks)
    try:
        bound(LIMIT)
    except AssertionError:
        rejected_overflow = True
    else:
        rejected_overflow = False
    assert rejected_overflow
    rejected_constructor_controls = []
    for unsafe in (np.array([-2**63], dtype=np.int64),
                   np.array([2**64-1], dtype=np.uint64),
                   np.array([2**100], dtype=object)):
        try:
            Tensor(unsafe, np.array([0], dtype=np.int64))
        except AssertionError:
            rejected_constructor_controls.append(True)
        else:
            rejected_constructor_controls.append(False)
    assert all(rejected_constructor_controls)
    return {"exact_kernel_checks": len(checks), "all_passed": all(checks),
            "overflow_negative_control_rejected": rejected_overflow,
            "constructor_range_negative_controls_rejected": rejected_constructor_controls,
            "largest_checked_integer_bound": MAX_CHECKED_BOUND,
            "range_limit_exclusive": LIMIT,
            "machine_floating_arithmetic": False}


if __name__ == "__main__":
    import json
    from pathlib import Path
    report = validation()
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))
