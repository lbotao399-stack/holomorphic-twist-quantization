"""Complex matrix-vector products with a separate, blocked real check.

The historic inputs have ordinary double precision. Keep the incoming column
order. Do not use the BLAS matrix-vector path in either contraction.
"""

import numpy as np


def matvec(A, x):
    A, x = np.asarray(A), np.asarray(x)
    if A.ndim != 2 or x.ndim != 1 or A.shape[1] != x.size:
        raise ValueError((A.shape, x.shape))
    if not np.isfinite(x).all():
        raise ArithmeticError("nonfinite vector")
    with np.errstate(invalid="raise", divide="raise", over="raise"):
        value = np.einsum("ij,j->i", A, x, optimize=False)
        if not np.isfinite(value).all():
            raise ArithmeticError("nonfinite contraction")
        width = max(1, x.size)
        batch = max(1, 65536 // width)
        for start in range(0, A.shape[0], batch):
            block = A[start : start + batch]
            if not np.isfinite(block).all():
                raise ArithmeticError("nonfinite matrix")
            real = (block.real * x.real - block.imag * x.imag).sum(axis=1)
            imag = (block.real * x.imag + block.imag * x.real).sum(axis=1)
            weight = (np.abs(block) * np.abs(x)).sum(axis=1)
            limit = 32 * width * np.finfo(value.real.dtype).eps * weight
            actual = value[start : start + batch]
            if (
                not np.isfinite(real).all()
                or not np.isfinite(imag).all()
                or not np.isfinite(limit).all()
                or (np.abs(actual.real - real) > limit).any()
                or (np.abs(actual.imag - imag) > limit).any()
            ):
                raise ArithmeticError(("component check", start, A.shape))
    return value
