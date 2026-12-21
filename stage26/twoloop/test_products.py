"""Integer differential test of the filtered tensor product and 64-bit fallback."""
from collections import defaultdict
from itertools import product

import numpy as np
import eng2


def dense(A, B, emax, threshold, last, parity):
    coeff = defaultdict(int)
    for (ka, x), (kb, y) in product(zip(*A), zip(*B)):
        k = ka + kb
        if k[11:].sum() > emax or (last and k[11:].sum() != emax):
            continue
        if threshold is not None and k[3:7].sum() - 2 * (k[0] + k[1]) < threshold:
            continue
        if parity == 'inner' and any(k[3:7] % 2):
            continue
        if parity == 'joint' and not eng2.TwoLoop.bar_pairs2(k[3:11].tolist()):
            continue
        if parity == 'separate' and not eng2.TwoLoop.bar_pairs_sep(k[3:11].tolist()):
            continue
        coeff[tuple(k)] += x * y
    return {k:v for k, v in coeff.items() if np.any(v)}


def check(A, B, *args):
    expected = dense(A, B, *args)
    result = eng2.vmul(A, B, bounds=args[:3], parity=args[3])
    if not expected:
        assert result is None
        return 0
    keys, vals = result
    assert [tuple(k) for k in keys] == sorted(expected)
    assert all(np.array_equal(v, expected[tuple(k)]) for k, v in zip(keys, vals))
    return len(expected)


def main():
    rng = np.random.default_rng(26)
    total = cases = 0
    for width in (12, 13, 15):
        for large in (False, True):
            for _ in range(4):
                def factor(n, shape):
                    K = rng.integers(0, 3, (n,width))
                    K[:, 3:11] *= rng.integers(0, 2, (n, 8))
                    if large:
                        K[:,0] *= 8
                    V = rng.integers(-2,3,(n,*shape)) + 1j*rng.integers(-2,3,(n,*shape))
                    K[:3] = K[3]
                    V[0] = -V[1]
                    return K, V
                A, B = factor(24, (2,2)), factor(16, ())
                for opts in product((0,4), (None,-4,0), (False,True), (None, 'joint','separate','inner')):
                    total += check(A, B, *opts)
                    cases += 1
    # Digits 0 and 1 of a base-32, width-15 key can be lost modulo 2^64.
    A = np.zeros((3,15),np.int64)
    A[1,0] = A[2,1] = 1
    assert len(set(eng2._enc(A))) == 1
    assert check((A,np.arange(1,4)), (A[:1],np.ones(1)), 0,None,True,None) == 3
    print('dense comparisons', cases, 'nonzero coefficient arrays',total,
          'distinct keys with the same packed code',3)


if __name__ == '__main__':
    main()
