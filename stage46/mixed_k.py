"""K_1 on W_1 and W_2 by the frame-Psi W2 defect engine.  Outputs only stdout."""
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

src = Path(__file__).resolve().parents[1]/'n4'/'engine_w2'/'src.nosync'
sys.path.insert(0, str(src))
os.chdir(src)
import w2s5_tw2 as T
import w2s4_K1tw as B

import tempfile
cache_dir = tempfile.TemporaryDirectory()
T.H.E._CACHE_FILE = os.path.join(cache_dir.name, 'blocks_cache.pkl')
T.H._BLKFILE = os.path.join(cache_dir.name, 'blocks56.pkl')
T.HO.setup()
B.patch()
d = ('Kv', tuple(B.BV))
assert B.BV @ T.NV == 1
cache = {}
# First N test momenta are a Vandermonde system. The last point is noncollinear.
points = [(np.array([i, 0, 0, 0]), np.array([1, 1j, 0, 0])) for i in (1, -1)]
extra = (np.array([1, 2, 1, 0]), np.array([1, 0, 1j, 0]))
for N in (1, 2):
    basis = [[T.Zk(j), T.Pk(N-1-j)] for j in range(N)]
    cols = []
    for k in range(N+1):
        op = T.covariant_mixed_op(k, N-k)
        A, Y = [], []
        for p, q in points[:N] + [extra]:
            legs = [('AW', T.eZ, p), ('lamP', T.S11.onshell_u(q), q)]
            assert q @ q == 0 and T.S11.lol('psi', q) != 0
            row = [T.symc(T.CO.trace_on_legs(word, legs)) for word in basis]
            a, b = T.CO.planar_on_legs(op, legs, d, cache=cache)
            pair = T.symv(T.V.vadd(a, T.V.vscale(b, (Fraction(-1), Fraction(0)))))
            line = (8*k*row[k-1] if k else 0) + (16*(N-k)*row[k] if k<N else 0)
            A.append(row)
            Y.append(pair+line)
            print(N, k, row, 'pair', pair, 'line', line, flush=True)
        x = sp.expand(sp.Matrix(A[:-1]).inv()*sp.Matrix(Y[:-1]))
        assert sp.expand(sp.Matrix(A)*x - sp.Matrix(Y)).is_zero_matrix
        cols.append(x)
    print('W', N, 'K1', sp.Matrix.hstack(*cols).tolist(), flush=True)
