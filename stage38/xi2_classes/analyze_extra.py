#!/usr/bin/env python3
"""Read out_extra_P4_P1p_P1pp.pkl: xi-symmetrize and report R_0, R_1 (and higher n-powers) of P4, P1', P1''.
Axes: one spinor axis per spinor external in the order given in run_extra.py, then the two xi axes (last two);
the external gluon V (P1', P1'') carries a 4d vector axis; the ghost c (P4) carries none."""
import pickle, sys
import numpy as np
import engine38 as E
from calib_m5_m6 import sym_xi

fn = sys.argv[1] if len(sys.argv) > 1 else "out_extra_P4_P1p_P1pp.pkl"
out = pickle.load(open(fn, "rb"))
for name, res in out.items():
    for pe, d in res.items():
        for k, arr in sorted(d.items()):
            nd = arr.ndim
            s = sym_xi(arr, [nd - 2, nd - 1])
            nz = sum(1 for i in np.ndindex(arr.shape) if arr[i])
            print(f"{name}: pexp {pe} n^{k}: shape {arr.shape}, nonzero before xi-sym {nz}, "
                  f"xi-symmetrized zero: {E.is_zero(s)}")
