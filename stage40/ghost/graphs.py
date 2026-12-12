#!/usr/bin/env python3
"""BMHV c d f-tilde at zero FP ghost, order g^3.  See README.md for the dictionary.
Run from the repository root, optionally with OPENBLAS_NUM_THREADS=1.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage38" / "deriv_g3"))
import lib38 as T  # noqa: E402

L, MD = T.L, T.MD
MIX = MD.mixing()
SCALE = 4 * 6 * 8

def dyadic(a, denominator):
    a = np.asarray(a) * denominator
    assert np.isfinite(a).all() and np.max(np.abs(a)) < 2**48
    assert np.array_equal(a.real, np.rint(a.real))
    assert np.array_equal(a.imag, np.rint(a.imag))

class ScaledEngine(T.B.Engine):
    """Clear angular denominators before multiplying tensor components."""
    def uv(self, A, r):
        out = {}
        for (m, ke, ee), v in A.t.items():
            s = sum(ke)
            if s + r + 4 != 2*m or any(a % 2 for a in ke):
                continue
            den = math.prod(4 + 2*i for i in range((s+r)//2))
            assert SCALE % den == 0
            num = math.prod(T.B.dfact(a-1) for a in ke)
            dyadic(v, 32)
            out[ee] = out.get(ee, 0) + v * (num * (SCALE//den))
        return out

def read_poly(arr, ext, mono):
    """The real and imaginary components of 64*arr must already be integers."""
    dyadic(arr, 64)
    assert not any(mono)  # no momentum at g^3
    fields = [L.LEGS[0]["L"], L.LEGS[1]["L"], L.vec_mu(2, "V")]
    assert [x[0] for x in ext] == ["L", "L", "V"] and arr.shape == (4, 4, 4)
    p = sp.S.Zero
    for idx in zip(*np.nonzero(arr)):
        val = 64*arr[idx]
        p += (int(val.real) + sp.I*int(val.imag)) * math.prod(f[i] for f,i in zip(fields,idx))
    return sp.expand(p/(64*SCALE))

def graphs(insertion, sequences, sign):
    ext = [("L", 0, "C"), ("L", 1, "D"), ("V", 2, "E")]
    out = {}
    for seq in sequences:
        if sum(v.order for v in seq) > 3:
            continue
        engine = ScaledEngine(n_ext=3, emax=0)
        ring = L.P.PDRing(MD.Model, engine)
        ring.run(insertion, seq, ext, order=3)
        for (names, pos), entries in ring.store.items():
            key = "|".join(v.name for v in seq) + " :: " + ",".join(names) + " :: " + str(pos)
            for ck, d in entries.items():
                fin, pole = 0, 0
                for ee, dd in d.items():
                    for npow, arr in dd.items():
                        if npow == 1:
                            fin += read_poly(-2*arr, ext, ee)
                        elif npow == 0:
                            pole += read_poly(arr, ext, ee)
                fin, pole = sp.expand(sign*fin), sp.expand(sign*pole)
                if fin != 0 or pole != 0:
                    record = out.setdefault(key,{})
                    assert L.ck_json(ck) not in record
                    record[L.ck_json(ck)] = dict(fin=str(fin), pole=str(pole))
    return out

def run(b, derivative_on_c=False):
    dc, df = ((b,), ()) if derivative_on_c else ((), (b,))
    c = T.dletter(MD.ghost_c("A"), dc)
    E = MD.scaled(MD.product(c, T.dletter(MD.E_f("B"), df), "E"), -1)
    O = MD.product(c, T.dletter(MD.f_part("B"), df), "O")
    for v in [E, O, MIX, T.D0, *T.ORD]:
        for t in v.terms:
            dyadic(t.tensor, 4)
    for t in (MD.GCI, MD.G5CI):
        dyadic(t, 1)
    data = {"operator": graphs(E, L.sequences(T.ORD, 3, extra=MIX), +1)}
    seqs = [s[:q] + [T.D0] + s[q:] for s in L.sequences(T.ORD, 2, extra=MIX)
            for q in range(len(s)+1)]
    data["bulk"] = graphs(O, seqs, -1)
    return data

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case", nargs="*", default=["cd0", "cd1", "dc0"])
    ap.add_argument("--write", action="store_true", help="regenerate JSON in place")
    args = ap.parse_args()
    for case in args.case:
        assert case in ("cd0", "cd1", "dc0", "dc1")
        data = run(int(case[2]), case.startswith("dc"))
        path = HERE / (case + ".json")
        if args.write:
            path.write_text(json.dumps(data,sort_keys=True,indent=1)+"\n")
        else:
            assert json.loads(path.read_text()) == data
        print(case, {k: len(v) for k,v in data.items()}, flush=True)
