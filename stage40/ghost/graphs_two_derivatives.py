#!/usr/bin/env python3
"""BMHV c d^2 f-tilde bare marked cuts, order g^4.  See README.md for the dictionary.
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
SCALE = 4 * 6 * 8 * 10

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
    assert not any(mono)  # zero external Taylor degree for the saturated g^4 row
    fields = [L.LEGS[0]["L"], L.LEGS[1]["L"], L.vec_mu(2, "V"), L.vec_mu(3, "V")]
    assert [x[0] for x in ext] == ["L", "L", "V", "V"] and arr.shape == (4, 4, 4, 4)
    p = sp.S.Zero
    for idx in zip(*np.nonzero(arr)):
        val = 64*arr[idx]
        p += (int(val.real) + sp.I*int(val.imag)) * math.prod(f[i] for f,i in zip(fields,idx))
    return sp.expand(p/(64*SCALE))

def graphs(insertion, sequences, sign):
    ext = [("L", 0, "C"), ("L", 1, "D"), ("V", 2, "E"), ("V", 3, "F")]
    out = {}
    for seq in sequences:
        if sum(v.order for v in seq) > 4:
            continue
        engine = ScaledEngine(n_ext=4, emax=0)
        ring = L.P.PDRing(MD.Model, engine)
        ring.run(insertion, seq, ext, order=4)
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
    dc, df = ((b,b), ()) if derivative_on_c else ((), (b,b))
    c = T.dletter(MD.ghost_c("A"), dc)
    E = MD.scaled(MD.product(c, T.dletter(MD.E_f("B"), df), "E"), -1)
    O = MD.product(c, T.dletter(MD.f_part("B"), df), "O")
    for v in [E, O, MIX, T.D0, *T.ORD]:
        for t in v.terms:
            dyadic(t.tensor, 4)
    for t in (MD.GCI, MD.G5CI):
        dyadic(t, 1)
    data = {"operator": graphs(E, L.sequences(T.ORD, 4, extra=MIX), +1)}
    seqs = [s[:q] + [T.D0] + s[q:] for s in L.sequences(T.ORD, 3, extra=MIX)
            for q in range(len(s)+1)]
    data["bulk"] = graphs(O, seqs, -1)
    return data

def tasks(b):
    c=MD.ghost_c("A")
    E=MD.scaled(MD.product(c,T.dletter(MD.E_f("B"),(b,b)),"E"),-1)
    O=MD.product(c,T.dletter(MD.f_part("B"),(b,b)),"O")
    out=[("operator", E, s, 1) for s in L.sequences(T.ORD,4,extra=MIX)]
    out.extend(("bulk", O, s[:q]+[T.D0]+s[q:], -1)
               for s in L.sequences(T.ORD,3,extra=MIX) for q in range(len(s)+1))
    return out

_jobs=[]
def execute(j):
    channel,src,seq,sign=_jobs[j]
    return j,channel,[v.name for v in seq],graphs(src,[seq],sign)

if __name__=="__main__":
    from hashlib import sha256
    from multiprocessing import Pool
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('direction',type=int,choices=(0,1))
    p.add_argument('out',type=Path)
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--limit',type=int)
    a=p.parse_args()
    _jobs=tasks(a.direction)
    sig=sha256(repr((a.direction,[(c,[v.name for v in s]) for c,_,s,_ in _jobs])).encode()).hexdigest()
    journal=a.out.with_suffix('.jsonl')
    done={}
    if journal.exists():
        for line in journal.read_text().splitlines():
            sign,row=json.loads(line)
            assert sign==sig and row[0] not in done
            done[row[0]]=row
    todo=[j for j in range(len(_jobs)) if j not in done][:a.limit]
    print('candidate words',len(_jobs),'pending',len(todo),flush=True)
    if todo:
        with Pool(a.workers) as pool,journal.open('a',buffering=1) as fd:
            for row in pool.imap_unordered(execute,todo):
                done[row[0]]=row
                fd.write(json.dumps([sig,row],separators=(',',':'))+'\n')
                if row[-1]:
                    print(len(done),row[:3],len(row[-1]),flush=True)
    if len(done)==len(_jobs):
        a.out.write_text(json.dumps({'scope':'Bare retained operator and bulk cuts; no finite pair counterterm.',
            'direction':a.direction,'rows':[done[j] for j in sorted(done)]},indent=1)+'\n')

