"""BPS-sector expressions from engine results (shared by the tests and the two-loop run)."""
import itertools
import numpy as np
import sympy as sp
import eng2
import analyze as AN

H = [AN.bp, AN.cp]


def pol(ext):
    out = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            lb = AN.lb0 if j == 0 else AN.lb1
            out.append({2: lb[0], 3: lb[1]})
        elif f == "V":
            Vp = AN.V0 if j == 0 else AN.V1
            out.append({mu: sum(AN.nsimp(complex(AN.MH[mu, a])) * Vp[a] for a in range(2)) for mu in range(4)})
        else:
            out.append(None)
    return out


def pol_proj(ext):
    out = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            lb = AN.lb0 if j == 0 else AN.lb1
            out.append({0: lb[0], 1: lb[1]})
        elif f == "V":
            Vp = AN.V0 if j == 0 else AN.V1
            out.append({0: Vp[0], 1: Vp[1]})
        else:
            out.append(None)
    return out


def expr(acc_ck, ext, order=0, mono=(0, 0), projected=False, numeric=False):
    """sympy expression of one (order, mono) coefficient for one colour key"""
    pols = [p for p in (pol_proj(ext) if projected else pol(ext)) if p is not None]
    tot = 0
    for he, d in acc_ck.items():
        arr = d.get((order, mono))
        if arr is None:
            continue
        m = sp.Integer(1)
        if numeric:
            for j in range(len(ext)):
                m *= sp.Symbol(f"t{j}") ** he[j]
        else:
            for j in range(len(ext)):
                for a in range(2):
                    m *= H[j][a] ** he[2 * j + a]
        for idx in itertools.product(*[list(p.keys()) for p in pols]):
            v = arr[idx] if pols else arr
            if abs(v) < 1e-10:
                continue
            t = AN.nsimp(complex(v)) * m
            for p, i in zip(pols, idx):
                t *= p[i]
            tot += t
    return sp.expand(tot)


def orders(acc_ck):
    ks = set()
    for he, d in acc_ck.items():
        for k, arr in d.items():
            if np.abs(arr).max() > 1e-9:
                ks.add(k)
    return sorted(ks)
