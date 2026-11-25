"""Numeric data of the split twisted complexes (stage 1) on momentum modes,
for the exact polynomial engine (stage 2)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage1"))
sys.path.insert(0, os.path.join(HERE, "..", "stage2"))
import sympy as sp
from fractions import Fraction as Fr
from split import split, load, split_checks, models, ex, WV, w1, w2, v1, v2, QSQ
from superpoly import GQ, gq, Space

I = sp.I


def split_data(name):
    """symbolic matrices on +q coordinates, in the (w,v) variables, at xi=(1,0)"""
    d = split(load(models()[name]))
    split_checks(d)
    a = ex(d["pip"] * d["G"] * d["iotap"])            # = dbar^* on the minimal part
    GH = ex(d["iotap"] * a * d["pip"])
    d.update(M_tw=d["M"], G0=d["G"], GH=GH, Gsplit=ex(GH + QSQ * d["hp"]), a=a)
    return d


def wv(mom):
    q1, q2, q3, q4 = [sp.Rational(x.numerator, x.denominator) for x in mom]
    return {w1: -q3 + I * q4, w2: -(q1 + I * q2), v1: -(q3 + I * q4), v2: -(q1 - I * q2)}


def at(Mx, mom):
    """evaluate at a rational momentum -> column-wise dict {col: {row: GQ}}"""
    Mn = Mx.subs(wv(mom))
    cols = {}
    for j in range(Mn.shape[1]):
        col = {}
        for i in range(Mn.shape[0]):
            e = sp.expand(Mn[i, j])
            if e != 0:
                col[i] = gq(sp.nsimplify(e))
        cols[j] = col
    return cols


def neg(mom):
    return tuple(-x for x in mom)


def qsq(mom):
    return sum(x * x for x in mom)


def mode_space(d, modes):
    n, nf = d["n"], d["nf"]
    idx = {m: k for k, m in enumerate(modes)}
    par = []
    for _ in modes:
        par += d["par"]
    pairs = [(idx[m] * n + A, idx[neg(m)] * n + nf + A) for m in modes for A in range(nf)]
    return Space(par, pairs), idx


def lift(d, key, modes, idx, only=None, scale=None):
    """operator on all mode generators from the matrix d[key](momentum);
    scale(m) optionally multiplies the block of mode m"""
    n = d["n"]
    T = {}
    for m in modes:
        if only is not None and m not in only:
            continue
        f = gq(scale(m)) if scale else gq(1)
        for j, col in at(d[key], m).items():
            if col:
                T[idx[m] * n + j] = {idx[m] * n + i: c * f for i, c in col.items()}
    return T


def full(S, T):
    """complete a column-wise operator with zero columns (needed by automorphisms)"""
    return {g: dict(T.get(g, {})) for g in range(S.n)}
