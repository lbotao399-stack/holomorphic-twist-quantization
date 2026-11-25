"""Numeric (Gaussian-rational) data of the free twisted complexes on a set of
momentum modes, for use with the exact polynomial engine."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "stage1"))
import sympy as sp
from fractions import Fraction as Fr
from models import chiral, vector, matrices, xi1, xi2
from bvlin import Q
from linalg import block_inverse
from superpoly import GQ, gq, Space


def symbolic(model_name, gauge="susy"):
    """symbolic matrices on +q coordinates: M_BV, M_s (at xi=(1,0)), G = q^2 H^-1"""
    if model_name == "chiral":
        m = chiral()
        k2 = sp.Symbol("k2")
        m.S = {k: sp.expand(c.subs(k2, 1)) for k, c in m.S.items()}
    elif gauge == "susy":
        m = vector(kappa=sp.I, bg=0)
    else:
        m = vector(gauge="lorenz", bg=1)
    Mp, Mm, par, tdeg, names, Om = matrices(m)
    n = Mp.shape[0]; nf = n // 2
    Mbv = Mp.subs({xi1: 0, xi2: 0})
    Ms = (Mp.subs({xi1: 1, xi2: 0}) - Mbv).applyfunc(sp.expand)
    Gam = (sum(q**2 for q in Q) * block_inverse(Mbv[:nf, nf:])).applyfunc(sp.cancel)
    G = sp.zeros(n, n); G[nf:, :nf] = Gam
    return dict(model=m, Mbv=Mbv, Ms=Ms, G=G, par=par, tdeg=tdeg, names=names, n=n, nf=nf)


def at(Mx, mom):
    """evaluate a symbolic matrix at a rational momentum -> column-wise dict of GQ"""
    sub = {Q[i]: sp.Rational(mom[i].numerator, mom[i].denominator) for i in range(4)}
    Mn = Mx.subs(sub)
    cols = {}
    for j in range(Mn.shape[1]):
        col = {}
        for i in range(Mn.shape[0]):
            e = sp.nsimplify(Mn[i, j])
            if e != 0:
                col[i] = gq(sp.expand(e))
        cols[j] = col
    return cols


def neg(mom):
    return tuple(-x for x in mom)


def mode_space(sym, modes):
    """generators z^I(mode); field A at mode m is conjugate to antifield A at -m"""
    n, nf = sym["n"], sym["nf"]
    idx = {m: k for k, m in enumerate(modes)}
    par = []
    for _ in modes:
        par += sym["par"]
    pairs = []
    for m in modes:
        for A in range(nf):
            pairs.append((idx[m] * n + A, idx[neg(m)] * n + nf + A))
    return Space(par, pairs), idx


def lift(sym, key, modes, idx, only=None):
    """column-wise operator on all mode generators from the matrix sym[key](momentum)"""
    n = sym["n"]
    T = {}
    for m in modes:
        if only is not None and m not in only:
            continue
        cols = at(sym[key], m)
        for j, col in cols.items():
            if col:
                T[idx[m] * n + j] = {idx[m] * n + i: c for i, c in col.items()}
    return T


def free_action(sym, mom, idx, xi=(0, 0)):
    """the free two-mode action of stage 1 as an engine polynomial at momentum mom"""
    m = sym["model"]; n, nf = sym["n"], sym["nf"]
    sub = {Q[i]: sp.Rational(mom[i].numerator, mom[i].denominator) for i in range(4)}
    sub.update({xi1: xi[0], xi2: xi[1]})
    pos = {}
    for A, name in enumerate(m.order):
        x, y, xs, ys = m.reg[name][2]
        pos[x] = idx[mom] * n + A
        pos[xs] = idx[mom] * n + nf + A
        pos[y] = idx[neg(mom)] * n + A
        pos[ys] = idx[neg(mom)] * n + nf + A
    return m, pos, sub
