"""hk2fit.py -- sampling, cycle densities and exact fits for the two-leg sectors in the 56-component space; basis
functionals as mode-model functionals (hk2mode.MM56), so that every basis value is in the convention of the cycle
engine (coefficient of the odd leg parameters in leg order, d -> i p, first leg at p, second at -p, colour stripped)."""
from fractions import Fraction
import numpy as np
import hk2 as H
import hk2mode as HM
SA, SO, SF = H.SA, H.SO, H.SF
Q2 = H.C.Q2
V0 = SA.vzero
_MM = {}


def mm_of(p, gf):
    key = (tuple(int(x) for x in p), gf)
    if key not in _MM:
        _MM[key] = HM.MM56(np.asarray(p, dtype=int), gf)
    return _MM[key]


class Rng:
    def __init__(self, seed):
        self.r = np.random.default_rng(seed)

    def mom(self, lo=-2, hi=3):
        while True:
            p = self.r.integers(lo, hi, size=4)
            if p @ p and (p == 0).sum() <= 2:
                return p

    def pol(self, t):
        B = H.E.BASIS[t]
        while True:
            c = self.r.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)

    def vec4(self):
        while True:
            b = self.r.integers(-2, 3, size=4)
            if b.any():
                return b


def legs2(t1, t2, p, pol1, pol2):
    return [SA.leg(t1, pol1, p), SA.leg(t2, pol2, -p)]


def slotlegs(L):
    return [(H.E.SLOT[l['t']], np.asarray(l['pol'])) for l in L]


def val(mm, F, L):
    v = mm.value(F, slotlegs(L))
    return v


def density(spec, L, other=None, what=('fin',)):
    """canonical density (alpha, beta-zero flag) of the arity-one (or arity-two with other) defect-cycle sum"""
    d = SO.density(spec, L, other=other, what=what)
    out = {}
    for w in what:
        a = d[w]['alpha'].get('(Y0,Y1)', V0())
        bz = all(SA.viszero(d[w]['beta'][m].get('(Y0,Y1)', V0())) for m in range(4))
        out[w] = (a, bz, [d[w]['beta'][m].get('(Y0,Y1)', V0()) for m in range(4)])
    return out


def arity0(L, what=('fin', ('pole', 1))):
    r = SA.cycle_sum(L, [], what=what)
    return {w: SO.reduce_colour(r, 2, w, 0).get('(Y0,Y1)', V0()) for w in what}


def plain0(L, kinds=('log', ('eps', 1))):
    r = SA.cycle_sum(L, [], what=kinds)
    return {w: SO.reduce_colour(r, 2, w, 0).get('(Y0,Y1)', V0()) for w in kinds}


def fit(samples, nb):
    """samples: [(basis values (Q2-able), 5-vector)] -> (coefficients [5-vectors of Q2], rank); raises if inconsistent"""
    return SF.fit(samples, nb)


def vs(v):
    return SF.vstr(v)


def q2v(z):
    return [(SF.q2(z).re, SF.q2(z).im)] + [(Fraction(0), Fraction(0))] * 4


def sector_fit(t1, t2, basis, target, n=None, seed=1, gf='new'):
    """basis: [(name, fn(mm) -> GA)], target: fn(L) -> 5-vector; returns {name: coefficient string} and raw"""
    R = Rng(seed)
    n = n or len(basis) + 3
    S = []
    for _ in range(n):
        p = R.mom()
        L = legs2(t1, t2, p, R.pol(t1), R.pol(t2))
        mm = mm_of(p, gf)
        S.append(([val(mm, fb(mm), L) for _, fb in basis], target(L)))
    c, rank = fit(S, len(basis))
    return {nm: vs(x) for (nm, _), x in zip(basis, c)}, c, rank
