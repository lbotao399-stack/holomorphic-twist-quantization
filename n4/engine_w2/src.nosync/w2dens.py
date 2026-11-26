"""Lane W2: density calculus for two-leg local functionals with position dependence (degree <= 2) in frame Psi.

A functional is PF = {monomial: [terms]}, monomial () , (mu,), (mu, nu) with mu <= nu  (x^mu, x^mu x^nu), a term
(s1, s2, blk) the density int phi_{s1}^T blk(d_1, d_2) phi_{s2} (colour pairing implicit), blk(k1, k2) -> complex matrix
(DIM[s1] x DIM[s2]) for ARBITRARY leg momenta (d -> i k).  Value convention = the engine's / mode model's (w2sym): on legs
(slot t1, u1, k1), (slot t2, u2, k2):  u1^T blk(k1,k2) u2 [if (s1,s2) = (t1,t2)] + (-1)^{|s1||s2|} u2^T blk(k2,k1) u1
[if (s1,s2) = (t2,t1)].
Canonical data (Def c11-canonical, last leg eliminated: leg 2 at -p - r; the engine's rule, sa_ob.density and
hk2_tasks2.K_density):  w_m(r) := value of the monomial-m density at (p, -p - r);
   x^mu      : alpha += -i d_mu w(0),  beta^mu += -i w(0)
   x^r x^s   : alpha += -d_r d_s w(0), beta^s += -d_r w(0), beta^r += -d_s w(0), gamma^{rs} += -w(0)   (r < s)
   x^r x^r   : alpha += -d_r^2 w(0),  beta^r += -2 d_r w(0), gamma^{rr} += -w(0)
(d_mu = d/dr_mu; exact 5-point Lagrange stencils, densities polynomial of degree <= 4 in r).
Q and the bracket {G, -} with a translation-invariant quadratic G act on each density leg by leg, at the leg's own
momentum, with the polynomial symbols q(k), g(k) of w2sym (fitted exactly from the mode model at several momenta)."""
import itertools
from fractions import Fraction
import numpy as np
import w2sym as WS
OFF, DIM, PAR = WS.OFF, WS.DIM, WS.PAR
SLOTS = list(OFF)
SLOT_OF_LT = WS.SLOT_OF_LT
TV = (0, 1, -1, 2, -2)


def _lagr(ts, order):
    import sympy as sp
    t = sp.symbols('t')
    ws = []
    for i, ti in enumerate(ts):
        Lp = 1
        for j, tj in enumerate(ts):
            if j != i:
                Lp *= (t - tj) / sp.Integer(ti - tj)
        ws.append(float(sp.diff(Lp, t, order).subs(t, 0)))
    return ws


W1 = _lagr(TV, 1)
W2 = _lagr(TV, 2)
MONOS1 = [(m,) for m in range(4)]
MONOS2 = [(m, n) for m in range(4) for n in range(m, 4)]


class PF:
    def __init__(self, d=None):
        self.d = {} if d is None else d          # mono -> list of (s1, s2, blk)

    def add(self, mono, s1, s2, blk, c=1.0):
        mono = tuple(sorted(mono))
        if c == 1.0:
            self.d.setdefault(mono, []).append((s1, s2, blk))
        else:
            self.d.setdefault(mono, []).append((s1, s2, lambda k1, k2, b=blk, c=c: c * b(k1, k2)))
        return self

    def __add__(self, other):
        out = PF({k: list(v) for k, v in self.d.items()})
        for k, v in other.d.items():
            out.d.setdefault(k, []).extend(v)
        return out

    def scale(self, c):
        out = PF()
        for k, v in self.d.items():
            for (s1, s2, b) in v:
                out.add(k, s1, s2, b, c)
        return out

    def times_x(self, mu):
        """x^mu * F (degree raised by one)"""
        out = PF()
        for k, v in self.d.items():
            for (s1, s2, b) in v:
                out.add(tuple(sorted(k + (mu,))), s1, s2, b)
        return out

    def degree(self):
        return max((len(k) for k in self.d), default=0)


def term_value(term, t1, u1, k1, t2, u2, k2):
    s1, s2, blk = term
    a1 = SLOT_OF_LT.get(t1, t1); a2 = SLOT_OF_LT.get(t2, t2)
    v = 0j
    if (s1, s2) == (a1, a2):
        v += complex(np.asarray(u1) @ blk(k1, k2) @ np.asarray(u2))
    if (s1, s2) == (a2, a1):
        v += (-1) ** (PAR[s1] * PAR[s2]) * complex(np.asarray(u2) @ blk(k2, k1) @ np.asarray(u1))
    return v


def mono_value(terms, t1, u1, t2, u2, p, r):
    k1 = np.asarray(p, dtype=complex); k2 = -k1 - np.asarray(r, dtype=complex)
    return sum((term_value(tm, t1, u1, k1, t2, u2, k2) for tm in terms), 0j)


def canon(F, t1, u1, t2, u2, p):
    """canonical data (alpha, beta[4], gamma[(r,s) r<=s]) as complex numbers"""
    p = np.asarray(p, dtype=complex)
    E = np.eye(4)
    alpha = 0j; beta = [0j] * 4; gamma = {}
    for mono, terms in F.d.items():
        if not terms:
            continue
        w = lambda r: mono_value(terms, t1, u1, t2, u2, p, r)
        if len(mono) == 0:
            alpha += w(np.zeros(4))
        elif len(mono) == 1:
            mu = mono[0]
            vals = [w(t * E[mu]) for t in TV]
            alpha += -1j * sum(c * v for c, v in zip(W1, vals))
            beta[mu] += -1j * vals[0]
        else:
            r, s = mono
            if r == s:
                vals = [w(t * E[r]) for t in TV]
                alpha += -sum(c * v for c, v in zip(W2, vals))
                beta[r] += -2 * sum(c * v for c, v in zip(W1, vals))
                gamma[(r, r)] = gamma.get((r, r), 0j) - vals[0]
            else:
                vr = [w(t * E[r]) for t in TV]
                vs_ = [w(t * E[s]) for t in TV]
                vrs = [w(t * (E[r] + E[s])) for t in TV]
                d2 = lambda vv: sum(c * v for c, v in zip(W2, vv))
                mixed = (d2(vrs) - d2(vr) - d2(vs_)) / 2
                alpha += -mixed
                beta[s] += -sum(c * v for c, v in zip(W1, vr))
                beta[r] += -sum(c * v for c, v in zip(W1, vs_))
                gamma[(r, s)] = gamma.get((r, s), 0j) - vr[0]
    return alpha, beta, gamma


def canon_vec(F, t1, u1, t2, u2, p):
    a, b, g = canon(F, t1, u1, t2, u2, p)
    return [a] + list(b) + [g.get(k, 0j) for k in MONOS2]


# ------------------------------------------------------------------------------------------------ symbols
class PolySym:
    """matrix polynomial of degree <= 2 in k (4 variables): M(k) = M0 + k_mu M1[mu] + sum_{mu<=nu} k_mu k_nu M2[(mu,nu)]"""

    def __init__(self, M0, M1, M2):
        self.M0, self.M1, self.M2 = M0, M1, M2

    def __call__(self, k):
        k = np.asarray(k, dtype=complex)
        out = self.M0.copy()
        for mu in range(4):
            if k[mu] != 0:
                out = out + k[mu] * self.M1[mu]
        for (mu, nu), M in self.M2.items():
            c = k[mu] * k[nu]
            if c != 0:
                out = out + c * M
        return out


def fit_poly(samples):
    """samples: list of (k, matrix); least squares for the 15 monomials, exactness asserted on every sample"""
    mons = [()] + [(m,) for m in range(4)] + MONOS2
    def row(k):
        out = []
        for mo in mons:
            v = 1.0 + 0j
            for i in mo:
                v *= k[i]
            out.append(v)
        return out
    A = np.array([row(np.asarray(k, dtype=complex)) for k, _ in samples])
    assert np.linalg.matrix_rank(A) == len(mons), 'poly fit: design matrix rank %d' % np.linalg.matrix_rank(A)
    Y = np.array([M.ravel() for _, M in samples])
    X, *_ = np.linalg.lstsq(A, Y, rcond=None)
    res = np.abs(A @ X - Y).max()
    assert res < 1e-9, ('poly fit residual', res)
    shp = samples[0][1].shape
    M0 = X[0].reshape(shp)
    M1 = [X[1 + m].reshape(shp) for m in range(4)]
    M2 = {mo: X[5 + i].reshape(shp) for i, mo in enumerate(MONOS2)}
    return PolySym(M0, M1, M2)


FIT_MOMS = [[1, 2, -1, 1], [2, 0, 1, -1], [0, 1, -2, 1], [1, -1, 1, 2], [-1, 1, 2, 1], [2, 1, 0, 1], [1, 0, 0, 2],
            [0, 2, 1, 0], [3, -1, 1, 1], [1, 3, 0, -1], [2, -2, 1, 0], [0, 1, 3, 2], [1, 1, -1, 3]]
CHECK_MOMS = [[1, 1, 1, -2], [-2, 1, 0, 3]]
_SYMS = {}


def sym_at(p):
    key = tuple(p)
    if key not in _SYMS:
        _SYMS[key] = WS.Sym(p)
    return _SYMS[key]


def qpoly():
    samples = []
    for p in FIT_MOMS:
        S = sym_at(p)
        q0, q1 = S.qmaps()
        samples += [(np.array(p), q0), (-np.array(p), q1)]
    P_ = fit_poly(samples)
    for p in CHECK_MOMS:
        S = WS.Sym(p)
        q0, q1 = S.qmaps()
        assert np.abs(P_(np.array(p)) - q0).max() < 1e-9 and np.abs(P_(-np.array(p)) - q1).max() < 1e-9
    return P_


def gpoly(make_G, pg, check=True):
    """derivation symbol of {G, -} for a translation-invariant quadratic G given as make_G(mm) -> GA"""
    samples = []
    for p in FIT_MOMS:
        S = sym_at(p)
        g0, g1 = S.brmaps(make_G(S.mm), pg)
        samples += [(np.array(p), g0), (-np.array(p), g1)]
    P_ = fit_poly(samples)
    if check:
        p = CHECK_MOMS[0]
        S = WS.Sym(p)
        g0, g1 = S.brmaps(make_G(S.mm), pg)
        assert np.abs(P_(np.array(p)) - g0).max() < 1e-9 and np.abs(P_(-np.array(p)) - g1).max() < 1e-9
    return P_


def _apply_leg(F, sym, sign_fn):
    """leg-by-leg derivation: first leg: blk -> sym(k1)[s1 rows, s' cols]^T blk ; second leg: sign * blk sym(k2)[s2, s'']"""
    out = PF()
    for mono, terms in F.d.items():
        for (s1, s2, blk) in terms:
            for sp_ in SLOTS:
                def b1(k1, k2, s1=s1, sp_=sp_, blk=blk):
                    M = sym(k1)[OFF[s1]:OFF[s1] + DIM[s1], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                    return M.T @ blk(k1, k2)
                out.add(mono, sp_, s2, b1)
                sg = sign_fn(s1)
                def b2(k1, k2, s2=s2, sp_=sp_, blk=blk, sg=sg):
                    M = sym(k2)[OFF[s2]:OFF[s2] + DIM[s2], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                    return sg * (blk(k1, k2) @ M)
                out.add(mono, s1, sp_, b2)
    return prune(out)


def prune(F, ks=((1, 2, -1, 1), (0, 1, 1, -2))):
    """drop terms whose block vanishes identically (tested at a few momentum pairs: blocks are polynomials)"""
    out = PF()
    tests = [(np.array(a, dtype=complex), np.array(b, dtype=complex)) for a in ks for b in ks] + \
            [(np.array([2, -1, 0, 1], dtype=complex), np.array([1, 3, -2, 0], dtype=complex))]
    for mono, terms in F.d.items():
        for (s1, s2, blk) in terms:
            if any(np.abs(blk(a, b)).max() > 0 for a, b in tests):
                out.add(mono, s1, s2, blk)
    return out


def Qd(F, qp):
    return _apply_leg(F, qp, lambda s1: (-1) ** PAR[s1])


def brd(gp, pg, F):
    return _apply_leg(F, gp, lambda s1: (-1) ** ((pg + 1) * PAR[s1]))


# ------------------------------------------------------------------------------------------------ builders
def const_blk(M):
    M = np.asarray(M, dtype=complex)
    return lambda k1, k2, M=M: M


def lin_blk(M0, M1=None, M2=None):
    """blk(k1,k2) = M0 + sum_mu (i k1_mu) M1[mu] + sum_mu (i k2_mu) M2[mu]"""
    def b(k1, k2):
        out = np.asarray(M0, dtype=complex).copy()
        if M1 is not None:
            for mu in range(4):
                if k1[mu] != 0:
                    out = out + 1j * k1[mu] * M1[mu]
        if M2 is not None:
            for mu in range(4):
                if k2[mu] != 0:
                    out = out + 1j * k2[mu] * M2[mu]
        return out
    return b
