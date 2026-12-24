#!/usr/bin/env python3
"""Stage 35 (ch03 explicit): per-diagram bookkeeping on top of the Stage 25 one-loop BMHV engine.

The Stage 25 ring engine sums, for a fixed cyclic sequence of bulk vertices, all Wick contractions and all
attachments of the external legs.  Here every evaluation is stored under a diagram label
    (canonical vertex sequence up to orientation, positions of the external legs, term names),
so that the local finite part -2 R_1 of every individual Feynman graph is available.

The engine conventions are those of Stage 25 (weight e^{S}, nabla = d + g[V, .], gl(N) colour F_abc =
tr(t_a [t_b, t_c])).  Everything printed in the article is a ratio of two quantities computed here in one
convention (a diagram over the class it contributes to), so the map to the article's conventions (C135) is
never needed for those ratios; absolute values in the article come from its own kernel.
"""
import itertools
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage25"))
import bmhv as B          # noqa: E402
import model as MD        # noqa: E402
import analyze as AN      # noqa: E402


class PDRing(B.Ring):
    """Ring engine that also stores every evaluation under a diagram label."""

    def __init__(self, model, eng):
        super().__init__(model, eng)
        self.store = {}
        self.cur_seq = None

    def evaluate(self, terms, legs, lines, assign, externals, results):
        names = tuple(t.name for t in terms)
        ext_pos = tuple(sorted((externals[ei][0] + str(ei), vi) for (vi, si), ei in assign.items()))
        label = (names, ext_pos)
        sub = self.store.setdefault(label, defaultdict(lambda: defaultdict(dict)))
        super().evaluate(terms, legs, lines, assign, externals, sub)


def run_seq(X, seq, ext, order, emax):
    """all labels of one cyclic sequence (one orientation)"""
    eng = B.Engine(n_ext=len(ext), emax=emax)
    ring = PDRing(MD.Model, eng)
    ring.run(X, seq, ext, order=order)
    return ring.store


def finite_poly(store_entry, ext, part="finite"):
    """sum over colour keys -> {colour key: sympy expr on the BPS sector}; finite = -2 R_1, pole = R_0"""
    import sympy as sp
    out = {}
    for ck, d in store_entry.items():
        expr = 0
        for ee, dd in d.items():
            for npow, arr in dd.items():
                a = np.asarray(arr)
                if np.abs(a).max() < 1e-13:
                    continue
                if part == "finite" and npow == 1:
                    expr += AN.bps_poly((-2 * a).reshape(-1), a.shape, ext, ee)
                elif part == "pole" and npow == 0:
                    expr += AN.bps_poly(a.reshape(-1), a.shape, ext, ee)
        expr = sp.expand(expr)
        if expr != 0:
            out[ck] = expr
    return out


# --------------------------------------------------------------------------------------------- derivative letters
def deriv(term, dirs):
    """multiply a linear one-slot letter term by prod_j (i p_{+dirs[j]}) of slot 0 (d_{+a} -> i p_{+a})"""
    T = term.tensor
    mom = list(term.mom_slots)
    for a in dirs:
        vec = np.array([1j * MD.SIG[mu][0, a] for mu in range(4)])
        T = np.multiply.outer(T, vec)
        mom.append(0)
    return B.Term(term.slots, T, mom, term.hat_mom, term.bilinears, term.colour,
                  name=term.name + "".join("d%d" % a for a in dirs), order=term.order)


def lin(terms):
    return [t for t in terms if t.order == 0]


def on_shell(expr, ext):
    """lambdabar on leg j -> u_j * h_j (on-shell holomorphic gaugino), u_j commuting placeholders"""
    import sympy as sp
    u = sp.symbols("u0 u1")
    sub = {}
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            lb = AN.lb0 if j == 0 else AN.lb1
            h = AN.bp if j == 0 else AN.cp
            sub.update({lb[0]: u[j] * h[0], lb[1]: u[j] * h[1]})
    return sp.expand(expr.subs(sub, simultaneous=True))


# --------------------------------------------------------------------------------------------- numeric colour
_GL = {}


def su_basis(N):
    """orthonormal traceless Hermitian basis (tr t_a t_b = delta_ab)"""
    t = AN.glN(N)
    out = []
    for m in t:
        m = m - np.trace(m) / N * np.eye(N)
        for q in out:
            m = m - np.trace(q @ m) * q
        nrm = np.sqrt(abs(np.trace(m @ m)))
        if nrm > 1e-9:
            out.append(m / nrm)
    return np.array(out)


def gl_gens(N):
    if N not in _GL:
        t = su_basis(N)
        F = np.einsum("aij,bjk,cki->abc", t, t, t) - np.einsum("aij,cjk,bki->abc", t, t, t)
        _GL[N] = (t, F)
    return _GL[N]


def colour_tensor(ck, free, N=3):
    """numeric tensor of a colour key (F triples, delta pairs) over the free names in the given order"""
    t, F = gl_gens(N)
    d = len(t)
    Fs, ds = ck
    names = sorted({x for f in Fs for x in f} | {x for p in ds for x in p} | set(free))
    letters = "".join(chr(ord("a") + i) for i in range(len(names)))
    idx = dict(zip(names, letters))
    ops = [F] * len(Fs) + [np.eye(d)] * len(ds)
    subs = ["".join(idx[x] for x in f) for f in Fs] + ["".join(idx[x] for x in p) for p in ds]
    out = "".join(idx[x] for x in free)
    missing = [x for x in free if not any(x in s for s in (list(f) for f in Fs)) and not any(x in p for p in ds)]
    T = np.einsum(",".join(subs) + "->" + out, *ops)
    return T


def to_tensor(fp, free, N=3):
    """{colour key: sympy expr} -> {monomial (as sympy expr): numeric colour tensor over free names}"""
    import sympy as sp
    out = {}
    for ck, e in fp.items():
        T = colour_tensor(ck, free, N)
        for mono, coef in sp.Poly(e, *sorted(e.free_symbols, key=str)).terms() if e.free_symbols else [((), e)]:
            syms = sorted(e.free_symbols, key=str)
            m = sp.Mul(*[s ** k for s, k in zip(syms, mono)]) if syms else sp.Integer(1)
            out[m] = out.get(m, 0) + complex(coef) * T
    return out


def _flat(T, keys, shape):
    return np.concatenate([np.asarray(T[k]).reshape(-1) if k in T else np.zeros(int(np.prod(shape)) or 1, dtype=complex)
                           for k in keys])


def ratio(Tcomp, Texp):
    """least-squares ratio Tcomp = r * Texp over all monomials and colour components; returns (r, max residual)"""
    keys = sorted(set(Tcomp) | set(Texp), key=str)
    shape = np.asarray(next(iter((Texp or Tcomp).values()))).shape
    a, b = _flat(Texp, keys, shape), _flat(Tcomp, keys, shape)
    n = np.vdot(a, a).real
    if n < 1e-30:
        return None, float(np.abs(b).max()) if b.size else 0.0
    r = np.vdot(a, b) / n
    return r, float(np.abs(b - r * a).max())


def lstsq(Tcomp, basis):
    """Tcomp = sum_i r_i basis_i ; returns (r, residual)"""
    keys = sorted(set(Tcomp).union(*[set(b) for b in basis]), key=str)
    shape = np.asarray(next(iter(Tcomp.values())) if Tcomp else next(iter(basis[0].values()))).shape
    A = np.array([_flat(b, keys, shape) for b in basis]).T
    y = _flat(Tcomp, keys, shape)
    r, *_ = np.linalg.lstsq(A, y, rcond=None)
    return r, float(np.abs(A @ r - y).max())


# --------------------------------------------------------------------------------------------- tree level
def tree(terms, ext, order):
    """tree-level matrix element of a bosonic operator (list of Terms with V slots only) with external V legs:
    sum over bijections slot -> external leg; momenta of the external legs; returns {colour key: sympy expr on the
    BPS sector} in the same reading as finite_poly (V_mu -> V_{+a} components, holomorphic momenta)."""
    import sympy as sp
    out = {}
    nE = len(ext)
    for t in terms:
        if t.order != order or len(t.slots) != nE:
            continue
        for perm in itertools.permutations(range(nE)):
            # slot i <- external perm[i]
            T = t.tensor
            # momentum axes: contract with external momentum symbols (holomorphic)
            arr = np.asarray(T)
            nbar = sum(1 for s in t.slots if s.axis())
            # build expression symbolically
            expr = 0
            idx_ranges = [range(4)] * arr.ndim
            for idx in itertools.product(*idx_ranges):
                v = arr[idx]
                if abs(v) < 1e-14:
                    continue
                term = AN.nsimp(complex(v))
                for i in range(nbar):
                    leg = perm[i]
                    Vp = AN.V0 if leg == 0 else AN.V1 if leg == 1 else sp.symbols("VE1 VE2")
                    term *= sum(AN.nsimp(AN.MH[idx[i], a]) * Vp[a] for a in range(2))
                for j, si in enumerate(t.mom_slots):
                    leg = perm[si]
                    h = AN.bp if leg == 0 else AN.cp if leg == 1 else sp.symbols("e1 e2")
                    term *= sum(AN.nsimp(AN.MH[idx[nbar + j], a]) * h[a] for a in range(2))
                expr += term
            names = {t.slots[i].col: ext[perm[i]][2] for i in range(nE)}
            Fs, ds = [], []
            for c in t.colour:
                if c[0] == "d":
                    ds.append(tuple(names.get(x, x) for x in c[1:]))
                else:
                    Fs.append(tuple(names.get(x, x) for x in c))
            ck = (tuple(Fs), tuple(ds))
            out[ck] = sp.expand(out.get(ck, 0) + expr)
    return out


def canon(label):
    """'seq :: X,t1,..,tL :: ((ext, vi), ...)' -> orientation-independent diagram key"""
    seq, terms, ext = label.split(" :: ")
    seq = seq.split("|") if seq else []
    terms = terms.split(",")
    ext = eval(ext)
    L = len(seq)
    a = (tuple(seq), tuple(terms[1:]), tuple(sorted(ext)))
    rext = tuple(sorted((e, (L + 1 - v) if v > 0 else 0) for e, v in ext))
    b = (tuple(reversed(seq)), tuple(reversed(terms[1:])), rext)
    return (terms[0],) + min(a, b)


# --------------------------------------------------------------------------------------------- three-leg BPS reading
import sympy as _sp
EP = _sp.symbols("e1 e2")                 # leg 2 holomorphic momentum
LB2 = _sp.symbols("lbE1 lbE2")
V2S = _sp.symbols("VE1 VE2")


def bps_poly3(arr, shape, ext, mono):
    """Stage 25 BPS reading extended to three external legs (legs 0, 1, 2)."""
    sp = _sp
    arr = np.array(arr).reshape(shape)
    h = [AN.bp, AN.cp, EP]
    mom = 1
    for j in range(len(ext)):
        for mu in range(4):
            k = mono[4 * j + mu]
            if k:
                mom *= sp.expand(sum(AN.nsimp(AN.MH[mu, a]) * h[j][a] for a in range(2))) ** k
    legs_axes = []
    lbs = [AN.lb0, AN.lb1, LB2]
    Vs = [AN.V0, AN.V1, V2S]
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            legs_axes.append({2: lbs[j][0], 3: lbs[j][1]})
        elif f == "V":
            legs_axes.append({mu: sum(AN.nsimp(AN.MH[mu, a]) * Vs[j][a] for a in range(2)) for mu in range(4)})
    tot = 0
    for idx in itertools.product(*[list(la.keys()) for la in legs_axes]):
        v = arr[idx] if legs_axes else arr
        if abs(v) < 1e-12:
            continue
        term = AN.nsimp(complex(v))
        for la, i in zip(legs_axes, idx):
            term *= la[i]
        tot += term
    return sp.expand(tot * mom)


AN.bps_poly = bps_poly3

