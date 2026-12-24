#!/usr/bin/env python3
"""Stage 36 / ch3_2_3_5: common library.

Runs the Stage 25 one-loop BMHV ring engine (stage25/bmhv.py, model.py, plus the quartic gluon vertex of
stage35/ch03_explicit/mext.py) diagram by diagram, and reads every output OFF SHELL: all four components of an
external Majorana leg (lambda_+, lambda_-, lambdabar_+dot, lambdabar_-dot), all four components of an external
vector (V_{+adot}, V_{-adot}) and all four components of every external momentum (p_{+adot}, p_{-adot}).
(The Stage 25/35 readers kept only lambdabar, V_+ and holomorphic momenta.)

Engine conventions (Stage 25): Euclidean, weight e^{S}, nabla = d + g[V, .] on gl(N) matrices, colour
F_abc = tr(t_a [t_b, t_c]) (su(3), tr t_a t_b = delta_ab), g = 1, finite parts -2 R_1 in units 1/(16 pi^2),
letter  frak f = (i/2)(d_{+1}V_{+2} - d_{+2}V_{+1} + g[V_{+1},V_{+2}]) + lambda_-^dd = (i/2) fhat.
Dictionary to the article (C135):  C^A_{BC} <-> F_{abc}, kappa <-> delta, C_2 <-> C2_ENG := F_acd F_bcd / delta = -6,
article-normalized letters  lambdabar_N := -1/2 Q V_+  and  f_N with Q f_N = -2 nabla_{+adot} lambdabar_N^adot.
Every identity of the article is polynomial in (g, C, kappa) and holds verbatim after this substitution.
"""
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage35" / "ch03_explicit"))
sys.path.insert(0, str(ROOT / "stage25"))
import pdiag as P          # noqa: E402  (PDRing, colour tensors)
import mext                # noqa: E402  (quartic gluon vertex)
B, MD, AN = P.B, P.MD, P.AN
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

I = sp.I
SIGN = [np.array(x.tolist(), dtype=complex) for x in MD.CV.SIG]
# V_k = sum_mu A[k, mu] V_mu,  k = (+0, +1, -0, -1);  V_mu = sum_k Minv[mu, k] V_k
A4 = np.zeros((4, 4), dtype=complex)
for a in range(2):
    for mu in range(4):
        A4[a, mu] = SIGN[mu][0, a]
        A4[2 + a, mu] = SIGN[mu][1, a]
MINV = np.linalg.inv(A4)


def q(z, tol=1e-8, den=200000):
    """complex float -> exact Gaussian rational"""
    def r(x):
        f = Fraction(x).limit_denominator(den)
        assert abs(float(f) - x) < tol, (x, f)
        return sp.Rational(f.numerator, f.denominator)
    return r(complex(z).real) + I * r(complex(z).imag)


MINV_Q = [[q(MINV[mu, k]) for k in range(4)] for mu in range(4)]


# ----------------------------------------------------------------------------------------------- symbols per leg
def leg_symbols(j):
    """field and momentum symbols of external leg j"""
    return dict(
        L=sp.symbols(f"Lp{j} Lm{j} Lb{j}_0 Lb{j}_1"),          # Lambda_0..3 = lambda_+, lambda_-, lbar_+dot, lbar_-dot
        V=sp.symbols(f"Vp{j}_0 Vp{j}_1 Vm{j}_0 Vm{j}_1"),       # V_{+0}, V_{+1}, V_{-0}, V_{-1}
        p=sp.symbols(f"pp{j}_0 pp{j}_1 pm{j}_0 pm{j}_1"),       # p_{+0}, p_{+1}, p_{-0}, p_{-1}
        c=sp.Symbol(f"c{j}"), cb=sp.Symbol(f"cb{j}"),
        Ld=sp.symbols(f"Ldp{j} Ldm{j} Ldb{j}_0 Ldb{j}_1"),
        Vd=sp.symbols(f"Vdp{j}_0 Vdp{j}_1 Vdm{j}_0 Vdm{j}_1"),
        LP=sp.symbols(f"Pp{j} Pm{j} Pb{j}_0 Pb{j}_1"),           # matter Majorana Psi_0..3 = psi_+, psi_-, psibar_+dot, psibar_-dot
        S=sp.Symbol(f"phi{j}"), Sb=sp.Symbol(f"phib{j}"), F=sp.Symbol(f"F{j}"), Fb=sp.Symbol(f"Fb{j}"), D=sp.Symbol(f"D{j}"))      # Lambda^dd_0..3 (antifield of Lambda_i)


LEGS = [leg_symbols(j) for j in range(5)]


def vec_mu(j, kind):
    """the 4-vector X_mu of leg j (kind 'V' or 'p') in terms of its +/- components"""
    s = LEGS[j][kind]
    return [sum(MINV_Q[mu][k] * s[k] for k in range(4)) for mu in range(4)]


EXACT = True        # False: keep floating coefficients (needed when values carry sqrt(2), e.g. the matter sector)


def num(z):
    if EXACT:
        return q(z)
    z = complex(z)
    return sp.Float(z.real, 17) + I * sp.Float(z.imag, 17)


def full_poly(arr, ext, mono):
    """engine output array over the external axes (Lambda: 4, V: 4, ghost: none) and momentum monomial mono
    (exponents of e_{j,mu}) -> sympy polynomial in the off-shell symbols"""
    arr = np.asarray(arr)
    mom = sp.Integer(1)
    for j in range(len(ext)):
        ev = vec_mu(j, "p")
        for mu in range(4):
            k = mono[4 * j + mu]
            if k:
                mom *= ev[mu] ** k
    axes = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            axes.append(list(LEGS[j]["L"]))
        elif f == "Ld":
            axes.append(list(LEGS[j]["Ld"]))
        elif f == "Vd":
            axes.append(vec_mu(j, "Vd"))
        elif f == "LP":
            axes.append(list(LEGS[j]["LP"]))
        elif f == "V":
            axes.append(vec_mu(j, "V"))
        elif f == "c":
            pass
        elif f == "cb":
            pass
    tot = 0
    if axes:
        for idx in itertools.product(*[range(4)] * len(axes)):
            v = arr[idx]
            if abs(v) < 1e-12:
                continue
            t = num(v)
            for a, i in zip(axes, idx):
                t *= a[i]
            tot += t
    else:
        tot = num(arr.item()) if np.ndim(arr) == 0 else num(arr)
    for j, (f, _, _) in enumerate(ext):
        if f in ("c", "cb", "S", "Sb", "F", "Fb", "D"):
            tot *= LEGS[j][f]
    return sp.expand(tot * mom)


# ----------------------------------------------------------------------------------------------- engine runs
def run_seq(X, seq, ext, order, emax):
    eng = B.Engine(n_ext=len(ext), emax=emax)
    ring = P.PDRing(MD.Model, eng)
    ring.run(X, seq, ext, order=order)
    return ring.store


def ck_json(ck):
    return json.dumps([[list(f) for f in ck[0]], [list(d) for d in ck[1]]])


def ck_load(s):
    c = json.loads(s)
    return (tuple(tuple(x) for x in c[0]), tuple(tuple(x) for x in c[1]))


def store_to_polys(store, ext, sign=1):
    """{label: {ck: {ee: {npow: arr}}}} -> {label_str: {ck_json: {'fin': str, 'pole': str}}}"""
    out = {}
    for lab, ent in store.items():
        names, ext_pos = lab
        key = ",".join(names) + " :: " + str(ext_pos)
        for ck, d in ent.items():
            fin, pole = 0, 0
            for ee, dd in d.items():
                for npow, arr in dd.items():
                    a = np.asarray(arr)
                    if np.abs(a).max() < 1e-13:
                        continue
                    if npow == 1:
                        fin += full_poly(-2 * a, ext, ee)
                    elif npow == 0:
                        pole += full_poly(a, ext, ee)
            fin, pole = sp.expand(sign * fin), sp.expand(sign * pole)
            if fin != 0 or pole != 0:
                slot = out.setdefault(key, {}).setdefault(ck_json(ck), {"fin": "0", "pole": "0"})
                slot["fin"] = str(sp.expand(sp.sympify(slot["fin"]) + fin))
                slot["pole"] = str(sp.expand(sp.sympify(slot["pole"]) + pole))
    return out


def run_family(X, seqs, ext, order, emax, sign=1, tag=""):
    """run all sequences, return {seq_str + ' :: ' + label: {ck: {fin, pole}}}"""
    res = {}
    for s in seqs:
        if sum(v.order for v in s) > order:
            continue
        st = run_seq(X, s, ext, order, emax)
        polys = store_to_polys(st, ext, sign)
        for lab, ent in polys.items():
            res["|".join(v.name for v in s) + " :: " + lab] = ent
    return res


def sequences(verts, nmax, extra=None, extra_pos=True):
    """all vertex sequences of length <= nmax from verts; optionally insert one `extra` vertex at every position"""
    out = []
    for L in range(0, nmax + 1):
        for s in itertools.product(verts, repeat=L):
            s = list(s)
            if extra is None:
                out.append(s)
            else:
                out += [s[:p] + [extra] + s[p:] for p in range(len(s) + 1)]
    return out


# ----------------------------------------------------------------------------------------------- colour (numeric)
_COL = {}


def canon_ck(ck, free):
    """rename dummy colour names canonically (order of first appearance) so equal tensors share a cache entry"""
    Fs, ds = ck
    ren, k = {}, 0
    for x in [y for f in Fs for y in f] + [y for p in ds for y in p]:
        if x not in free and x not in ren:
            ren[x] = f"z{k}"
            k += 1
    return (tuple(tuple(ren.get(y, y) for y in f) for f in Fs), tuple(tuple(ren.get(y, y) for y in p) for p in ds))


_LET = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"


def colour_tensor(ck, free):
    t, F = P.gl_gens(3)
    dim = len(t)
    Fs, ds = ck
    names = []
    for x in [y for f in Fs for y in f] + [y for p in ds for y in p] + list(free):
        if x not in names:
            names.append(x)
    idx = {x: _LET[i] for i, x in enumerate(names)}
    ops = [F] * len(Fs) + [np.eye(dim)] * len(ds)
    subs = ["".join(idx[x] for x in f) for f in Fs] + ["".join(idx[x] for x in p) for p in ds]
    outs = "".join(idx[x] for x in free)
    if not ops:
        return np.ones([dim] * len(free))
    return np.einsum(",".join(subs) + "->" + outs, *ops, optimize="greedy")


def colour_vec(ck, free, sample):
    """numeric su(3) colour tensor of ck over `free` names, evaluated on the sampled index tuples"""
    ck = canon_ck(ck, free)
    key = (ck, tuple(free), id(sample) if not isinstance(sample, list) else len(sample))
    if key not in _COL:
        T = colour_tensor(ck, list(free))
        _COL[key] = np.array([T[t] for t in sample])
    return _COL[key]


def colour_sample(nfree, n=400, seed=36):
    rng = np.random.default_rng(seed)
    allt = list(itertools.product(range(8), repeat=nfree))
    if len(allt) <= n:
        return allt
    idx = rng.choice(len(allt), size=n, replace=False)
    return [allt[i] for i in sorted(idx)]


def C2_ENG():
    t, F = P.gl_gens(3)
    M = np.einsum("acd,bcd->ab", F, F)
    return M[0, 0].real


# ----------------------------------------------------------------------------------------------- fitting
def poly_terms(expr, syms):
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    pl = sp.Poly(expr, *syms)
    return {m: complex(c) for m, c in pl.terms()}


def vectorize(cdict, free, sample, syms, mon_index):
    """cdict {ck: expr} -> numeric vector over (monomials x colour samples); extends mon_index"""
    acc = {}
    for ck, e in cdict.items():
        cv = colour_vec(ck, free, sample)
        for m, c in poly_terms(e, syms).items():
            if m not in mon_index:
                mon_index[m] = len(mon_index)
            acc[m] = acc.get(m, 0) + c * cv
    return acc


def fit(target, basis, free, syms, nsample=400, seed=36):
    """target {ck: expr}, basis [ {ck: expr}, ... ] -> (coefficients, max residual, residual norm, target norm)"""
    sample = colour_sample(len(free), nsample, seed)
    mi = {}
    tv = vectorize(target, free, sample, syms, mi)
    bvs = [vectorize(b, free, sample, syms, mi) for b in basis]
    ns = len(sample)
    nm = len(mi)
    y = np.zeros(nm * ns, dtype=complex)
    for m, v in tv.items():
        y[mi[m] * ns:(mi[m] + 1) * ns] = v
    Amat = np.zeros((nm * ns, len(basis)), dtype=complex)
    for k, bv in enumerate(bvs):
        for m, v in bv.items():
            Amat[mi[m] * ns:(mi[m] + 1) * ns, k] = v
    if len(basis):
        r, *_ = np.linalg.lstsq(Amat, y, rcond=None)
        res = y - Amat @ r
    else:
        r, res = np.zeros(0), y
    return r, float(np.abs(res).max()) if res.size else 0.0, float(np.linalg.norm(res)), float(np.linalg.norm(y))


def qround(z, den=5000):
    try:
        return q(z, tol=1e-6, den=den)
    except AssertionError:
        return complex(z)


def load_family(path):
    d = json.load(open(path))
    return d


def to_cdict(ent, part="fin"):
    """{ck_json: {fin, pole}} -> {ck tuple: sympy expr}"""
    out = {}
    for k, v in ent.items():
        e = sp.sympify(v[part])
        if e != 0:
            ck = ck_load(k)
            out[ck] = sp.expand(out.get(ck, 0) + e)
    return out


def add_cdict(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = sp.expand(out.get(k, 0) + c * v)
    return {k: v for k, v in out.items() if v != 0}


ALL_SYMS = None


def syms_for(ext):
    s = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            s += list(LEGS[j]["L"])
        elif f == "Ld":
            s += list(LEGS[j]["Ld"])
        elif f == "Vd":
            s += list(LEGS[j]["Vd"])
        elif f == "LP":
            s += list(LEGS[j]["LP"])
        elif f in ("S", "Sb", "F", "Fb", "D"):
            s.append(LEGS[j][f])
        elif f == "V":
            s += list(LEGS[j]["V"])
        elif f == "c":
            s.append(LEGS[j]["c"])
        elif f == "cb":
            s.append(LEGS[j]["cb"])
        s += list(LEGS[j]["p"])
    return s


def nonbps_part(expr, ext):
    """part of an off-shell output that contains lambda_a, V_-, or p_- of any leg"""
    sub = {}
    for j, (f, _, _) in enumerate(ext):
        sub.update({LEGS[j]["L"][0]: 0, LEGS[j]["L"][1]: 0, LEGS[j]["V"][2]: 0, LEGS[j]["V"][3]: 0,
                    LEGS[j]["p"][2]: 0, LEGS[j]["p"][3]: 0})
    e = sp.expand(expr)
    return sp.expand(e - e.subs(sub, simultaneous=True))


def bps_part(expr, ext):
    return sp.expand(sp.expand(expr) - nonbps_part(expr, ext))


# ----------------------------------------------------------------------------------------------- antifield vertex
B.PARITY["Ld"] = 0          # Lambda^dd is bosonic
B.HAS_AXIS["Ld"] = True


def lambda_dd_vertex():
    """S_d  >  sum_i R_d[Lambda]_i Lambda^dd_i  with  R_d[Lambda] > -g[c, Lambda]:  -g F_{abc} c^b Lambda^c_i Lambda^{dd a}_i.
    Lambda^dd is external only (no propagator); its hat spinor is s_0-projected like every external spinor, so the
    Lambda slot sits in a bilinear with a constant endpoint and empty hat word."""
    T = -1.0 * MD.g * np.eye(4, dtype=complex)            # [Lambda axis, Lambda^dd axis]
    t = B.Term([B.Slot("c", "x"), B.Slot("L", "y"), B.Slot("Ld", "z")], T, bilinears=[(1, "c", [])],
               colour=[("z", "x", "y")], name="Ldd_cL")
    return B.Vertex("Ldd", [t], 1)


B.PARITY["Vd"] = 1          # V^dd is Grassmann odd
B.HAS_AXIS["Vd"] = True


def v_dd_vertex():
    """S_d  >  R_d[V_M] V^dd_M  with  R_d[V_M] > g[V_M, c]:  g F_{abc} V^b_M c^c V^{dd a}_M  (bar components; the
    external antifield is four-dimensional, so a hat V_M cannot reach it)"""
    T = 1.0 * MD.g * np.eye(4, dtype=complex)             # [V axis, V^dd axis]
    t = B.Term([B.Slot("V", "y"), B.Slot("c", "z"), B.Slot("Vd", "x")], T, colour=[("x", "y", "z")], name="Vdd_Vc")
    return B.Vertex("Vdd", [t], 1)

