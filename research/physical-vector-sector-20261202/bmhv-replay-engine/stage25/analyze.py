#!/usr/bin/env python3
"""Stage 25: read run_s1.py outputs; finite parts in physical letters.

For each output: finite part F = -2 R_1 (units 1/(16 pi^2)); external legs restricted to the BPS sector
    Lambda -> lambdabar_a (components 2, 3 = lambdabar_{+dot}, lambdabar_{-dot}),  V -> V_{+a} (V_{-a} = 0),
    momenta holomorphic: e_mu = sum_a M_{mu a} h_a,  h_a = sum_mu sig^mu_{+a} e_mu   (leg 0: b_a, leg 1: c_a),
so that d_{+a} -> i h_a.  V_{+a} enters only through f_{++} = (i/2)(d_{+1}V_{+2} - d_{+2}V_{+1}) (checked: gauge
invariance on the BPS sector).  Colour: planar coefficient per N of the induced map on a trace,
    sum_{AB} T^{AB}_{CD} t_A t_B = a t_C t_D + b t_D t_C + (non-planar),  computed numerically for gl(3), gl(4).
"""
import itertools, json, sys
from pathlib import Path
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import conventions as CV

OUT = Path(__file__).resolve().parent / "out"
SIG = [np.array(x.tolist(), dtype=complex) for x in CV.SIG]

# M: V_mu = sum_a M[mu, a] V_{+a}  when V_{-a} = 0
A = np.zeros((4, 4), dtype=complex)
for a in range(2):
    for mu in range(4):
        A[a, mu] = SIG[mu][0, a]
        A[2 + a, mu] = SIG[mu][1, a]
Minv = np.linalg.inv(A)
MH = Minv[:, :2]                       # [mu, a]

bp = sp.symbols("b1 b2")               # leg 0 holomorphic momentum
cp = sp.symbols("c1 c2")               # leg 1
lb0 = sp.symbols("lbA1 lbA2")          # lambdabar on leg 0
lb1 = sp.symbols("lbB1 lbB2")
V0 = sp.symbols("VA1 VA2")
V1 = sp.symbols("VB1 VB2")
fA, fB = sp.symbols("fA fB")


def nsimp(z, tol=1e-9):
    from fractions import Fraction
    def q(x):
        f = Fraction(x).limit_denominator(100000)
        assert abs(float(f) - x) < tol, (x, f)
        return sp.Rational(f.numerator, f.denominator)
    return q(z.real) + sp.I * q(z.imag)


# ------------------------------------------------------------------------------------------------ colour
def glN(N):
    ts = []
    for i in range(N):
        for j in range(N):
            if i < j:
                m = np.zeros((N, N), dtype=complex); m[i, j] = m[j, i] = 1 / np.sqrt(2); ts.append(m)
                m = np.zeros((N, N), dtype=complex); m[i, j] = -1j / np.sqrt(2); m[j, i] = 1j / np.sqrt(2); ts.append(m)
            elif i == j:
                m = np.zeros((N, N), dtype=complex); m[i, i] = 1; ts.append(m)
    return np.array(ts)


def planar(ck, N):
    """ck = (F triples, delta pairs) with names A, B (operator), C, D (outputs), dummies x*."""
    t = glN(N)
    d = len(t)
    F = np.einsum("aij,bjk,cki->abc", t, t, t) - np.einsum("aij,cjk,bki->abc", t, t, t)
    Fs, ds = ck
    names = sorted({x for f in Fs for x in f} | {x for p in ds for x in p} | {"A", "B"})
    letters = "".join(chr(ord("a") + i) for i in range(len(names)))
    idx = dict(zip(names, letters))
    ops = [F] * len(Fs) + [np.eye(d)] * len(ds)
    subs = ["".join(idx[x] for x in f) for f in Fs] + ["".join(idx[x] for x in p) for p in ds]
    # names not appearing: delta-free legs?  every A, B, C, D must appear
    legs = [x for x in ("C", "D") if x in names]
    out = "".join(idx[x] for x in ["A", "B"] + legs)
    T = np.einsum(",".join(subs) + "->" + out, *ops) if ops else None
    if len(legs) == 1:
        # single output: sum_AB T[A,B,C] t_A t_B = a t_C + b tr(t_C) 1
        M = np.einsum("abc,aij,bjk->cik", T, t, t)
        trs = np.einsum("cii->c", t)
        basis = [t, np.einsum("c,ik->cik", trs, np.eye(N))]
        Bm = np.array([b.reshape(-1) for b in basis]).T
        sol, *_ = np.linalg.lstsq(Bm, M.reshape(-1), rcond=None)
        assert np.abs(Bm @ sol - M.reshape(-1)).max() < 1e-8, ck
        return sol[0], 0
    # M[C, D] = sum_AB T[A,B,C,D] t_A t_B
    M = np.einsum("abcd,aij,bjk->cdik", T, t, t)
    # fit M[C,D] = a t_C t_D + b t_D t_C + c tr(t_C t_D) 1 + e tr(t_C) t_D + f t_C tr(t_D) + h tr(t_C)tr(t_D) 1
    trs = np.einsum("cii->c", t)
    basis = [np.einsum("cij,djk->cdik", t, t), np.einsum("dij,cjk->cdik", t, t),
             np.einsum("cd,ik->cdik", np.einsum("cij,dji->cd", t, t), np.eye(N)),
             np.einsum("c,dik->cdik", trs, t), np.einsum("cik,d->cdik", t, trs),
             np.einsum("c,d,ik->cdik", trs, trs, np.eye(N))]
    Bm = np.array([b.reshape(-1) for b in basis]).T
    sol, res, *_ = np.linalg.lstsq(Bm, M.reshape(-1), rcond=None)
    # macOS Accelerate raises spurious FP flags in complex matmul; a real inf/nan would fail the assert itself
    with np.errstate(all="ignore"):
        resid = np.abs(Bm @ sol - M.reshape(-1)).max()
    assert resid < 1e-8, ck
    return sol[0], sol[1]


def planar_per_N(ck):
    a3, b3 = planar(ck, 3)
    a4, b4 = planar(ck, 4)
    # a = alpha N + beta  -> alpha
    al = a4 - a3
    bl = b4 - b3
    return nsimp(al), nsimp(bl), nsimp(a3 - 3 * al), nsimp(b3 - 3 * bl)


# ------------------------------------------------------------------------------------------------ kinematics
def bps_poly(arr, shape, ext, mono):
    """arr: flattened array over external axes (Lambda: 4, V: 4, ghosts: none). mono: exponent tuple of external momenta.
    Returns sympy expression on the BPS sector."""
    arr = np.array(arr).reshape(shape)
    nE = len(ext)
    h = [bp, cp]
    # momentum monomial in holomorphic components
    mom = 1
    for j in range(nE):
        for mu in range(4):
            k = mono[4 * j + mu]
            if k:
                comp = sum(MH[mu, a] * h[j][a] for a in range(2))
                mom *= sp.expand(sp.nsimplify(0) + sum(nsimp(MH[mu, a]) * h[j][a] for a in range(2))) ** k
    # field legs
    legs_axes = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            lb = lb0 if j == 0 else lb1
            legs_axes.append({2: lb[0], 3: lb[1]})
        elif f == "V":
            Vp = V0 if j == 0 else V1
            legs_axes.append({mu: sum(nsimp(MH[mu, a]) * Vp[a] for a in range(2)) for mu in range(4)})
        else:
            legs_axes.append(None)
    axes_legs = [la for la in legs_axes if la is not None]
    tot = 0
    for idx in itertools.product(*[list(la.keys()) for la in axes_legs]):
        v = arr[idx] if axes_legs else arr
        if abs(v) < 1e-12:
            continue
        term = nsimp(complex(v))
        for la, i in zip(axes_legs, idx):
            term *= la[i]
        tot += term
    return sp.expand(tot * mom)


def load(op, ch):
    return json.load(open(OUT / f"s1_{op}_{ch}.json"))


def finite_bps(op, ch, parts=None):
    """finite part on the BPS sector, summed over the result parts (E, Delta0, and the O(xi^2) parts if present)"""
    r = load(op, ch)
    ext = r["externals"]
    res = {}
    items = []
    for part, d in r["results"].items():
        if parts is None or part in parts:
            items += list(d.items())
    merged = {}
    for ck, ent in items:
        merged.setdefault(ck, []).append(ent)
    for ck, ents in merged.items():
        ckt = json.loads(ck)
        ckt = (tuple(tuple(x) for x in ckt[0]), tuple(tuple(x) for x in ckt[1]))
        expr = 0
        pole = 0
        for mono, d in [x for ent in ents for x in ent.items()]:
            m = tuple(int(x) for x in mono.split())
            for npow, data in d.items():
                shape = data[-1]
                arr = np.array([complex(a, b) for a, b in data[:-1]])
                if npow == "1":
                    expr += bps_poly(-2 * arr, shape, ext, m)
                elif npow == "0":
                    pole += bps_poly(arr, shape, ext, m)
        res[ckt] = (sp.expand(expr), sp.expand(pole))
    return ext, res


def gauge_to_f(expr, leg):
    """write an expression linear in V_{+a}(leg) as kappa * f(leg),  f = -1/2 (h_1 V_{+2} - h_2 V_{+1})"""
    Vp = V0 if leg == 0 else V1
    h = bp if leg == 0 else cp
    X1, X2 = sp.diff(expr, Vp[0]), sp.diff(expr, Vp[1])
    gauge = sp.expand(X1 * h[0] + X2 * h[1])
    # kappa from f = -1/2 (h1 V2 - h2 V1):  d f / dV1 = h2/2, d f/dV2 = -h1/2
    kappa = sp.cancel(2 * X1 / h[1])
    ok = sp.expand(X2 + kappa * h[0] / 2) == 0
    rest = sp.expand(expr - X1 * Vp[0] - X2 * Vp[1])
    return kappa, gauge, ok, rest


if __name__ == "__main__":
    op = sys.argv[1] if len(sys.argv) > 1 else "ff"
    ch = sys.argv[2] if len(sys.argv) > 2 else "g2_LV"
    ext, res = finite_bps(op, ch)
    for ck, (expr, pole) in res.items():
        al, bl, a0, b0 = planar_per_N(ck)
        print("colour", ck, " planar/N: (C,D)", al, " (D,C)", bl, "  N^0:", a0, b0)
        print("   pole on BPS sector:", pole)
        print("   finite on BPS sector:", sp.factor(expr))
        for leg, (f, _, _) in enumerate(ext):
            if f == "V":
                kappa, gauge, ok, rest = gauge_to_f(expr, leg)
                print("   gauge variation (must be 0):", gauge, "  f-form ok:", ok, "  kappa =", sp.factor(kappa))

