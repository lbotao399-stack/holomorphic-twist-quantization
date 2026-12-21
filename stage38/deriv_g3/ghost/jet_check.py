#!/usr/bin/env python3
"""Independent check of the m+n=1 ghost-channel verdict with the exact jet algebra of stage38/s0_algebra/jet.py.

Shares only the raw graph values (engine output) with the deriv_g3 analysis.  Everything else is rebuilt here:
the dictionary engine -> jets (calibrated on the exactly known m = n = 0 results, Paper I (6.15) and (6.16)),
the two-site split (colour connectivity of the open indices), the lift (s08:eq:lift with Theorem 7.3 weights),
the pair terms of delta_1 (s07:eq:O1 and the stated (c, d f~) term), the E-term generators, and the test.

Units: 1/(16 pi^2) = 1, g = 1, kappa = delta, C <-> F (su(3)).  Field count = power of g.
Test at c = Phi^dd = 0.  There s_0 acts as Q: V_+ -> -2 lbar, lbar -> 0, lambda^dd- -> -i E, and on polynomials of
positive degree in (V, lbar) and their d_+ jets ker Q = im Q (Koszul pair).  So
    R in im s_0 |_{c=0}  <=>  Q(R - sum a_i (E-term generator)_i) = 0 for some a,
which is a small least-squares problem in the coefficients a.
Usage: python3 jet_check.py [A B ...]   (pairs of open colour indices; default 0 1 2 5 3 6)"""
import sys, json, re, itertools, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from checked_matvec import matvec
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "stage38" / "s0_algebra"))
from jet import P, fld, D, s0, F, N, NZ, EPS, fpp, E as Efull, norm, ONE, ODD   # noqa: E402
from functools import lru_cache   # noqa: E402
BD = 0   # jet index of the word's d_{+bd}; set by the calibration

I = 1j
rng = np.random.default_rng(38)

# ---------------------------------------------------------------- small jet helpers
def nf(p):
    """number of fields of each monomial -> split by field count"""
    out = {}
    for k, v in p.items():
        out.setdefault(len(k), P())[k] = v
    return {n: P(q).clean() for n, q in out.items()}

def part(p, n):
    return P({k: v for k, v in p.items() if len(k) == n}).clean()

def drop(p, names):
    return P({k: v for k, v in p.items() if all(f[0] not in names for f in k)}).clean()

def Q(p):
    """s_0 at c = Phi^dd = 0: the odd derivation V_{+a} -> -2 lbar_a (all jets), lbar -> 0"""
    r = {}
    for k, v in p.items():
        sgn = 1
        for j, f in enumerate(k):
            if f[0] == 'V':
                sg, m = norm(k[:j] + (('lb', f[1], f[2], f[3], f[4]),) + k[j + 1:])
                if sg:
                    r[m] = r.get(m, 0) + sgn * sg * v * (-2)
            if ODD[f[0]]:
                sgn = -sgn
    return P(r).clean()

def Q_ref(p):
    """the same from jet.py s0 (used once as a cross-check)"""
    return drop(s0(p), ('c', 'L'))

def contr(X, Y):   # X_a Y^a = eps^{ab} X_a Y_b
    r = P()
    for a in range(2):
        for b in range(2):
            if EPS[a, b]:
                r = r + X(a) * Y(b) * EPS[a, b]
    return r

def V(x, a, n=(0, 0)): return fld('V', x, a, n)
def lb(x, a, n=(0, 0)): return fld('lb', x, a, n)
def Dn(p, n):
    for _ in range(n[0]): p = D(p, 0)
    for _ in range(n[1]): p = D(p, 1)
    return p

FT = [fpp(e) for e in range(N)]                 # f_{++} (Phi^dd = 0 part of f~), with its (g/2) F V V part
EF = [Efull(e) for e in range(N)]               # E = nabla_a lbar^a, full
EL = [part(EF[e], 1) for e in range(N)]         # E_lin

def nab(X, a):
    """covariant d_{+a} on an adjoint-valued list: (nabla X)^e = d X^e + g F_{e b c} V^b X^c"""
    out = []
    for e in range(N):
        r = D(X[e], a)
        for (ee, b, c, f) in NZ:
            if ee == e and len(X[c]):
                r = r + V(b, a) * X[c] * f
        out.append(r)
    return out

LBV = [[lb(e, a) for e in range(N)] for a in range(2)]
NF = [nab(FT, a) for a in range(2)]                                   # nabla_a f
NNF = [[nab(NF[b], a) for b in range(2)] for a in range(2)]           # nabla_a nabla_b f
NLB = [[nab(LBV[b], a) for b in range(2)] for a in range(2)]          # nabla_a lbar_b

_S2F = [[[(NNF[a][b][e] + NNF[b][a][e]) * 0.5 for e in range(N)] for b in range(2)] for a in range(2)]
_LC1 = [[LBV[a][e] * (-2) for e in range(N)] for a in range(2)]
_LC2 = [[[(NLB[a][b][e] + NLB[b][a][e]) * (-1) for e in range(N)] for b in range(2)] for a in range(2)]
NEF = [nab(EF, a) for a in range(2)]                                   # nabla_a E

def S2f(a, b):  # nabla_(a nabla_b) f
    return _S2F[a][b]

def Lc1(a):     # lift of d_a c
    return _LC1[a]

def Lc2(a, b):  # lift of d_a d_b c = -2 nabla_(a lbar_b)
    return _LC2[a][b]

def tens(T, *idx):
    return T[idx]

# ---------------------------------------------------------------- paper formulas (units 1/16pi^2, g = 1)
@lru_cache(maxsize=None)
def K_class(A, B):
    """m = n = 0 two-letter class = Theorem 7.3 line 3 at x' = x'' (int_R1 = 1/2), read through s08:eq:lift"""
    r = P()
    for E_ in range(N):
        for F_ in range(N):
            for G in range(N):
                c1 = F[E_, A, F_] * F[F_, B, G]
                c2 = F[F_, A, E_] * F[G, B, F_]
                if abs(c1) > 1e-13:
                    r = r + contr(lambda a: NF[a][E_], lambda b: Lc1(b)[G]) * c1
                if abs(c2) > 1e-13:
                    r = r - contr(lambda a: Lc1(a)[E_], lambda b: NF[b][G]) * c2
    return r

def lift_A(A, B, bd=0):
    """word (d_{+bd} f~_A) f~_B: Theorem 7.3 line 3 with d_{x'} = (1-r1) d_{x1} + (1-r1-r2) d_{x2},
    int (1-r1) = 1/3, int (1-r1-r2) = 1/6, overall g^2/8pi^2 = 2, then s08:eq:lift"""
    r = P()
    for E_ in range(N):
        for F_ in range(N):
            for G in range(N):
                c1 = F[E_, A, F_] * F[F_, B, G]
                c2 = F[F_, A, E_] * F[G, B, F_]
                if abs(c1) > 1e-13:
                    r = r + (contr(lambda a: S2f(bd, a)[E_], lambda b: Lc1(b)[G]) * (1 / 3)
                             + contr(lambda a: NF[a][E_], lambda b: Lc2(bd, b)[G]) * (1 / 6)) * (2 * c1)
                if abs(c2) > 1e-13:
                    r = r - (contr(lambda a: Lc2(bd, a)[E_], lambda b: NF[b][G]) * (1 / 3)
                             + contr(lambda a: Lc1(a)[E_], lambda b: S2f(bd, b)[G]) * (1 / 6)) * (2 * c2)
    return r

def ffg2_paper(A, B):
    """Paper I (6.15): two-site g^2 of s_1(f~_A f~_B) at c = Phi^dd = 0"""
    r = P()
    for X in range(N):
        for Y in range(N):
            col = sum(F[A, X, U] * F[U, B, Y] + F[A, Y, U] * F[U, B, X] for U in range(N))
            if abs(col) < 1e-13:
                continue
            t = contr(lambda a: D(FT[X], a), lambda b: lb(Y, b)) * 2 + FT[X] * EF[Y] * (8 / 3) \
                - contr(lambda a: V(X, a), lambda b: D(EF[Y], b)) * (1 / 3)
            r = r + t * col
    return r

def ffg2_cov(A, B):
    """(6.15) with d -> nabla (adjoint), f = dV + (g/2)[V,V]: the covariant completion used in (6.16)"""
    r = P()
    for X in range(N):
        for Y in range(N):
            col = sum(F[A, X, U] * F[U, B, Y] + F[A, Y, U] * F[U, B, X] for U in range(N))
            if abs(col) < 1e-13:
                continue
            t = contr(lambda a: NF[a][X], lambda b: lb(Y, b)) * 2 + FT[X] * EF[Y] * (8 / 3) \
                - contr(lambda a: V(X, a), lambda b: NEF[b][Y]) * (1 / 3)
            r = r + t * col
    return r

def ffg3_paper(A, B):
    """Paper I (6.16): g^3 part of the covariant (6.15) - (1/2) chain V V E - chain V lbar f"""
    r = part(ffg2_cov(A, B), 3)
    ch = np.einsum('xu,yuw,zw->xyz', F[A], F, F[B])          # [x|y|z] = C_{AxU} C_{yUW} C_{BzW}
    C1 = ch - np.einsum('xyz->zyx', ch)                      # C_{AXU}C_Y^{UV}C_{BZV} - C_{AZU}C_Y^{UV}C_{BXV}
    C2 = np.einsum('zxy->xyz', ch) - np.einsum('yxz->xyz', ch)  # C_{AZU}C_X^{UV}C_{BYV} - C_{AYU}C_X^{UV}C_{BZV}
    for X in range(N):
        for Y in range(N):
            for Z in range(N):
                c1 = C1[X, Y, Z]
                c2 = C2[X, Y, Z]
                if abs(c1) > 1e-13:
                    r = r - contr(lambda a: V(X, a), lambda b: V(Y, b)) * EL[Z] * (0.5 * c1)
                if abs(c2) > 1e-13:
                    r = r - contr(lambda a: V(X, a), lambda b: lb(Y, b)) * part(FT[Z], 1) * c2
    return r

def s1f(B):
    """Paper I (6.19) at c = Phi^dd = 0: s_1(f~_B) = -2 C_2 (nabla lbar)_B + (C_2/2) C_{BDE} V^E lbar^D"""
    C2 = 3.0
    r = EF[B] * (-2 * C2)
    for (BB, Dd, Ee, f) in NZ:
        if BB == B:
            r = r + contr(lambda a: V(Ee, a), lambda b: lb(Dd, b)) * (C2 / 2 * f)
    return r

def onesite_A(A, B, bd=0):
    """one-site part of s_1((d f~_A) f~_B) = d(s_1 f~_A) f~_B + (d f~_A) s_1(f~_B)"""
    return D(s1f(A), bd) * FT[B] + D(FT[A], bd) * s1f(B)

@lru_cache(maxsize=None)
def Ppair(u, X):
    """pair term of delta_1(c^u f~_X) at c = 0, s07:eq:O1: -(g^2/16pi^2) C^u_EG C_XDG V^E lbar^D"""
    r = P()
    for E_ in range(N):
        for Dd in range(N):
            col = sum(F[u, E_, G] * F[X, Dd, G] for G in range(N))
            if abs(col) > 1e-13:
                r = r + contr(lambda a: V(E_, a), lambda b: lb(Dd, b)) * (-col)
    return r

@lru_cache(maxsize=None)
def Zstated(u, X, bd=0):
    """stated pair term of delta_1(c^u d_{+bd} f~_X) at c = 0:
    -(g^2/48pi^2) C^u_EG C_XD^G [(d_bd V_a^E) lbar^aD + 2 V_a^E d_bd lbar^aD + 6 (d_a V^aE) lbar_bd^D]"""
    r = P()
    for E_ in range(N):
        for Dd in range(N):
            col = sum(F[u, E_, G] * F[X, Dd, G] for G in range(N))
            if abs(col) < 1e-13:
                continue
            t = contr(lambda a: D(V(E_, a), bd), lambda b: lb(Dd, b)) \
                + contr(lambda a: V(E_, a), lambda b: D(lb(Dd, b), bd)) * 2
            divV = P()
            for a in range(2):
                for b in range(2):
                    if EPS[a, b]:
                        divV = divV + D(V(E_, b), a) * EPS[a, b]
            t = t + divV * lb(Dd, bd) * 6
            r = r + t * (-col / 3)
    return r

def pairs_A(A, B, Pf, Zf, Wf=None, bd=0):
    """c = 0 part of the cross pair terms of delta_1(s_0 O), O = (d_bd f~_A) f~_B:
    g F_Auw [ W(u;B) f^w + P(u;B) d f^w ] + g F_Buw Z(u;A) f^w,  W(u;B) = d P(u;B) - Z(u;B) unless given"""
    r = P()
    for (AA, u, w, f) in NZ:
        if AA == A:
            Wt = Wf(u, B, bd) if Wf is not None else D(Pf(u, B), bd) - Zf(u, B, bd)
            r = r + (Wt * FT[w] + Pf(u, B) * D(FT[w], bd)) * f
        if AA == B:
            r = r + Zf(u, A, bd) * FT[w] * f
    return r

def C_A(A, B, bd=0):
    """g C_{AXU} V_{+bd}^X K^U_B (connection of d_{+bd} on the open index A, carried through K)"""
    r = P()
    Ks = {}
    for (AA, X, U, f) in NZ:
        if AA == A:
            if U not in Ks:
                Ks[U] = part(K_class(U, B), 2)
            r = r + V(X, bd) * Ks[U] * f
    return r

# ---------------------------------------------------------------- engine data -> amplitude dict
LORV = {2: ['Lb0_0', 'Lb0_1', 'Vp1_0', 'Vp1_1', 'pp0_0', 'pp0_1', 'pp1_0', 'pp1_1'],
        3: ['Lb0_0', 'Lb0_1', 'Vp1_0', 'Vp1_1', 'Vp2_0', 'Vp2_1', 'pp0_0', 'pp0_1', 'pp1_0', 'pp1_1', 'pp2_0', 'pp2_1']}
LEGC = {2: ['C', 'D'], 3: ['C', 'D', 'E']}       # stage38/deriv_g3/lib38.py EXT3: L0 -> C, V1 -> D, V2 -> E
IDX = {n: {s: i for i, s in enumerate(LORV[n])} for n in (2, 3)}

_ct = {}
def colour_tensor(key, A, B, nleg):
    if (key, A, B, nleg) in _ct:
        return _ct[(key, A, B, nleg)]
    Fs, Ds = json.loads(key)
    names = sorted({n for t in Fs for n in t} | {n for d in Ds for n in d})
    letters = {n: chr(ord('a') + i) for i, n in enumerate(names)}
    ops, subs = [], []
    for t in Fs:
        ops.append(F); subs.append(''.join(letters[n] for n in t))
    for d in Ds:
        ops.append(np.eye(N)); subs.append(''.join(letters[n] for n in d))
    for o, val in (('A', A), ('B', B)):
        if o in letters:
            e = np.zeros(N); e[val] = 1
            ops.append(e); subs.append(letters[o])
    out = ''.join(letters[c] for c in LEGC[nleg])
    T = np.einsum(','.join(subs) + '->' + out, *ops, optimize=True)
    _ct[(key, A, B, nleg)] = T
    return T

def two_site(key):
    """colour network connects the open indices A and B"""
    Fs, Ds = json.loads(key)
    par = {}
    def fnd(x):
        while par.setdefault(x, x) != x:
            x = par[x]
        return x
    for grp in list(Fs) + list(Ds):
        for n in grp[1:]:
            par[fnd(n)] = fnd(grp[0])
    return fnd('A') == fnd('B')

_poly_cache = {}
def poly_terms(expr, nleg):
    key = (expr, nleg)
    if key not in _poly_cache:
        syms = sp.symbols(' '.join(LORV[nleg]))
        e = sp.expand(sp.sympify(expr, locals={s.name: s for s in syms}))
        _poly_cache[key] = [(m, complex(c)) for m, c in sp.Poly(e, *syms).terms()] if e != 0 else []
    return _poly_cache[key]

def load_amp(graphs, A, B, nleg, which):
    """which in {'two', 'one'}: amplitude {(leg colours, exponent tuple): coefficient}"""
    amp = {}
    for gl, ent in graphs.items():
        for ck, val in ent.items():
            ts = two_site(ck)
            if (which == 'two' and not ts) or (which == 'one' and ts):
                continue
            assert val['pole'] == '0', (gl, ck)
            T = colour_tensor(ck, A, B, nleg)
            nzc = np.argwhere(np.abs(T) > 1e-13)
            if not len(nzc):
                continue
            terms = poly_terms(val['fin'], nleg)
            for cidx in nzc:
                tv = T[tuple(cidx)]
                ct = tuple(int(x) for x in cidx)
                for m, c in terms:
                    k = (ct, m)
                    amp[k] = amp.get(k, 0) + tv * c
    return {k: v for k, v in amp.items() if abs(v) > 1e-12}

# ---------------------------------------------------------------- jets <-> amplitudes
class Dict:
    """lbar_a -> sum_k M[a,k] Lb_k ; V_{+a} -> Vp_{sig a} ; d_{+a} -> eta i pp_{sig a}"""
    def __init__(self, M, eta, sig):
        self.M = np.array(M, complex); self.eta = eta; self.sig = tuple(sig)
        self.sinv = tuple(sorted(range(2), key=lambda i: self.sig[i]))
        self.W = np.linalg.inv(self.M)

def jet_to_amp(p, nleg, dic):
    ix = IDX[nleg]; sg_ = dic.sig
    amp = {}
    for k, v in p.items():
        lbs = [f for f in k if f[0] == 'lb']
        Vs = [f for f in k if f[0] == 'V']
        if len(lbs) != 1 or len(Vs) != nleg - 1 or len(k) != nleg:
            raise ValueError('channel mismatch %r' % (k,))
        l = lbs[0]
        for perm in itertools.permutations(range(len(Vs))):
            for kk in range(2):
                coef = v * dic.M[l[2], kk]
                if coef == 0:
                    continue
                exps = [0] * len(LORV[nleg])
                cols = [l[1]]
                exps[kk] += 1
                exps[ix['pp0_%d' % sg_[0]]] += l[3]; exps[ix['pp0_%d' % sg_[1]]] += l[4]
                nder = l[3] + l[4]
                for leg, vi in enumerate(perm, start=1):
                    f = Vs[vi]
                    cols.append(f[1])
                    exps[ix['Vp%d_%d' % (leg, sg_[f[2]])]] += 1
                    exps[ix['pp%d_%d' % (leg, sg_[0])]] += f[3]
                    exps[ix['pp%d_%d' % (leg, sg_[1])]] += f[4]
                    nder += f[3] + f[4]
                coef = coef * (dic.eta * I) ** nder
                key = (tuple(cols), tuple(exps))
                amp[key] = amp.get(key, 0) + coef
    return {k: v for k, v in amp.items() if abs(v) > 1e-12}

def amp_to_jet(amp, nleg, dic):
    ix = IDX[nleg]; sg_ = dic.sig; si = dic.sinv
    r = {}
    sym = 1.0 / (2 if nleg == 3 else 1)
    for (cols, exps), v in amp.items():
        kk = [i for i in range(2) if exps[i]]
        assert len(kk) == 1 and exps[kk[0]] == 1
        kk = kk[0]
        n0 = (exps[ix['pp0_%d' % sg_[0]]], exps[ix['pp0_%d' % sg_[1]]])
        nder = sum(n0)
        Vfs = []
        for leg in range(1, nleg):
            b = [i for i in range(2) if exps[ix['Vp%d_%d' % (leg, i)]]]
            assert len(b) == 1
            nl = (exps[ix['pp%d_%d' % (leg, sg_[0])]], exps[ix['pp%d_%d' % (leg, sg_[1])]])
            nder += sum(nl)
            Vfs.append(('V', cols[leg], si[b[0]], nl[0], nl[1]))
        for a in range(2):
            c = v * dic.W[kk, a] * sym / (dic.eta * I) ** nder
            if abs(c) < 1e-15:
                continue
            sg, m = norm(tuple(Vfs) + (('lb', cols[0], a, n0[0], n0[1]),))
            if sg:
                r[m] = r.get(m, 0) + sg * c
    return P(r).clean(1e-12)

def rel(a, b):
    return float((a - b).nrm() / max(b.nrm(), 1e-30))

def lstsq(cols, target):
    """least squares of a jet polynomial on jet-polynomial columns: (coefficients, residual, |target|)"""
    keys = set(target)
    for c in cols:
        keys |= set(c)
    rows = {k: i for i, k in enumerate(keys)}
    def vec(p):
        v = np.zeros(len(rows), complex)
        for k, c in p.items():
            v[rows[k]] = c
        return v
    b = vec(target)
    if not cols:
        return np.zeros(0), float(np.linalg.norm(b)), float(np.linalg.norm(b))
    Am = np.array([vec(c) for c in cols]).T
    x, *_ = np.linalg.lstsq(Am, b, rcond=None)
    return x, float(np.linalg.norm(matvec(Am, x) - b)), float(np.linalg.norm(b))

# ---------------------------------------------------------------- colour bases (F and delta) for the generators
def basis4(A, B):
    """invariants T[x, z] with open A, B: delta delta (3) and F F (3)"""
    d = np.eye(N)
    return [d[A, B] * d, np.outer(d[A], d[B]), np.outer(d[B], d[A]),
            np.einsum('u,uxz->xz', F[A, B], F), np.einsum('xu,uz->xz', F[A], F[:, B, :]),
            np.einsum('zu,ux->xz', F[A], F[:, B, :])]

def basis5(A, B):
    """invariants T[x, y, z] with open A, B: trees of three F (15) and delta F (10)"""
    d = np.eye(N)
    ext = ['A', 'B', 'x', 'y', 'z']
    vecs = {'A': d[A], 'B': d[B]}
    def ev(spec):
        names = sorted({n for t in spec for n in t})
        letters = {n: chr(ord('a') + i) for i, n in enumerate(names)}
        ops, subs = [], []
        for t in spec:
            ops.append(F if len(t) == 3 else d); subs.append(''.join(letters[n] for n in t))
        for o in ('A', 'B'):
            ops.append(vecs[o]); subs.append(letters[o])
        return np.einsum(','.join(subs) + '->' + ''.join(letters[c] for c in 'xyz'), *ops, optimize=True)
    Ts = []
    for mid in ext:
        rest = [e for e in ext if e != mid]
        for (p1, p2), (q1, q2) in [((rest[0], rest[1]), (rest[2], rest[3])), ((rest[0], rest[2]), (rest[1], rest[3])),
                                   ((rest[0], rest[3]), (rest[1], rest[2]))]:
            Ts.append(ev([(p1, p2, 'u'), (mid, 'u', 'v'), (q1, q2, 'v')]))
    for i, j in itertools.combinations(ext, 2):
        Ts.append(ev([(i, j), tuple(e for e in ext if e not in (i, j))]))
    return [T for T in Ts if np.abs(T).max() > 1e-12]

JETS = {0: [(0, 0)], 1: [(1, 0), (0, 1)], 2: [(2, 0), (1, 1), (0, 2)]}

def gens_E(A, B):
    """E-terms (images of lambda^dd- X): tied X1 d^j E (2 and 3 fields) and X2 d^j E_lin (3 fields), all components"""
    G1, G2 = [], []
    for T in basis4(A, B):
        nz = np.argwhere(np.abs(T) > 1e-13)
        for a in range(2):
            for k in range(3):
                for j1 in JETS[2 - k]:
                    for j2 in JETS[k]:
                        g = P()
                        for (x, z) in nz:
                            g = g + V(x, a, j1) * Dn(EF[z], j2) * T[x, z]
                        G1.append(g)
    for T in basis5(A, B):
        nz = np.argwhere(np.abs(T) > 1e-13)
        for a in range(2):
            for b in range(2):
                for which in range(3):
                    for dd in range(2):
                        jj = [(0, 0)] * 3
                        jj[which] = (1, 0) if dd == 0 else (0, 1)
                        g = P()
                        for (x, y, z) in nz:
                            g = g + V(x, a, jj[0]) * V(y, b, jj[1]) * Dn(EL[z], jj[2]) * T[x, y, z]
                        G2.append(g)
    return G1, G2

def pair_colours(u, X):
    """4-index F/delta invariants T[E, D] with open (u, X)"""
    d = np.eye(N)
    return [d[u, X] * d, np.outer(d[u], d[X]), np.outer(d[X], d[u]), np.einsum('w,wed->ed', F[u, X], F),
            np.einsum('ew,wd->ed', F[u], F[:, X, :]), np.einsum('dw,we->ed', F[u], F[:, X, :])]

def lor_P(E_, Dd, bd):
    return contr(lambda a: V(E_, a), lambda b: lb(Dd, b))

def lor_Z(E_, Dd, bd):
    """the four independent Lorentz structures with one d_{+bd}: (d_bd V_a) lbar^a, V_a d_bd lbar^a,
    (d_a V^a) lbar_bd, V_bd (d_a lbar^a)"""
    divV = P()
    for a in range(2):
        for b in range(2):
            if EPS[a, b]:
                divV = divV + D(V(E_, b), a) * EPS[a, b]
    return [contr(lambda a: D(V(E_, a), bd), lambda b: lb(Dd, b)),
            contr(lambda a: V(E_, a), lambda b: D(lb(Dd, b), bd)),
            divV * lb(Dd, bd),
            V(E_, bd) * EL[Dd]]

def pair_gen(t, lor, j):
    """pair-term generator: colour structure t, Lorentz structure j of lor"""
    @lru_cache(maxsize=None)
    def f(u, X, bd=0):
        T = pair_colours(u, X)[t]
        r = P()
        for (E_, Dd) in np.argwhere(np.abs(T) > 1e-13):
            val = lor(int(E_), int(Dd), bd)
            r = r + (val[j] if isinstance(val, list) else val) * T[E_, Dd]
        return r
    return f

# ---------------------------------------------------------------- main
def calibrate(d36, A, B):
    """fit M (lbar map) for each (eta, sig) on the m = n = 0 g^2 two-site data against Paper I (6.15)"""
    amp2 = load_amp(d36['g2_LV'], A, B, 2, 'two')
    p2 = part(ffg2_paper(A, B), 2)
    best = None
    for eta in (1, -1):
        for sig in ((0, 1), (1, 0)):
            cols = []
            for a in range(2):
                for kk in range(2):
                    Mab = np.zeros((2, 2)); Mab[a, kk] = 1
                    dic = Dict(np.eye(2), eta, sig); dic.M = Mab
                    cols.append(jet_to_amp(p2, 2, dic))
            keys = sorted(set(amp2) | {k for c in cols for k in c})
            Am = np.array([[c.get(k, 0) for k in keys] for c in cols]).T
            bv = np.array([amp2.get(k, 0) for k in keys])
            x, *_ = np.linalg.lstsq(Am, bv, rcond=None)
            res = float(np.linalg.norm(matvec(Am, x) - bv) / np.linalg.norm(bv))
            print('  calibration eta=%+d sig=%s: rel resid %.3e' % (eta, sig, res))
            if best is None or res < best[0]:
                best = (res, eta, sig, x.reshape(2, 2))
    res, eta, sig, M = best
    return Dict(M, eta, sig), res

def main():
    t0 = time.time()
    args = [int(x) for x in sys.argv[1:]] or [0, 1, 2, 5, 3, 6]
    ABs = list(zip(args[0::2], args[1::2]))
    out = {'pairs_AB': ABs, 'units': '1/(16 pi^2) = 1, g = 1, kappa = delta, C = F of su(3)'}
    d36 = json.load(open(ROOT / 'stage36/ch3_2_3_5/out/ff_offshell.json'))
    d3m = json.load(open(HERE.parent / 'out/g3_-_-.json'))
    dA2 = json.load(open(HERE.parent / 'out/g2_0_-.json'))
    dA3 = json.load(open(HERE.parent / 'out/g3_0_-.json'))
    # fast Q against jet.py s0
    probe = part(lift_A(0, 1, 0), 3)
    out['Q_vs_jet_s0'] = rel(Q(probe), Q_ref(probe))
    print('fast Q vs jet.py s0: %.2e' % out['Q_vs_jet_s0'])

    dic, res = calibrate(d36, *ABs[0])
    bd = dic.sinv[0]        # jet index of the engine's d_{+0}
    out['calibration'] = {'eta': dic.eta, 'sig': dic.sig, 'bd_jet': bd, 'rel_resid_g2_m0': res,
                          'M': [[[float(z.real), float(z.imag)] for z in row] for row in dic.M]}
    print('calibration: eta=%d sig=%s M=%s  rel resid %.2e  (bd_jet=%d)' % (dic.eta, dic.sig,
          np.round(dic.M, 10).tolist(), res, bd))
    sys.stdout.flush()

    def tag(p, t):
        return P({(('#', t, -1, 0, 0),) + k: v for k, v in p.items()})

    for (A, B) in ABs:
        rec = {}
        # --- m = n = 0 controls, no free parameter
        j2 = amp_to_jet(load_amp(d36['g2_LV'], A, B, 2, 'two'), 2, dic)
        rec['m0_g2_vs_(6.15)'] = rel(j2, part(ffg2_paper(A, B), 2))
        j3 = amp_to_jet(load_amp(d3m['E'], A, B, 3, 'two'), 3, dic)
        p3 = ffg3_paper(A, B)
        rec['m0_g3_vs_(6.16)'] = rel(j3, p3)
        # --- word A, one-site part against (6.19)
        os_ = onesite_A(A, B, bd)
        oA2 = amp_to_jet(load_amp(dA2['E'], A, B, 2, 'one'), 2, dic)
        oA3 = amp_to_jet(load_amp(dA3['E'], A, B, 3, 'one'), 3, dic)
        rec['A_onesite_g2_vs_(6.19)'] = rel(oA2, part(os_, 2))
        rec['A_onesite_g3_vs_(6.19)'] = rel(oA3, part(os_, 3))
        # --- word A, two-site part
        T2 = amp_to_jet(load_amp(dA2['E'], A, B, 2, 'two'), 2, dic)
        T3 = amp_to_jet(load_amp(dA3['E'], A, B, 3, 'two'), 3, dic)
        L = lift_A(A, B, bd)
        L2, L3 = part(L, 2), part(L, 3)
        CA = C_A(A, B, bd)
        Pr3 = part(pairs_A(A, B, Ppair, Zstated, bd=bd), 3)
        G1, G2 = gens_E(A, B)
        Ecols = [tag(Q(part(g, 2)), 2) + tag(Q(part(g, 3)), 3) for g in G1] + [tag(Q(part(g, 3)), 3) for g in G2]
        def run(t2, t3, extra=()):
            return lstsq(Ecols + list(extra), tag(Q(t2), 2) + tag(Q(t3), 3))
        def rr(x, r, n):
            return {'resid': r, 'norm': n, 'rel': r / max(n, 1e-30)}
        # (I) the verdict: T - pairs(P paper, Z stated, W = dP - Z) - lift + g C V K  in  im s_0 at c = 0
        rec['I_verdict'] = rr(*run(T2 - L2, T3 - Pr3 - L3 + CA))
        # (I') coefficient of g C V K free
        x, r, n = run(T2 - L2, T3 - Pr3 - L3, extra=[tag(Q(CA), 3) * (-1)])
        rec['I_coef_of_CVK'] = {'coef': [float(x[-1].real), float(x[-1].imag)], 'rel': r / n}
        # (I'') without the obstruction, and other choices of Z
        rec['I_without_CVK'] = rr(*run(T2 - L2, T3 - Pr3 - L3))
        for name, Zf in (('Z=0', lambda u, X, b: P()), ('Z=dP', lambda u, X, b: D(Ppair(u, X), b)),
                         ('Z=dP/2', lambda u, X, b: D(Ppair(u, X), b) * 0.5)):
            Prz = part(pairs_A(A, B, Ppair, Zf, bd=bd), 3)
            rec['I_with_CVK_' + name] = rr(*run(T2 - L2, T3 - Prz - L3 + CA))
        # (II) P paper, Z and W free (Lorentz covariant, F/delta colour): is g C V K removable?
        Pnat3 = part(pairs_A(A, B, Ppair, lambda u, X, b: P(), Wf=lambda u, X, b: P(), bd=bd), 3)   # P d f part
        extra = []
        zero = lambda u, X, b=0: P()
        for t in range(6):
            for j in range(4):
                gz = pair_gen(t, lor_Z, j)
                extra.append(tag(Q(part(pairs_A(A, B, zero, gz, Wf=zero, bd=bd), 3)), 3) * (-1))
                extra.append(tag(Q(part(pairs_A(A, B, zero, zero, Wf=gz, bd=bd), 3)), 3) * (-1))
        rec['II_ZW_free_without_CVK'] = rr(*run(T2 - L2, T3 - Pnat3 - L3, extra=extra))
        rec['II_ZW_free_with_CVK'] = rr(*run(T2 - L2, T3 - Pnat3 - L3 + CA, extra=extra))
        # (II') P free as well
        extraP = []
        for t in range(6):
            gp = pair_gen(t, lor_P, 0)
            extraP.append(tag(Q(part(pairs_A(A, B, gp, zero, Wf=zero, bd=bd), 3)), 3) * (-1))
        rec['II_PZW_free_without_CVK'] = rr(*run(T2 - L2, T3 - L3, extra=extra + extraP))
        rec['norms'] = {'T2': T2.nrm(), 'T3': T3.nrm(), 'L3': L3.nrm(), 'CVK': CA.nrm(), 'Q(CVK)': Q(CA).nrm(),
                        'pairs3': Pr3.nrm(), 'n_Ecols': len(Ecols), 'n_ZW': len(extra)}
        # word B = f~_A (d f~_B) = word A with A <-> B: engine data of both words, as jets
        dB3 = json.load(open(HERE.parent / 'out/g3_-_0.json')) if 'dB3' not in globals() else globals()['dB3']
        globals()['dB3'] = dB3
        TB3 = amp_to_jet(load_amp(dB3['E'], B, A, 3, 'two'), 3, dic)
        rec['wordB(B,A)_vs_wordA(A,B)_g3'] = rel(TB3, T3)
        out['AB_%d_%d' % (A, B)] = rec
        print('(A,B)=(%d,%d) %.0fs:' % (A, B, time.time() - t0), json.dumps(rec, indent=1, default=float))
        sys.stdout.flush()
    out['seconds'] = time.time() - t0
    (HERE / 'out').mkdir(exist_ok=True)
    json.dump(out, open(HERE / 'out' / 'jet_check.json', 'w'), indent=1, default=float)
    print('seconds %.1f' % out['seconds'])

if __name__ == '__main__':
    main()
