"""Lane W2 session 4, item (d): K_1 on the twist-two family tr(D_n^k Z D_n^{N-k} Z) (n = (1,i,0,0), Z = A_8 + i A_9, gauge completion
to O(A_n): ea_spectra.covariant_twist_op) at x_O = 0, frame Psi, and the relation [K,P] = D + M at order hbar on the family.

K_1 = sum Upsilon^0_{K_b} (defect cycles of the pair along K_b on derivative letters, op_kern.ups(('K0', b)), s_{K_b}Psi included by
hk2_ops.setup) - {F_1^(1)(K_b), O}(0),  F_1^(1)(K_b) = -4 (b,x) N o j (t_K = 0):  one-body d_n^k[(b,x) X](0) = k (b.n) d_n^{k-1} X(0),
i.e. -{F1(K), d_n^k Z}(0) = 4 n_F k (b.n) d_n^{k-1} Z(0), n_F(A) = 2.
Output of K_1 on spin N (two-field part): linear in b, degree N in the null n, degree N-1 in the momenta: only (b.n)(i n.q1)^a (i n.q2)^{N-1-a}
(n.n = 0), fitted exactly (sympy, Gaussian rationals per log component, residual on extra points); converted to the basis
B_j^(N-1) = tr(d^j Z d^{N-1-j} Z).
Relation (L o L = 0 along (K_b, P_n), P_1 = 0, M_1 = 0; engine sign convention of Prop. prop:w2-KPops):
    K_1^(N+1) d_n - d_n K_1^(N) = -(b.n) D_1^(N)  on V_N = span{B_k^(N)},
D_1^(N) = sum Upsilon^0_Delta - 16 (hk2_ops.twist_new at theta = 0).  Units u.
usage: python3 w2s4_K1tw.py Nmax"""
import os, sys, json, time, math
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
C, K, F = HO.C, HO.K, HO.F
import cq_twist as TW, cq_ops as CO, cq_eval as V
ES = TW.ES
OUTW = os.path.join(H.OUTD, 'w2')
NV = ES.NV
BV = np.array([1, 0, 0, 0])                 # b = e_0: b.n = 1
LOGSYM = [sp.Integer(1), sp.Symbol('log2'), sp.Symbol('log3'), sp.Symbol('log5'), sp.Symbol('log7')]


def symv(v):
    return sp.expand(sum((sp.Rational(v[i][0]) + sp.I * sp.Rational(v[i][1])) * LOGSYM[i] for i in range(5)))


def symc(z):
    z = complex(z)
    return sp.nsimplify(round(z.real, 9)) + sp.I * sp.nsimplify(round(z.imag, 9))


def patch():
    F.patch()
    GV = C.GV
    inner = GV.kernel
    def kern(Xa, Xb, legs, kind):
        if isinstance(kind, tuple) and kind[0] == 'Kv':
            return K.ups(('K0', np.asarray(kind[1])), Xa, Xb, legs)['fin'], C.vzero()
        return inner(Xa, Xb, legs, kind)
    GV.kernel = kern


def nn(q):
    return 1j * complex(np.dot(NV, q))


def Bval(j, N, q1, q2):
    """B_j^(N) on the legs (Z(q1), Z(q2)) (eZ extractor: letter-on-leg zZ.eZ = 2 per letter)"""
    return complex(ES.zZ @ ES.eZ) ** 2 * (nn(q1) ** j * nn(q2) ** (N - j) + nn(q1) ** (N - j) * nn(q2) ** j)


def kmat(N, rng, cache, log=print):
    """K_1 (two-body + one-body) on V_N -> V_{N-1} in the B bases; also the tree K_0 (classical one-body)"""
    ks = list(range(N // 2 + 1))
    ops = [ES.covariant_twist_op(k, N) for k in ks]
    kd = ('Kv', tuple(BV))
    bn = complex(np.dot(BV, NV))
    nb = N                                    # (b.n) (i n.q1)^a (i n.q2)^{N-1-a}, a = 0..N-1
    npts = nb + 3
    pts = []
    while len(pts) < npts:
        q1, q2 = rng.integers(-3, 4, 4), rng.integers(-3, 4, 4)
        if abs(nn(q1)) > 0 and abs(nn(q2)) > 0:
            pts.append((q1, q2))
    A = sp.Matrix([[symc(bn * nn(q1) ** a * nn(q2) ** (N - 1 - a)) for a in range(nb)] for (q1, q2) in pts])
    cols = []
    for ik, (k, op) in enumerate(zip(ks, ops)):
        Y = []
        for (q1, q2) in pts:
            legs = [('AW', ES.eZ, q1), ('AW', ES.eZ, q2)]
            tl, tv = CO.planar_on_legs(op, legs, kd, cache=cache)
            two = symv(V.vadd(tl, V.vscale(tv, (Fraction(-1), Fraction(0)))))
            # one-body: 4 n_F k (b.n) d^{k-1} on each letter of the two-letter term (2-letter part only on two legs)
            ob = 8 * bn * (k * ES_val(k - 1, N - k, q1, q2) + (N - k) * ES_val(k, N - k - 1, q1, q2)) if N > 0 else 0
            Y.append(two + symc(ob))
        Ys = sp.Matrix(Y)
        sol = (A.H * A).LUsolve(A.H * Ys)
        res = sp.simplify(A * sol - Ys)
        assert res.is_zero_matrix, ('K_1 fit residual', N, k)
        cols.append([sp.nsimplify(sp.expand(x)) for x in sol])
        log('   K_1 spin %d, B_%d: fitted (%d points)' % (N, k, npts))
    # convert polynomial coefficients c_a (b.n)(n q1)^a (n q2)^{N-1-a} to the B^(N-1) basis
    M = sp.zeros(max(1, (N - 1) // 2 + 1), len(ks))
    for ik, c in enumerate(cols):
        for a in range(nb):
            j = min(a, N - 1 - a)
            # B_j = 4 [x^j y^{N-1-j} + x^{N-1-j} y^j]: coefficient of x^a y^{N-1-a} in B_j is 4 (8 if a = N-1-a)
            M[j, ik] += c[a] / (8 if a == N - 1 - a else 4) / (2 if a != N - 1 - a else 1)
    return M


def ES_val(a, c, q1, q2):
    """tr(d^a Z d^c Z) on the legs (two rotations), zero for negative powers"""
    if a < 0 or c < 0:
        return 0
    return complex(ES.zZ @ ES.eZ) ** 2 * (nn(q1) ** a * nn(q2) ** c + nn(q1) ** c * nn(q2) ** a)


def dmat(N):
    """d_n: V_N -> V_{N+1}: d tr(d^k Z d^{N-k} Z) = B_{k+1} + B_k (indices folded j -> min(j, N+1-j))"""
    m_in, m_out = N // 2 + 1, (N + 1) // 2 + 1
    M = sp.zeros(m_out, m_in)
    for k in range(m_in):
        for j in (k + 1, k):
            M[min(j, N + 1 - j), k] += 1
    return M


def D1mat(N, log=print):
    r = HO.twist_new(N, log=log)
    M0 = sp.Matrix([[sp.sympify(x) for x in row] for row in r['sum_Upsilon0_Delta_matrix']])
    return M0 - 16 * sp.eye(M0.shape[0])


def run(Nmax, log=print):
    HO.setup()
    patch()
    t0 = time.time()
    rng = np.random.default_rng(17)
    cache = {}
    Kn, Dn = {}, {}
    for N in range(1, Nmax + 1):
        Kn[N] = kmat(N, rng, cache, log)
        log('   K_1 spin %d done (%.0f s)' % (N, time.time() - t0))
    for N in range(0, Nmax):
        Dn[N] = D1mat(N, log)
    out = {'b': BV.tolist(), 'n': [str(x) for x in NV], 'K_1 matrices (V_N -> V_{N-1}, B bases)': {N: [[str(x) for x in row] for row in Kn[N].tolist()] for N in Kn},
           'D_1 matrices': {N: [[str(x) for x in row] for row in Dn[N].tolist()] for N in Dn}}
    rel = {}
    for N in range(0, Nmax):
        lhs = Kn[N + 1] * dmat(N) - (dmat(N - 1) * Kn[N] if N >= 1 else sp.zeros(1, 1))
        R = sp.simplify(lhs + Dn[N])                      # b.n = 1
        rel[N] = {'K1 d - d K1 + (b.n) D1': [[str(x) for x in row] for row in R.tolist()], 'holds': R.is_zero_matrix}
    out['relation [K,P] = D on V_N'] = rel
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    Nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    r = run(Nmax)
    json.dump(r, open(os.path.join(OUTW, 'S4_K1_twist.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
