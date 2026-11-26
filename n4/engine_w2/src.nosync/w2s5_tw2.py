"""Lane W2 session 5, item (b): Q_1, S_1 on the scalar twist-two family and {Q,S} = sigma (c_D D + M + R) at order hbar on V_N.

Supercharges: weight vectors.  xi_w = projection of the su(1|1) xi (w2_su11QS.find_xi_eta) on the joint eigenspace of the Cartan generators
H_p = 1/2 s[a] sb[b] (planes p = (0,1),(2,3),(4,5),(6,7),(8,9)) with the weight of PSI minus the weight of Z = A_8 + i A_9; eta_w = the
component of eta in Sigma^* that carries Lambda_0(eta) psi = s Z (joint eigenspace).  Then Lambda_0(xi_w) Z = q psi, Q_0 psi = 0,
Lambda_0(eta_w) psi = s Z, and by the weights rho(zZ) rho(n) eta_w = 0 (S_0 kills d_n^k Z at x_O = 0) and S_0 d_n^b psi = (s + b s') d_n^b Z,
  s' = (1/2) sum_{M in V, N in perp} [sum_mu n^mu (PSI, s[M] sb[N] s[mu] eta_w)] (n_M zZ_N)-component      (T4 term of S^(1)(rho(e_mu) eta),
       S^(1)(eta) = s0(eta) + x^mu S^(1)(rho(e_mu) eta); rule {int c A lam^*, lam_zeta} = (c zeta).A of the s0 calibration, task TK1).
Family: B_k = tr(d^k Z d^{N-k} Z) (V_N), M_c = tr(d^c Z d^{N-c} psi) (W_N), d = d_n, n = (1, i, 0, 0) (ea_spectra.NV), gauge completion to O(A_n).
Kernels (two-letter, exact): Q_1 on B_k -> M_c (op_kern.ups(('xi', xi_w)) via cq_ops.planar_on_legs on the covariant operators),
S_1 on M_c -> B_j (op_kern.ups(('eta0', eta_w)), position part as momentum injection); outputs fitted exactly in (i n.q1)^a (i n.q2)^{N-a}.
One-body (derived, frame Psi action side): Q_1: -c_xi q on every Z letter, c_xi = th^xi_perp + L - 79/12;
S_1 on d^b psi: -(c_eta s + th^eta_perp b s') d^b Z, c_eta = th^eta_perp - 3L + 3/2 (F_1(eta) = x^mu (L-79/12)(T1+T2)(rho_mu eta) - (3L-3/2) s0
- 5/2 u0 + th^eta_V S^V + th^eta_perp S^perp; the T1, T2, u0, S^V parts do not act on d^b psi in this sector, by the weights).
Relation (L o L = 0, arity two along (xi,eta), order hbar; S_0 V_N = S_1 V_N = 0 by the weights):  S_0 Q_1 + S_1 Q_0 = sigma c_D D_1 on V_N,
D_1^(N) = sum Upsilon^0_Delta - 16 (w2s4_K1tw.D1mat).  Classical check: S_0 Q_0 = -(c_D D_0 + M_0 + R_0) on V_N.
usage: python3 w2s5_tw2.py tree | kern Nmax | rel Nmax"""
import os, sys, json, time, math
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
import w2_su11QS as SQ
C, K, F = HO.C, HO.K, HO.F
import cq_ops as CO, cq_eval as V
import ea_spectra as ES
OUTW = os.path.join(H.OUTD, 'w2')
SB, SS = SQ.SB, SQ.SS
S11 = SQ.S11
PLANES = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]
HS = [0.5 * (SS[a] @ SB[b]) for a, b in PLANES]           # on Sigma
HSS = [0.5 * (SB[a] @ SS[b]) for a, b in PLANES]          # on Sigma^*
import cq_fsl2 as FSL
NV = np.array([1, -1j, 0, 0], dtype=complex)        # null direction aligned with PSI (cq_fsl2); ea_spectra.NV = (1, i, 0, 0) is not
zZ, eZ, PSI = S11.zZ, S11.eZ, np.asarray(S11.PSI, dtype=complex)
LOGSYM = [sp.Integer(1), sp.Symbol('log2'), sp.Symbol('log3'), sp.Symbol('log5'), sp.Symbol('log7')]
Ls = sp.Symbol('log3') - sp.Symbol('log2')
thx, the = SQ.thx, SQ.the


def symv(v):
    return sp.expand(sum((sp.Rational(v[i][0]) + sp.I * sp.Rational(v[i][1])) * LOGSYM[i] for i in range(5)))


def symc(z):
    z = complex(z)
    return sp.nsimplify(round(z.real, 9)) + sp.I * sp.nsimplify(round(z.imag, 9))


def proj(v, Hl, w):
    """projection of v on the joint eigenspace of the commuting Hl with eigenvalues w"""
    P = np.eye(len(v), dtype=complex)
    for h, x in zip(Hl, w):
        ev = np.linalg.eigvals(h)
        for e in sorted(set(np.round(ev, 9))):
            if abs(e - x) > 1e-6:
                P = P @ (h - e * np.eye(len(v))) / (x - e)
    return P @ v


def weight(v, Hl):
    return [complex(np.round(np.vdot(v, h @ v) / np.vdot(v, v), 9)) for h in Hl]


def integral(v):
    for m in range(1, 65):
        w = m * v
        if np.allclose(w.real, np.rint(w.real), atol=1e-9) and np.allclose(w.imag, np.rint(w.imag), atol=1e-9):
            return np.rint(w.real) + 1j * np.rint(w.imag), m
    raise ValueError('no integral multiple')


def weight_vectors():
    xi, eta, _ = SQ.find_xi_eta()
    import itertools
    out = {}
    for wx in itertools.product(*[sorted(set(np.round(np.linalg.eigvals(h), 9))) for h in HS]):
        xw = proj(np.asarray(xi, dtype=complex), HS, wx)
        if np.abs(xw).max() < 1e-9:
            continue
        rz = sum(zZ[i] * (SB[4 + i] @ xw) for i in range(6))
        if np.abs(rz).max() > 1e-9:
            assert 'xi' not in out, 'two weight components of xi act on Z'
            assert np.allclose(rz, PSI), 'rho(zZ) xi_w != PSI'
            out['xi'] = xw; out['w_xi'] = list(wx)
    xw = out['xi']
    # eta_w: component of eta on the joint eigenspace of HSS carrying (PSI, s[J] eta) = s zZ_J
    evs = [sorted(set(np.round(np.linalg.eigvals(h), 9))) for h in HSS]
    best = None
    import itertools
    for wv in itertools.product(*evs):
        ew = proj(np.asarray(eta, dtype=complex), HSS, wv)
        if np.abs(ew).max() < 1e-9:
            continue
        cv = np.array([complex(PSI @ (SS[4 + J] @ ew)) for J in range(6)])
        if np.abs(cv).max() > 1e-9:
            assert best is None, 'two weight components act on psi'
            best = (ew, wv, cv)
    ew, wv, cv = best
    xw, mx = integral(xw)
    ew, me = integral(ew)
    se = complex(cv @ eZ / (zZ @ eZ)) * me
    assert np.allclose(cv * me, se * zZ)
    q = SQ.PSIcoef(sum(zZ[i] * (SB[4 + i] @ xw) for i in range(6)))
    return {'xi': xw, 'eta': ew, 'w_xi': out['w_xi'], 'w_eta': list(wv), 'q': q, 's': -1 * se, 'n_eta': -1,
            'pairing': complex(xw @ ew), 'rescale': (mx, me)}


def s_prime(ew, n=NV):
    """s' of S_0 d_n^b psi = (s + b s') d_n^b Z (T4 term of x^mu S^(1)(rho(e_mu) eta), n_eta = -1 as s0)"""
    c = np.zeros((4, 6), dtype=complex)
    for M in range(4):
        for N in range(4, 10):
            c[M, N - 4] = sum(n[mu] * complex(PSI @ (SS[M] @ (SB[N] @ (SS[mu] @ ew)))) for mu in range(4))
    # expected c[M, N] = kappa n_M zZ_N ; coefficient of d_n Z = n^M d_M (zZ.A): read along n_M zZ_N
    tgt = np.outer(n, zZ)
    kappa = complex(np.vdot(tgt, c) / np.vdot(tgt, tgt))
    resid = float(np.abs(c - kappa * tgt).max())
    # Lambda^{T4} lam_zeta = (1/2) sum c_MN d_M A_N; d_n Z = sum n_M zZ_N d_M A_N ... with the Z-extraction (eZ) of the letter
    sp_ = 0.5 * kappa                   # rule {int Phi_a lam*_a, lam_zeta} = Phi.zeta (s0: -sum (zeta, rho(e_J) eta) A_J, task TK1); T4 = +(1/2) int dA (X, lam*)
    return sp_, resid, kappa


def tree(log=print):
    HO.setup()
    wv = weight_vectors()
    xi, eta = wv['xi'], wv['eta']
    sp_, resid, kappa = s_prime(eta)
    import w2s5_su11 as S5
    lt = S5.letter_tree(xi, eta)
    bf = S5.bracket_fit(xi, eta, log)
    om, rr = bf['omega'], bf['r']
    # eigenvalue of omega on n (both conventions)
    mn = [complex(np.vdot(NV, om @ NV) / np.vdot(NV, NV)), complex(np.vdot(NV, om.T @ NV) / np.vdot(NV, NV))]
    isn = [bool(np.allclose(om @ NV, mn[0] * NV)), bool(np.allclose(om.T @ NV, mn[1] * NV))]
    cD = bf['c_D']
    # classical relation on V_N: q (2 s + N s') = -(c_D (4 + 2N) + N m_n + 2 R_0(Z)), R_0(Z) from the su(1|1) letter identity
    sig = complex(lt['mu = tr M / 6']) / (cD * 2)
    R0Z = complex(lt['S_0 Q_0 Z coefficient']) / sig - cD * 2
    q, s = wv['q'], wv['s']
    chk = {}
    for k, m in enumerate(mn):
        lhs = [q * (2 * s + N * sp_) for N in range(4)]
        rhs = [sig * (cD * (4 + 2 * N) + N * m + 2 * R0Z) for N in range(4)]
        chk['m_n convention %d' % k] = {'q(2s + N s\')': [str(np.round(x, 9)) for x in lhs], 'sigma (c_D D_0 + M_0 + R_0)': [str(np.round(x, 9)) for x in rhs],
                                       'equal': bool(np.allclose(lhs, rhs))}
    res = {'xi_w': str(xi.tolist()), 'eta_w': str(eta.tolist()), 'w_xi': str(wv['w_xi']), 'w_eta': str(wv['w_eta']), 'q': str(q), 's': str(s),
           '(xi,eta)': str(wv['pairing']), 'rescale': str(wv['rescale']), "s'": str(np.round(sp_, 12)), "s' fit residual (c_MN along n_M zZ_N)": resid,
           'Q_0 Zbar max (weight vector: 0 expected)': lt['Q_0 Zbar = lambda_{rho(zbar) xi} (max abs)'],
           'rho(zZ) rho(n) eta_w max': float(np.abs(sum(zZ[i] * (SB[4 + i] @ (sum(NV[m] * (SS[m] @ eta) for m in range(4)))) for i in range(6))).max()),
           'tree sym isotropic': lt['M sym part isotropic'], 'sigma': str(np.round(sig, 12)), 'R_0(Z)': str(np.round(R0Z, 12)),
           'bracket c_D': str(cD), 'fit residual': bf['fit residual'], 'omega': str(np.round(om, 9).tolist()), 'm_n (two conventions)': str(mn),
           'n eigenvector of omega / omega^T': isn, 'classical relation on V_N': chk}
    return res




# ------------------------------------------------------------------------------------------------ two-letter kernels on the family
def Zk(m):
    return ('AW', zZ, FSL.nullpoly(NV, m))


def Pk(m):
    return ('lamP', PSI, FSL.nullpoly(NV, m))


def An(m):
    return ('AV', NV, FSL.nullpoly(NV, m))


def covariant_twist_op(k, N):
    """tr(D^k Z D^{N-k} Z) to first order in A_n with the su(1|1) letter Z = A_8 + i A_9 (ea_spectra.covariant_twist_op uses A_4 + i A_5)"""
    op = [(1, [Zk(k), Zk(N - k)])]
    for i in range(k):
        c = math.comb(k, i + 1)
        op.append((c, [An(i), Zk(k - 1 - i), Zk(N - k)]))
        op.append((-c, [Zk(k - 1 - i), An(i), Zk(N - k)]))
    for i in range(N - k):
        c = math.comb(N - k, i + 1)
        op.append((c, [Zk(k), An(i), Zk(N - k - 1 - i)]))
        op.append((-c, [Zk(k), Zk(N - k - 1 - i), An(i)]))
    return op


def covariant_mixed_op(a, b):
    """tr(D^a Z D^b psi) to first order in A_n (D = d + [A, -]); one fermion: no reordering signs"""
    op = [(1, [Zk(a), Pk(b)])]
    for i in range(a):
        c = math.comb(a, i + 1)
        op.append((c, [An(i), Zk(a - 1 - i), Pk(b)]))
        op.append((-c, [Zk(a - 1 - i), An(i), Pk(b)]))
    for i in range(b):
        c = math.comb(b, i + 1)
        op.append((c, [Zk(a), An(i), Pk(b - 1 - i)]))
        op.append((-c, [Zk(a), Pk(b - 1 - i), An(i)]))
    return op


def patch_kernels():
    GV = C.GV
    if getattr(GV, '_w2s5', False):
        return
    inner = GV.kernel
    def kern(Xa, Xb, legs, kind):
        if isinstance(kind, tuple) and kind[0] in ('xi', 'eta0'):
            return K.ups((kind[0], np.asarray(kind[1])), Xa, Xb, legs)['fin'], C.vzero()
        if kind == 'D0':
            return K.ups(('D0',), Xa, Xb, legs)['fin'], C.vzero()
        return inner(Xa, Xb, legs, kind)
    GV.kernel = kern
    GV._w2s5 = True


def nullq(rng, ntry=400):
    """null Gaussian-integer momenta q with an on-shell psi polarisation (PSI.u(q) != 0) and n.q != 0"""
    out = []
    base = [np.asarray(v, dtype=complex) for v in S11.NULLS]
    for v in base:
        for m in (1, 2, -1, 3, 1j, -2):
            q = m * v
            if abs(complex(NV @ q)) > 1e-9 and abs(S11.lol('psi', q)) > 1e-9:
                out.append(q)
    return out


def fit_onto(values, basis_vals):
    """exact fit values[p] = sum_b K_b basis_vals[p][b] per log component (sympy, Gaussian rationals); residual asserted 0"""
    A = sp.Matrix([[symc(x) for x in row] for row in basis_vals])
    Y = sp.Matrix(values)
    sol = (A.H * A).LUsolve(A.H * Y)
    sol = sp.Matrix([sp.expand(x) for x in sol])          # LUsolve leaves large unexpanded entries (N = 3: ~10^5 characters)
    res = sp.expand(A * sol - Y)                           # expand, not simplify: sp.simplify on the unexpanded residual did not finish in 3.5 h at N = 3
    assert res.is_zero_matrix, 'fit residual nonzero'
    return [sp.nsimplify(x) for x in sol]


def kern(Nmax, log=print):
    HO.setup()
    patch_kernels()
    tr = json.load(open(os.path.join(OUTW, 'S5_tw2_tree.json')))
    xi = np.array(eval(tr['xi_w'])); eta = np.array(eval(tr['eta_w']))
    rng = np.random.default_rng(23)
    nq = nullq(rng)
    fn = os.path.join(OUTW, 'S5_tw2_kern.json')
    done = json.load(open(fn)) if os.path.exists(fn) else {}
    cache = {}
    t0 = time.time()
    for N in range(0, Nmax + 1):
        Bops = [(k, covariant_twist_op(k, N)) for k in range(N // 2 + 1)]
        Mops = [(c, covariant_mixed_op(c, N - c)) for c in range(N + 1)]
        Bbasis = [[Zk(k), Zk(N - k)] for k in range(N // 2 + 1)]
        Mbasis = [[Zk(c), Pk(N - c)] for c in range(N + 1)]
        # Q_1 on B_k -> M_c: legs (Z(q1), psi(q2)), q2 null
        key = 'Q N%d' % N
        if key not in done:
            pts = []
            while len(pts) < len(Mbasis) + 3:
                q1 = rng.integers(-3, 4, 4).astype(complex)
                q2 = nq[rng.integers(0, len(nq))]
                if abs(complex(NV @ q1)) > 0:
                    pts.append((q1, q2))
            cols = {}
            for k, op in Bops:
                vals, bv = [], []
                for (q1, q2) in pts:
                    legs = [('AW', eZ, q1), ('lamP', S11.onshell_u(q2), q2)]
                    tl, tv = CO.planar_on_legs(op, legs, ('xi', tuple(xi)), cache=cache)
                    vals.append(symv(V.vadd(tl, V.vscale(tv, (Fraction(-1), Fraction(0))))))
                    bv.append([CO.trace_on_legs(b, legs) for b in Mbasis])
                cols['B%d' % k] = [str(x) for x in fit_onto(vals, bv)]
                log('   Q_1 N=%d B_%d -> M: %s (%.0f s)' % (N, k, cols['B%d' % k], time.time() - t0))
            done[key] = cols
            json.dump(done, open(fn, 'w'), indent=1)
        # S_1 on M_c -> B_j: legs (Z(q1), Z(q2))
        key = 'S N%d' % N
        if key not in done:
            pts = []
            while len(pts) < len(Bbasis) + 3:
                q1 = rng.integers(-3, 4, 4).astype(complex); q2 = rng.integers(-3, 4, 4).astype(complex)
                if abs(complex(NV @ q1)) > 0 and abs(complex(NV @ q2)) > 0:
                    pts.append((q1, q2))
            cols = {}
            for c, op in Mops:
                vals, bv = [], []
                for (q1, q2) in pts:
                    legs = [('AW', eZ, q1), ('AW', eZ, q2)]
                    tl, tv = CO.planar_on_legs(op, legs, ('eta0', tuple(eta)), cache=cache)
                    vals.append(symv(V.vadd(tl, V.vscale(tv, (Fraction(-1), Fraction(0))))))
                    bv.append([CO.trace_on_legs(b, legs) for b in Bbasis])
                cols['M%d' % c] = [str(x) for x in fit_onto(vals, bv)]
                log('   S_1 N=%d M_%d -> B: %s (%.0f s)' % (N, c, cols['M%d' % c], time.time() - t0))
            done[key] = cols
            json.dump(done, open(fn, 'w'), indent=1)
    return done


def rel(Nmax, log=print):
    """S_0 Q_1 + S_1 Q_0 = sigma c_D D_1 on V_N (B basis, coefficient columns), one-body terms derived, theta^eta = 77/12 + 2L - theta^xi"""
    tr = json.load(open(os.path.join(OUTW, 'S5_tw2_tree.json')))
    kn = json.load(open(os.path.join(OUTW, 'S5_tw2_kern.json')))
    k1 = json.load(open(os.path.join(OUTW, 'S4_K1_twist.json')))
    q = symc(complex(tr['q'])); s = symc(complex(tr['s'])); cD = symc(complex(tr['bracket c_D'])); sig = symc(complex(tr['sigma']))
    spr = symc(complex(tr["s'"]))                       # S_0 d^b psi = (s + b s') d^b Z
    c_xi = thx + Ls - sp.Rational(79, 12)
    c_eta = the - 3 * Ls + sp.Rational(3, 2)
    REL = sp.Rational(77, 12) + 2 * Ls - thx
    out = {}
    for N in range(0, Nmax + 1):
        nV, nW = N // 2 + 1, N + 1
        Q0 = sp.zeros(nW, nV); S0 = sp.zeros(nV, nW)
        for k in range(nV):
            Q0[k, k] += q; Q0[N - k, k] += q
        S1ob = sp.zeros(nV, nW)
        for c in range(nW):
            S0[min(c, N - c), c] += s + (N - c) * spr
            S1ob[min(c, N - c), c] += -(c_eta * s + the * (N - c) * spr)      # -{F_1(eta), d^b psi}, b = N - c
        KQ = sp.zeros(nW, nV); KS = sp.zeros(nV, nW)
        for k in range(nV):
            col = [sp.sympify(x) for x in kn['Q N%d' % N]['B%d' % k]]
            for c in range(nW):
                KQ[c, k] = col[c]
        for c in range(nW):
            col = [sp.sympify(x) for x in kn['S N%d' % N]['M%d' % c]]
            for j in range(nV):
                KS[j, c] = col[j]
        Q1 = KQ - c_xi * Q0
        S1 = KS + S1ob
        if 'D N%d' % N in kn:
            D1 = sp.zeros(nV, nV)
            for k in range(nV):
                col = [sp.sympify(x) for x in kn['D N%d' % N]['B%d' % k]]
                for j in range(nV):
                    D1[j, k] = col[j]
        else:
            D1 = sp.Matrix([[sp.sympify(x) for x in row] for row in k1['D_1 matrices'][str(N)]])
        tree = sp.simplify(S0 * Q0)
        lhs = sp.expand(S0 * Q1 + S1 * Q0)
        R = sp.simplify((lhs - sig * cD * D1).subs(the, REL))
        Rneg = sp.simplify((lhs + sig * cD * D1).subs(the, REL))
        out[N] = {'Q_0': str(Q0.tolist()), 'S_0 Q_0 (tree)': str(tree.tolist()), 'two-body Q_1 (M <- B)': str(KQ.tolist()),
                  'two-body S_1 (B <- M)': str(KS.tolist()), 'D_1': str(D1.tolist()),
                  'S_0 Q_1 + S_1 Q_0': str(sp.simplify(lhs.subs(the, REL)).tolist()),
                  'residual vs sigma c_D D_1': str(R.tolist()), 'holds': bool(R.is_zero_matrix),
                  'NEG residual vs -sigma c_D D_1': str(Rneg.tolist()), 'NEG holds': bool(Rneg.is_zero_matrix)}
        log('   N=%d: relation %s, NEG %s' % (N, R.is_zero_matrix, Rneg.is_zero_matrix))
    return out


def d1w(Nmax, log=print):
    """D_1 on the mixed family W_N (covariant M_c, legs (Z(q1), psi(q2)), one-body -8 on Z, -16 on psi) and the checks
    D_1^W Q_0 = Q_0 D_1^V, D_1^V S_0 = S_0 D_1^W at order hbar ([D,Q] = -Q, [D,S] = +S with D_0 commuting)"""
    HO.setup()
    patch_kernels()
    tr = json.load(open(os.path.join(OUTW, 'S5_tw2_tree.json')))
    k1 = json.load(open(os.path.join(OUTW, 'S4_K1_twist.json')))
    q = symc(complex(tr['q'])); s = symc(complex(tr['s']))
    rng = np.random.default_rng(29)
    nq = nullq(rng)
    cache = {}
    out = {}
    t0 = time.time()
    for N in range(0, Nmax + 1):
        nV, nW = N // 2 + 1, N + 1
        Mops = [(c, covariant_mixed_op(c, N - c)) for c in range(nW)]
        Mbasis = [[Zk(c), Pk(N - c)] for c in range(nW)]
        pts = []
        while len(pts) < nW + 3:
            q1 = rng.integers(-3, 4, 4).astype(complex); q2 = nq[rng.integers(0, len(nq))]
            if abs(complex(NV @ q1)) > 0:
                pts.append((q1, q2))
        DW = sp.zeros(nW, nW)
        for c, op in Mops:
            vals, bv = [], []
            for (q1, q2) in pts:
                legs = [('AW', eZ, q1), ('lamP', S11.onshell_u(q2), q2)]
                tl, tv = CO.planar_on_legs(op, legs, 'D0', cache=cache)
                vals.append(symv(V.vadd(tl, V.vscale(tv, (Fraction(-1), Fraction(0))))))
                bv.append([CO.trace_on_legs(b, legs) for b in Mbasis])
            col = fit_onto(vals, bv)
            for j in range(nW):
                DW[j, c] = col[j]
            DW[c, c] += -8 - 16
            log('   D_1 on W_%d, M_%d: %s (%.0f s)' % (N, c, [str(x) for x in col], time.time() - t0))
        Q0 = sp.zeros(nW, nV); S0 = sp.zeros(nV, nW)
        for k in range(nV):
            Q0[k, k] += q; Q0[N - k, k] += q
        spr = symc(complex(tr["s'"]))
        for c in range(nW):
            S0[min(c, N - c), c] += s + (N - c) * spr
        DV = sp.Matrix([[sp.sympify(x) for x in row] for row in k1['D_1 matrices'][str(N)]]) if str(N) in k1['D_1 matrices'] else None
        res = {'D_1 on W_N': str(DW.tolist()), 'eigenvalues': str(list(DW.eigenvals().items()))}
        if DV is not None:
            rq = sp.simplify(DW * Q0 - Q0 * DV); rs = sp.simplify(DV * S0 - S0 * DW)
            res.update({'D1W Q0 - Q0 D1V': str(rq.tolist()), 'D1V S0 - S0 D1W': str(rs.tolist()), '[D,Q] holds': bool(rq.is_zero_matrix),
                        '[D,S] holds': bool(rs.is_zero_matrix)})
        out[N] = res
        log('   N=%d: %s' % (N, {k: v for k, v in res.items() if 'holds' in k or k == 'eigenvalues'}))
    return out


def d1v(Nmax, log=print):
    """D_1 on V_N with the covariant twist-two operators of this module (aligned n, su(1|1) Z): sum Upsilon^0_Delta - 16 (B basis)"""
    HO.setup()
    patch_kernels()
    fn = os.path.join(OUTW, 'S5_tw2_kern.json')
    done = json.load(open(fn)) if os.path.exists(fn) else {}
    rng = np.random.default_rng(31)
    cache = {}
    t0 = time.time()
    for N in range(0, Nmax + 1):
        key = 'D N%d' % N
        if key in done:
            continue
        nV = N // 2 + 1
        Bops = [(k, covariant_twist_op(k, N)) for k in range(nV)]
        Bbasis = [[Zk(k), Zk(N - k)] for k in range(nV)]
        pts = []
        while len(pts) < nV + 3:
            q1 = rng.integers(-3, 4, 4).astype(complex); q2 = rng.integers(-3, 4, 4).astype(complex)
            if abs(complex(NV @ q1)) > 0 and abs(complex(NV @ q2)) > 0:
                pts.append((q1, q2))
        cols = {}
        for k, op in Bops:
            vals, bv = [], []
            for (q1, q2) in pts:
                legs = [('AW', eZ, q1), ('AW', eZ, q2)]
                tl, tv = CO.planar_on_legs(op, legs, 'D0', cache=cache)
                vals.append(symv(V.vadd(tl, V.vscale(tv, (Fraction(-1), Fraction(0))))))
                bv.append([CO.trace_on_legs(b, legs) for b in Bbasis])
            col = fit_onto(vals, bv)
            col[k] = col[k] - 16
            cols['B%d' % k] = [str(x) for x in col]
        done[key] = cols
        json.dump(done, open(fn, 'w'), indent=1)
        log('   D_1 on V_%d: %s (%.0f s)' % (N, cols, time.time() - t0))
    return done


def find_xibar():
    """xi_bar in Sigma with Lambda_0(xi_bar) Z = 0 and the T4 action Lambda(xi_bar) lam_PSI = (1/2) sum (PSI, s[M] sb[N] xi_bar) d_M A_N = d_n Z
    (exact solve over Q(i); then the weight-vector component)"""
    rows, rhs = [], []
    for M in range(4):
        for N in range(4, 10):
            rows.append([complex(PSI @ (SS[M] @ SB[N][:, j])) for j in range(16)]); rhs.append(2 * NV[M] * zZ[N - 4])
    for a in range(16):
        rows.append([complex(sum(zZ[i] * SB[4 + i][a, j] for i in range(6))) for j in range(16)]); rhs.append(0)
    A = sp.Matrix([[symc(x) for x in r] for r in rows]); b = sp.Matrix([symc(x) for x in rhs])
    sol, params = A.gauss_jordan_solve(b)
    sol = sol.subs({p_: 0 for p_ in params})
    xb = np.array([complex(sp.N(x)) for x in sol])
    Am = np.array([[complex(x) for x in r] for r in A.tolist()]); bv = np.array([complex(x) for x in b])
    assert np.allclose(Am @ xb, bv)
    import itertools
    keep = None
    for w in itertools.product(*[sorted(set(np.round(np.linalg.eigvals(h), 9))) for h in HS]):
        xw = proj(xb, HS, w)
        if np.abs(xw).max() < 1e-9:
            continue
        if np.abs(Am[:24] @ xw).max() > 1e-9:
            assert keep is None, 'two weight components act on psi'
            keep = xw
    assert np.allclose(Am @ keep, bv), 'weight component alone does not solve'
    return keep


def qbar(Nmax, log=print):
    """{Q, Qbar} = P at order hbar on twist two: Qbar_0 Q_1 + Qbar_1 Q_0 = sigma' P_1 = 0 (P_1 = 0) on V_N -> V_{N+1}; tree Qbar_0 Q_0 = q qbar d_n"""
    HO.setup()
    patch_kernels()
    xb = find_xibar()
    xbi, m = integral(xb)
    qb = m * 1                                   # Lambda(xbi) psi = m d_n Z
    kn = json.load(open(os.path.join(OUTW, 'S5_tw2_kern.json')))
    tr = json.load(open(os.path.join(OUTW, 'S5_tw2_tree.json')))
    q = symc(complex(tr['q']))
    rng = np.random.default_rng(37)
    cache = {}
    fn = os.path.join(OUTW, 'S5_tw2_qbar.json')
    done = json.load(open(fn)) if os.path.exists(fn) else {}
    done['xibar'] = str(xbi.tolist()); done['qbar'] = str(qb)
    xw = np.array(eval(tr['xi_w']))
    done['Gamma(xi_w, xibar)|_V'] = str([complex(np.round(xw @ SB[M] @ xbi, 9)) for M in range(4)])
    t0 = time.time()
    thb = sp.Symbol('theta^xibar_perp')
    out = {}
    for N in range(0, Nmax + 1):
        key = 'Qbar N%d' % N
        nV, nW, nV1 = N // 2 + 1, N + 1, (N + 1) // 2 + 1
        if key not in done:
            Mops = [(c, covariant_mixed_op(c, N - c)) for c in range(nW)]
            B1basis = [[Zk(k), Zk(N + 1 - k)] for k in range(nV1)]
            pts = []
            while len(pts) < nV1 + 3:
                q1 = rng.integers(-3, 4, 4).astype(complex); q2 = rng.integers(-3, 4, 4).astype(complex)
                if abs(complex(NV @ q1)) > 0 and abs(complex(NV @ q2)) > 0:
                    pts.append((q1, q2))
            cols = {}
            for c, op in Mops:
                vals, bv = [], []
                for (q1, q2) in pts:
                    legs = [('AW', eZ, q1), ('AW', eZ, q2)]
                    tl, tv = CO.planar_on_legs(op, legs, ('xi', tuple(xbi)), cache=cache)
                    vals.append(symv(V.vadd(tl, V.vscale(tv, (Fraction(-1), Fraction(0))))))
                    bv.append([CO.trace_on_legs(b, legs) for b in B1basis])
                cols['M%d' % c] = [str(x) for x in fit_onto(vals, bv)]
            done[key] = cols
            json.dump(done, open(fn, 'w'), indent=1)
            log('   Qbar_1 N=%d: %s (%.0f s)' % (N, cols, time.time() - t0))
        if 'Q N%d' % N not in kn:
            continue
        Q0 = sp.zeros(nW, nV)
        for k in range(nV):
            Q0[k, k] += q; Q0[N - k, k] += q
        Qb0 = sp.zeros(nV1, nW)
        for c in range(nW):
            Qb0[min(c, N + 1 - c), c] += sp.Integer(qb)
        KQ = sp.zeros(nW, nV)
        for k in range(nV):
            col = [sp.sympify(x) for x in kn['Q N%d' % N]['B%d' % k]]
            for c in range(nW):
                KQ[c, k] = col[c]
        KB = sp.zeros(nV1, nW)
        for c in range(nW):
            col = [sp.sympify(x) for x in done[key]['M%d' % c]]
            for j in range(nV1):
                KB[j, c] = col[j]
        c_xi = thx + Ls - sp.Rational(79, 12)
        Q1 = KQ - c_xi * Q0
        Qb1 = KB - thb * Qb0
        lhs = sp.expand(Qb0 * Q1 + Qb1 * Q0)
        R = sp.simplify(lhs.subs(thb, sp.Rational(77, 12) + 2 * Ls - thx))
        NEGR = sp.simplify(sp.expand(Qb0 * KQ + KB * Q0))
        out[N] = {'tree Qbar_0 Q_0 (= q qbar d_n)': str((Qb0 * Q0).tolist()), 'two-body Qbar_1 (B^(N+1) <- M)': str(KB.tolist()),
                  'Qbar_0 Q_1 + Qbar_1 Q_0': str(R.tolist()), 'holds (= P_1 = 0)': bool(R.is_zero_matrix),
                  'NEG: one-body terms dropped': str(NEGR.tolist()), 'NEG holds': all(sp.simplify(x) == 0 for x in NEGR)}
        log('   {Q,Qbar} N=%d: %s, NEG %s' % (N, R.is_zero_matrix, out[N]['NEG holds']))
    done['relation'] = out
    json.dump(done, open(fn, 'w'), indent=1, default=str)
    return done


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'tree'
    if mode == 'tree':
        r = tree()
        json.dump(r, open(os.path.join(OUTW, 'S5_tw2_tree.json'), 'w'), indent=1, default=str)
        print(json.dumps(r, indent=1, default=str)[:5000])
    elif mode == 'kern':
        kern(int(sys.argv[2]))
    elif mode == 'qbar':
        qbar(int(sys.argv[2]))
    elif mode == 'd1v':
        d1v(int(sys.argv[2]))
    elif mode == 'd1w':
        r = d1w(int(sys.argv[2]))
        json.dump(r, open(os.path.join(OUTW, 'S5_tw2_d1w.json'), 'w'), indent=1, default=str)
    elif mode == 'rel':
        r = rel(int(sys.argv[2]))
        json.dump(r, open(os.path.join(OUTW, 'S5_tw2_rel.json'), 'w'), indent=1, default=str)
        print(json.dumps({N: {k: v for k, v in d.items() if k in ('holds', 'NEG holds', 'residual vs sigma c_D D_1', 'D_1', 'S_0 Q_1 + S_1 Q_0')} for N, d in r.items()}, indent=1)[:3000])
