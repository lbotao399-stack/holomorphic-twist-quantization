"""Konishi block on the scalar bilinears O_T = sum_{IJ} T_IJ int omega (iota_{e_I} A, iota_{e_J} A) (T = 1: the
Konishi primary K; T traceless real symmetric: the 20') in the square-zero gauge fixing (frame Psi): one-loop
components Q_1 = L_1^(1)(xi) on O_T and S_1 = L_1^(1)(eta) on the weight-5/2 descendants Omega_T = Lambda_0(xi) O_T,
both chiralities, from the master formula hbar L_1(O)^(1)(x) = sum_{a<b} +- Upsilon_x(X_a,X_b) - {hbar F_1^(1)(x), O}
(defect cycles of the pair, all placements, one special line; one-body from the action side), and the (xi, eta)
component of the one-loop algebra on the projection onto O_T with the SO(6)-invariant inner product <T,S> = tr(TS):
   X_T := <T, Lambda_0(eta) L_1(xi) O_T + L_1(eta) Lambda_0(xi) O_T> / <T,T>,   Y := <T, Lambda_0(eta) Lambda_0(xi) O_T>/<T,T>,
   L_1([xi,eta]) = [L_1(xi), Lambda_0(eta)] + [Lambda_0(xi), L_1(eta)]  =>  X_T / Y = D_1(O_T) / D_0
(Lambda_0(eta) O_T = 0, L_1(eta) O_T = 0 by weight; the R- and M-parts of [xi,eta] project to 0 on O_T; arity-two and
arity-zero terms have no component along O_T at weight 2).  Word convention of the kernels: value(Xa, Xb; legs) =
coefficient of the ordered output word for the input word (Xa, Xb); classical actions on underived letters at x_O = 0:
Lambda_0(xi): A_I -> lambda_{rho(e_I) xi} (from T2), Lambda_0(eta): lambda_zeta -> n_eta sum_J (zeta, rho(e_J) eta) A_J
(from s0 = -int (rho(A_perp) eta, lambda^*)); n_eta and the bracket sign are calibrated in the mode model (manuscript
bracket) against D_0 = {S^(1)(Delta), K}/K and Lambda_0(xi) K."""
import os, sys, time, itertools, json
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
import hk2_ops as HO
C, K, F, OB, T = HO.C, HO.K, HO.F, HO.OB, HO.T
S1 = HO.S1
SB = [np.asarray(m) for m in S1.SB]          # rho(e_M) on Sigma
SS = [np.asarray(m) for m in S1.SS]          # rho(e_M) on Sigma^*


def e6(i):
    v = np.zeros(6, complex); v[i] = 1; return v


def rho_xi(w, xi):
    return sum(w[i] * (SB[4 + i] @ xi) for i in range(6))


def pairing(u, w):
    return complex(np.asarray(u) @ np.asarray(w))


def cl_eta_on_lambda(zeta, eta):
    """coefficients c_J of Lambda_0(eta) lambda_zeta = sum_J c_J A_J (up to the calibrated n_eta):
    (zeta, rho(e_J) eta), rho(e_J) on Sigma^* = s[J]"""
    return np.array([pairing(SS[4 + J] @ eta, zeta) for J in range(6)])


def tsym(Tm):
    return 0.5 * (Tm + Tm.T)


# ------------------------------------------------------------------------------------------------ kernels on O_T
def S1_twobody_on_Omega(Tm, xi, eta, chir_eta, q1, q2, c_out=(0, 0)):
    """<two-body L_1(eta) Lambda_0(xi) O_T> as word coefficients of the outputs (A_c, A_d) for every (c, d):
    returns the 6x6 matrix W[c,d] (coefficient of the word A_c A_d, outputs momenta q1, q2)"""
    lt = 'lamP' if chir_eta == 'P' else 'lamM'
    gk = ('eta0', eta)
    W = np.zeros((6, 6), dtype=object)
    for c in range(6):
        for d in range(6):
            W[c, d] = C.vzero()
    # Omega_T = sum_IJ T_IJ [ (A_I, lam_{rho(e_J) xi}) + (A_J, lam_{rho(e_I) xi}) ]  (Lambda_0(xi) on both letters)
    words = []
    for I in range(6):
        for J in range(6):
            if Tm[I, J] == 0:
                continue
            words.append((Tm[I, J], e6(I), rho_xi(e6(J), xi)))
            words.append((Tm[I, J], e6(J), rho_xi(e6(I), xi)))
    for c in range(6):
        for d in range(6):
            legs = [('AW', e6(c), q1), ('AW', e6(d), q2)]
            acc = C.vzero()
            for coef, wa, zb in words:
                v = K.ups(gk, ('AW', wa, None), (lt, zb, None), legs)['fin']
                acc = C.vadd(acc, C.vscale(v, C.g(coef)))
            W[c, d] = acc
    return W


def proj_T(W, Tm):
    """<T, sum_cd W[c,d] A_c A_d> / <T,T> with the output bilinear symmetrised: S_cd = (W_cd + W_dc)/2 per word pair;
    the functional sum_cd W_cd A_c A_d = sum_cd S_cd A_c A_d; projection tr(T S)/tr(T T)"""
    num = C.vzero()
    for c in range(6):
        for d in range(6):
            num = C.vadd(num, C.vscale(W[c, d], C.g(Tm[d, c])))
    return C.vdiv(num, complex(np.trace(Tm @ Tm)))


def classical_Y(Tm, xi, eta):
    """<T, Lambda_0(eta) Lambda_0(xi) O_T>/<T,T> in word normalisation, n_eta = 1"""
    Wc = np.zeros((6, 6), complex)
    for I in range(6):
        for J in range(6):
            if Tm[I, J] == 0:
                continue
            for (a, b) in ((I, J), (J, I)):
                cJ = cl_eta_on_lambda(rho_xi(e6(b), xi), eta)      # lam_{rho(e_b) xi} -> sum_K cJ[K] A_K
                for Kk in range(6):
                    Wc[a, Kk] += Tm[I, J] * cJ[Kk]
    return complex(np.trace(Tm @ (0.5 * (Wc + Wc.T))) / np.trace(Tm @ Tm)), Wc


# ------------------------------------------------------------------------------------------------ calibration (mode model)
def calibrate(xi, eta, chir, p=np.array([1, 2, -1, 1])):
    """manuscript bracket in the exact mode model (hk2mode): n_xi, n_eta (word normalisation of Lambda_0(xi) on A_perp
    and of Lambda_0(eta) = {s0, -} on lambda), D_0 = {S^(1)(Delta), K}/K, and the classical (xi,eta) relation"""
    import hk2mode as HM
    import sa_mode as MD
    mm = HM.MM56(p, 'new')
    lt = 'lamP' if chir == 'P' else 'lamM'
    Kf = mm.quad('A', 'A', lambda i, j, p1, p2: 1 if (i == j and i >= 4) else 0)
    T2 = MD.F_T1(mm, xi, range(4, 10))                                     # -int (Gamma(xi,lam)|_perp, A*_perp)
    s0 = mm.quad('A', 'ls', lambda i, j, p1, p2: -(SS[i] @ eta)[j] if i >= 4 else 0)   # -int (rho(A_perp) eta, lam*)
    S0D = mm.quad('A', 'As', lambda i, j, p1, p2: 2 if i == j else 0) + mm.quad('l', 'ls', lambda i, j, p1, p2: -3 if i == j else 0)
    R = np.random.default_rng(7)
    def rv(n):
        return R.integers(-2, 3, n) + 1j * R.integers(-2, 3, n)
    # D_0 on K
    u, v = np.zeros(10, complex), np.zeros(10, complex); u[4:] = rv(6); v[4:] = rv(6)
    D0 = mm.value(mm.br(S0D, Kf, 1), [('A', u), ('A', v)]) / mm.value(Kf, [('A', u), ('A', v)])
    # Lambda_0(xi) K versus the word sum 2 sum_I u_I (rho(e_I) xi . l)  (T = 1)
    I16 = np.eye(16)
    l = (I16 + S1.G5S) @ rv(16) if chir == 'P' else (I16 - S1.G5S) @ rv(16)
    OmK = mm.br(T2, Kf, 1)
    vmm = mm.value(OmK, [('A', u), ('l', l)])
    vword = 2 * sum(u[4 + I] * pairing(rho_xi(e6(I), xi), l) for I in range(6))
    n_xi = complex(vmm.re, vmm.im) / vword
    # Lambda_0(eta) on Omega_K: mode value on (A u, A v) versus the word coefficient matrix (n_eta = 1)
    YmmF = mm.br(s0, OmK, 1)
    ymm = mm.value(YmmF, [('A', u), ('A', v)])
    _, Wc = classical_Y(np.eye(6), xi, eta)
    yword = complex(sum(Wc[c, d] * (u[4 + c] * v[4 + d] + v[4 + c] * u[4 + d]) for c in range(6) for d in range(6)))
    n_eta_times_nxi = complex(ymm.re, ymm.im) / yword
    pr = pairing(xi, eta)
    out = {'D_0 = {S(Delta),K}/K': complex(D0.re, D0.im), 'n_xi': n_xi, 'n_eta': n_eta_times_nxi / n_xi,
           '(xi,eta)': pr}
    # classical relation: Y = <1, Lambda_0(eta) Lambda_0(xi) K>/<1,1> (words, calibrated) versus sigma (xi,eta)/2 D_0
    Y1, _ = classical_Y(np.eye(6), xi, eta)
    Y = Y1 * n_xi * (n_eta_times_nxi / n_xi)
    out['Y (calibrated)'] = Y
    out['sigma = Y / ((xi,eta)/2 D_0)'] = Y / (pr / 2 * out['D_0 = {S(Delta),K}/K'])
    return out


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def symv(v):
    return F.symv(v)


def task_TK1():
    """Q_1 on O_T, S_1 on Omega_T, both chiralities, and the (xi,eta) relation on the projection onto O_T"""
    HO.setup()
    res, gates = {}, []
    L = sp.log(sp.Rational(3, 2))
    Ls = sp.Symbol('log3') - sp.Symbol('log2')
    thx, the, thD = sp.symbols('theta^xi_perp theta^eta_perp theta^Delta_perp')
    c_xi = thx + Ls - sp.Rational(79, 12)          # F_1^(1)(xi)|_2 = (L - 79/12)(T1+T2) + theta^xi_V S^V_2 + theta^xi_perp S^perp_2
    c_eta = the - 3 * Ls + sp.Rational(3, 2)       # F_1^(1)(eta)|_2 intrinsic: -(3L - 3/2) s0 - 5/2 u0 + theta^eta_perp s0
    Ts = {'K (T = 1)': np.eye(6, dtype=complex), "20' (T = diag(1,-1,0,0,0,0))": np.diag([1, -1, 0, 0, 0, 0]).astype(complex)}
    D1 = {'K (T = 1)': -48 - 4 * thD, "20' (T = diag(1,-1,0,0,0,0))": -4 * thD}
    q1, q2 = np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1])
    for chir, xi, eta in (('P', T.XI_P, T.ETA_P), ('M', T.XI_M, T.ETA_M)):
        tag = 'xi in S_+ (x) W, eta in S_+ (x) W^*' if chir == 'P' else 'xibar in S_- (x) W^*, etabar in S_- (x) W'
        t0 = time.time()
        cal = calibrate(xi, eta, chir)
        D0 = sp.nsimplify(round(cal['D_0 = {S(Delta),K}/K'].real, 9))
        nxi = sp.nsimplify(round(cal['n_xi'].real, 9)); neta = sp.nsimplify(round(cal['n_eta'].real, 9))
        pr = sp.nsimplify(round(cal['(xi,eta)'].real, 9))
        sig = sp.nsimplify(round(cal['sigma = Y / ((xi,eta)/2 D_0)'].real, 9))
        Y = sp.nsimplify(round(cal['Y (calibrated)'].real, 9))
        # Q_1 two-body on the bilinears: fit onto F1..F4 (op_fam.q1_bilinears in frame Psi)
        fits, okf = F.q1_bilinears(xi, chir)
        a1 = sp.sympify(fits['a1']); a2 = sp.sympify(fits['a2'])
        out = {'calibration (mode model, manuscript bracket)': {k: str(v) for k, v in cal.items()},
               'Q_1 two-body fit on F1..F4 (a1..a4)': fits}
        for tn, Tm in Ts.items():
            W = S1_twobody_on_Omega(Tm, xi, eta, chir, q1, q2)
            UT = symv(proj_T(W, Tm)) * nxi
            AT = (a1 + (3 * a2 if tn.startswith('K') else 0)) / nxi
            X_over_Y = sp.expand(AT - c_xi - c_eta + UT / Y)
            out[tn] = {'U_T = <T, two-body S_1(Omega_T)>/<T,T>': str(UT), 'Y = <T, Lambda_0(eta) Lambda_0(xi) O_T>/<T,T>': str(Y),
                       'coefficient of Lambda_0(xi) O_T in two-body Q_1(O_T)': str(AT),
                       'Q_1(O_T) = (A_T - c_xi) Lambda_0(xi) O_T + a3 tr(T) (rho(A_V)xi,lam) + a4 tr(T) (c, xi lam*)':
                           {'A_T - c_xi': str(sp.expand(AT - c_xi)), 'a3 tr T': str(sp.sympify(fits['a3']) * np.trace(Tm).real),
                            'a4 tr T': str(sp.sympify(fits['a4']) * np.trace(Tm).real)},
                       'S_1(Omega_T) along O_T: (U_T/Y - c_eta) x Lambda_0(eta) Omega_T': str(sp.expand(UT / Y - c_eta)),
                       'X_T / Y': str(X_over_Y), 'D_1(O_T)/D_0': str(sp.expand(D1[tn] / D0))}
            out[tn]['_XY'] = X_over_Y
        k_, w_ = 'K (T = 1)', "20' (T = diag(1,-1,0,0,0,0))"
        diff = sp.simplify(out[k_]['_XY'] - out[w_]['_XY'])
        pred = sp.simplify((D1[k_] - D1[w_]) / D0)
        out['difference K - 20prime of X/Y (theta-independent)'] = str(diff)
        out['predicted (D_1(K) - D_1(20prime))/D_0 = -2 gamma_K/D_0'] = str(pred)
        gates.append(gate('G-Konishi joining identity (%s): [X/Y]_K - [X/Y]_20prime = (D_1(K)-D_1(20prime))/D_0' % tag,
                          str(diff), str(pred), sp.simplify(diff - pred) == 0,
                          'Thm 4.9 (v) on c0 = K versus the 20prime: (a_xi + a_eta) mu = -gamma (xi,eta), kappa beta = 0 at weight 5/2; '
                          'scheme independent (free directions and particular one-body parts cancel)'))
        # the 20' identity fixes theta^xi + theta^eta - theta^Delta (prediction for the (xi,eta) arity-two equation)
        rel = sp.solve(sp.Eq(out[w_]['_XY'], D1[w_] / D0), thx)
        if rel:
            tcomb = sp.expand(rel[0] + the - thD)
            out['20prime identity => theta^xi_perp + theta^eta_perp - theta^Delta_perp ='] = str(tcomb)
        for tn in Ts:
            out[tn].pop('_XY')
        out['seconds'] = round(time.time() - t0, 1)
        res[tag] = out
    return res, gates
