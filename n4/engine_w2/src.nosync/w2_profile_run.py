"""Lane W2 session 2, item (e): invariants and L-containing coordinates for the cutoff profiles varpi_k = exp(-u^k), k = 1, 2, 3
(exact: w2prof.ProfileSimplex replaces the heat-kernel simplex weights of every special-edge cycle; k = 1 = heat kernel, gate).
Per k, on the scalar bilinears O_T (frame Psi, defect cycles of the pairs):
  (i)   Upsilon^0_Delta on (A_perp, A_perp) -> (same, exch, trace, diag) and the profile-independent log kernel lc
        (plain cycles, log eps): D_1 = sum Upsilon^0_Delta - {F_1^(1)(Delta), O} with F_1^(1)(Delta)|_2 = 4u N o j  (Ob1(Delta) = 4 lc);
  (ii)  Q_1 two-body fit a1..a4 on F1..F4 (op_fam.q1_bilinears): c_Q(K) - c_Q(20') = 3 a2 (one-body parts cancel);
  (iii) S_1 two-body projection U_T = <T, two-body L_1(eta) Lambda_0(xi) O_T>/<T,T> (diagonal T: only W[c,c] needed);
  (iv)  joining identity difference [X/Y]_K - [X/Y]_20' = (A_K - A_20') + (U_K - U_20')/Y  (theta- and one-body-free), target
        (D_1(K) - D_1(20'))/D_0 = -12."""
import os, json, time, sys
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
import hk2_konishi as HK
import w2prof as WP
C, K, F, T = HO.C, HO.K, HO.F, HO.T
OUTW = os.path.join(H.OUTD, 'w2')


def UT_diag(Tm, xi, eta, chir, q1, q2):
    lt = 'lamP' if chir == 'P' else 'lamM'
    words = []
    for I in range(6):
        for J in range(6):
            if Tm[I, J] == 0:
                continue
            words.append((Tm[I, J], HK.e6(I), HK.rho_xi(HK.e6(J), xi)))
            words.append((Tm[I, J], HK.e6(J), HK.rho_xi(HK.e6(I), xi)))
    num = C.vzero()
    for c in range(6):
        if Tm[c, c] == 0:
            continue
        legs = [('AW', HK.e6(c), q1), ('AW', HK.e6(c), q2)]
        acc = C.vzero()
        for coef, wa, zb in words:
            v = K.ups(('eta0', eta), ('AW', wa, None), (lt, zb, None), legs)['fin']
            acc = C.vadd(acc, C.vscale(v, C.g(coef)))
        num = C.vadd(num, C.vscale(acc, C.g(Tm[c, c])))
    assert all(Tm[a, b] == 0 for a in range(6) for b in range(6) if a != b)
    return C.vdiv(num, complex(np.trace(Tm @ Tm)))


def run_k(k, log=print):
    WP.uninstall(); K._GEN_CACHE.clear()
    if k is not None:
        WP.install(k); K._GEN_CACHE.clear()
    t0 = time.time()
    out = {}
    D = F.bil_sector(('D0',))
    out['Upsilon0_Delta (same, exch, trace, diag)'] = {kk: C.vstr(v) for kk, v in D.items()}
    sD = {kk: F.symv(v) for kk, v in D.items()}
    out['D_1 traceless'] = str(sp.expand(sD['same'] + sD['exch'] - 16))
    out['D_1 trace'] = str(sp.expand(sD['same'] + sD['exch'] + 6 * sD['trace'] - 16))
    q1, q2 = F.Q1, F.Q2
    lcv = {}
    for name, (a, b, c, d) in (('same', (0, 1, 0, 1)), ('exch', (0, 1, 1, 0)), ('trace', (0, 0, 1, 1)), ('diag', (0, 0, 0, 0))):
        lcv[name] = 4 * F.symv(K.lc(('AW', F.u6(a), None), ('AW', F.u6(b), None), [('AW', F.u6(c), q1), ('AW', F.u6(d), q2)]))
    out['Upsilon0_Delta - 4 lc'] = {kk: str(sp.expand(sD[kk] - lcv[kk])) for kk in sD}
    log('   k=%s: D_1 %s %s (%.0f s)' % (k, out['D_1 traceless'], out['D_1 trace'], time.time() - t0))
    fits, ok = F.q1_bilinears(T.XI_P, 'P')
    out['Q_1 two-body a1..a4'] = {kk: str(v) for kk, v in fits.items()}
    a2 = sp.sympify(fits['a2'])
    out['c_Q(K) - c_Q(20prime) = 3 a2'] = str(sp.expand(3 * a2))
    log('   k=%s: a1..a4 %s (%.0f s)' % (k, out['Q_1 two-body a1..a4'], time.time() - t0))
    cal = HK.calibrate(T.XI_P, T.ETA_P, 'P')
    nxi = sp.nsimplify(round(cal['n_xi'].real, 9)); Y = sp.nsimplify(round(cal['Y (calibrated)'].real, 9))
    D0 = sp.nsimplify(round(cal['D_0 = {S(Delta),K}/K'].real, 9))
    Ts = {'K': np.eye(6, dtype=complex), '20prime': np.diag([1, -1, 0, 0, 0, 0]).astype(complex)}
    U = {}
    for tn, Tm in Ts.items():
        U[tn] = F.symv(UT_diag(Tm, T.XI_P, T.ETA_P, 'P', np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1]))) * nxi
        out['U_T (%s)' % tn] = str(sp.expand(U[tn]))
    a1 = sp.sympify(fits['a1'])
    AK = (a1 + 3 * a2) / nxi; A20 = a1 / nxi
    diff = sp.expand((AK - A20) + (U['K'] - U['20prime']) / Y)
    out['joining difference [X/Y]_K - [X/Y]_20prime'] = str(diff)
    out['target (D_1(K) - D_1(20prime))/D_0'] = str(sp.Rational(-48) / D0)
    out['seconds'] = round(time.time() - t0, 1)
    log('   k=%s: joining difference %s (%.0f s)' % (k, diff, time.time() - t0))
    return out


if __name__ == '__main__':
    ks = [None if x == 'hk' else int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['1', '2', '3'])]
    HO.setup()
    path = os.path.join(OUTW, 'E_profiles.json')
    res = json.load(open(path)) if os.path.exists(path) else {}
    for k in ks:
        key = 'heat kernel' if k is None else 'k=%d' % k
        res[key] = run_k(k)
        json.dump(res, open(path, 'w'), indent=1)
    WP.uninstall()
    print(json.dumps(res, indent=1))
