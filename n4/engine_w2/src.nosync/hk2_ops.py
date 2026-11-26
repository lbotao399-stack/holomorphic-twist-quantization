"""Operator side of the HK2 engine A: the master formula hbar L_1(O)^(1)(x) = sum_{a<b} +- Upsilon_x(X_a,X_b) -
{hbar F_1^(1)(x), O} (strict-route operator engine A, step2/strict/operator/engine_a, imported read-only and run on the
56-space of hk2 in frame Psi).  Upsilon_x = [eps^0] of the defect cycles of the pair (one S^(1)_Psi(x) block, one special
line), all placements; the one-body terms from the action side of this engine (TA2, TA3, TA4):
  F_1^(1)(Delta)|_2 = 4u N o j + sum_d theta_d S^(1)(Delta)_d,  theta_d = 0 (TA3);  {N o j, X} = n_F X, n_F = 2, 4, 1 on
  A, lam, c  =>  -{hbar F_1^(1)(Delta), X} = -(4 n_F(X) + 2 w theta_d) X.
Along K_b the vertex S^(1)_Psi(K_b) carries, besides the Taylor terms of v, the local term s_{K_b}Psi = 4 int (cbar, iota_b A|_V)."""
import os, sys, json, time, itertools
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
OPS = os.path.join(H.OLD, 'step2', 'strict', 'operator', 'engine_a', 'src.nosync')
if OPS not in sys.path:
    sys.path.insert(0, OPS)
import op_common as C       # noqa: E402
import op_kern as K         # noqa: E402
import op_fam as F          # noqa: E402
import op_onebody as OB     # noqa: E402
import op_tables as T       # noqa: E402
QC, S1 = C.QC, C.S1

_ORIG = {}
NEW_PHI = {'A': sp.Integer(8), 'lam': sp.Integer(16), 'c': sp.Integer(4)}


def setup(theta=None):
    """route the operator engine to the new gauge fixing: caches cleared, one-body constants of the action side of this
    engine (phi_d = 4 n_F, theta_d as given; default symbolic), K_b vertex completed by s_{K_b} Psi"""
    if not _ORIG:
        _ORIG['terms'] = K.terms
        _ORIG['PHI'] = dict(OB.PHI)
        _ORIG['THETA'] = dict(OB.THETA_DELTA_ACTION)
    K._GEN_CACHE.clear()
    OB.PHI.clear(); OB.PHI.update(NEW_PHI)
    OB.THETA_DELTA_ACTION.clear()
    OB.THETA_DELTA_ACTION.update({k: sp.Integer(0) for k in ('perp', 'V', 'lam')} if theta is None else theta)

    def terms_new(gk):
        Tl = _ORIG['terms'](gk)
        if H.STATE['mode'] == 'new' and gk[0] in ('K0', 'Kfull'):
            b = np.asarray(gk[1], dtype=float)
            key = ('sK', tuple(b.tolist()))
            if key not in K._GEN_CACHE:
                K._GEN_CACHE[key] = QC.Gen('sK', S1.quad_block(H.sK_term(b)), None, 1)
            Tl = Tl + [('plain', K._GEN_CACHE[key], None, C.ONE)]
        return Tl
    K.terms = terms_new


def vs(v):
    return C.vstr(v)


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def u6(i):
    return F.u6(i)


# ================================================================================================ TO1  F0 bilinears
def task_TO1():
    setup()
    res, gates = {}, []
    th = sp.Symbol('theta_perp')
    # Upsilon on (A_perp, A_perp) -> A_perp A_perp per ordered word, placement split
    sec = {}
    for nm, gk in (('Delta', ('D0',)), ('P_b', ('P', T.B_DIR)), ('M_Om', ('M0', T.OMEGA)), ('R', ('R', T.RMAT))):
        s = F.bil_sector(gk)
        sec[nm] = {k: vs(v) for k, v in s.items()}
    res['Upsilon sector values (same, exch, trace, diag)'] = sec
    lcv = {}
    for name, (a, b, c, d) in (('same', (0, 1, 0, 1)), ('exch', (0, 1, 1, 0)), ('trace', (0, 0, 1, 1)), ('diag', (0, 0, 0, 0))):
        Xa = ('AW', u6(a), None); Xb = ('AW', u6(b), None)
        legs = [('AW', u6(c), F.Q1), ('AW', u6(d), F.Q2)]
        lcv[name] = vs(K.lc(Xa, Xb, legs))
    res['lc pair kernel (same words)'] = lcv
    # placement split along Delta, P, M on the same rows: line part must vanish
    split = {}
    line0 = True
    for nm, gk in (('Delta', ('D0',)), ('P_b', ('P', T.B_DIR)), ('M_Om', ('M0', T.OMEGA))):
        for name, (a, b, c, d) in (('same', (0, 1, 0, 1)), ('exch', (0, 1, 1, 0)), ('trace', (0, 0, 1, 1))):
            Xa = ('AW', u6(a), None); Xb = ('AW', u6(b), None)
            legs = [('AW', u6(c), F.Q1), ('AW', u6(d), F.Q2)]
            tot, parts = K.ups(gk, Xa, Xb, legs, split=True)
            ln = C.vzero()
            for (w, st, adj), v in parts.items():
                if adj == 'line':
                    ln = C.vadd(ln, v)
            split['%s %s' % (nm, name)] = {'line': vs(ln), 'total': vs(tot['fin'])}
            line0 &= C.viszero(ln)
    res['placement split on F0 rows'] = split
    gates.append(gate('G-op composite lines vanish (Delta, P_b, M on F0 rows)', line0, True, line0,
                      'C_x = 0 for x = Delta, P_b, so(V): Upsilon_x is the special-edge part only'))
    Dd = {k: sp.sympify(v) for k, v in sec['Delta'].items()}
    L4 = {k: 4 * sp.sympify(v) for k, v in lcv.items()}
    pair = all(sp.simplify(Dd[k] - L4[k]) == 0 for k in ('same', 'exch', 'trace', 'diag'))
    gates.append(gate('G-op Upsilon^0_Delta = 4 lc (pair form, F0 rows)', sec['Delta'], {k: str(v) for k, v in L4.items()}, pair))
    tl = Dd['same'] + Dd['exch']; tr = Dd['same'] + Dd['exch'] + 6 * Dd['trace']
    ob = -(2 * NEW_PHI['A'] + 2 * 2 * th)                       # two A_perp letters, w = 1 each
    D1tl, D1tr = sp.expand(tl + ob), sp.expand(tr + ob)
    res['D_1 on O = int omega (iota_w1 A, iota_w2 A)'] = {
        'sum Upsilon^0_Delta: traceless': str(tl), 'trace': str(tr), 'one-body -(2 phi_A + 4 theta_perp)': str(ob),
        'D_1 traceless (symbolic theta)': str(D1tl), 'D_1 trace (symbolic theta)': str(D1tr),
        'D_1 at theta = 0 (TA3)': {'traceless': str(D1tl.subs(th, 0)), 'trace': str(D1tr.subs(th, 0))},
        'Konishi gamma': 'D_1 = 2 gamma_K: -48 u = 3 g^2 N/(2 pi^2) = 2 x 3 g^2 N/(4 pi^2)'}
    gates.append(gate('G-inv 20prime and Konishi', {'traceless': str(D1tl.subs(th, 0)), 'trace': str(D1tr.subs(th, 0))},
                      {'traceless': '0', 'trace': '-48'}, D1tl.subs(th, 0) == 0 and D1tr.subs(th, 0) == -48,
                      'invariant [I]: 20prime 0, Konishi 2 gamma_K = -48 u, gamma_K = 3 g^2 N/(4 pi^2)'))
    # D_1 = 4 x (the natural log-coefficient map): 4 (lc pair - {N, O}) with {N,O} = 4 O (two A letters)
    nat_tl = 4 * (sp.sympify(lcv['same']) + sp.sympify(lcv['exch'])) - 4 * 4
    nat_tr = 4 * (sp.sympify(lcv['same']) + sp.sympify(lcv['exch']) + 6 * sp.sympify(lcv['trace'])) - 4 * 4
    gates.append(gate('G-D1 = 4 x natural log map (F0)', {'traceless': str(nat_tl), 'trace': str(nat_tr)},
                      {'traceless': str(D1tl.subs(th, 0)), 'trace': str(D1tr.subs(th, 0))},
                      nat_tl == D1tl.subs(th, 0) and nat_tr == D1tr.subs(th, 0), 'no theta, no composite term'))
    # P_b: Upsilon_P on rows with b.(q1+q2) != 0
    b = T.B_DIR
    Q2P = np.array([0, 1, -1, 2])
    Pv = C.vadd(K.ups(('P', b), ('AW', u6(0), None), ('AW', u6(1), None), [('AW', u6(0), F.Q1), ('AW', u6(1), Q2P)])['fin'],
                K.ups(('P', b), ('AW', u6(0), None), ('AW', u6(1), None), [('AW', u6(1), Q2P), ('AW', u6(0), F.Q1)])['fin'])
    ib = 1j * complex(np.dot(b, F.Q1 + Q2P))
    cP = sp.nsimplify(F.symv(Pv) / F.symc(ib))
    thP = sp.Symbol('t_P')
    res['P_1 on F0'] = {'Upsilon_P(O) / d_b O': str(cP), 'P_1 / d_b O (t_P the uniform coefficient of S(P_b) in F_1^(1)(P_b))': str(cP - thP)}
    gates.append(gate('G-op Upsilon_P = 0 (F0)', str(cP), '0', cP == 0, 'P_1 = -t_P d_b O: 0 at t_P = 0 without any finite part of O'))
    # M, R
    zMR = all(sp.sympify(v) == 0 for nm in ('M_Om', 'R') for v in sec[nm].values())
    gates.append(gate('G-op Upsilon_M = Upsilon_R = 0 (F0)', {k: sec[k] for k in ('M_Om', 'R')}, 0, zMR,
                      'M_1 = -t_M rho_0(M) O, R_1 = -t_R rho_0(R) O'))
    # D_1 on the descendants F1 = {S(xi), O} (R7): sum Upsilon^0_Delta vs 4 lc and the one-body -(8 + 16)
    R = C.Rng(91)
    xi = T.XI_P
    rho = lambda w: sum(w[i] * (S1.SB[4 + i] @ xi) for i in range(6))
    rows = []
    for ip in range(3):
        w1, w2 = R.gv(6), R.gv(6)
        legs = [('AW', R.vec('AW'), R.mom()), ('lamP', R.vec('lamP'), R.mom())]
        tot = C.vzero()
        for wa, wb in ((w1, w2), (w2, w1)):
            Xa, Xb = ('AW', wa, None), ('lamP', rho(wb), None)
            tot = C.vadd(tot, C.vadd(K.ups(('D0',), Xa, Xb, legs)['fin'], K.ups(('D0',), Xa, Xb, legs[::-1])['fin']))
        rows.append((tot, [F.xi_F(1, w1, w2, xi, legs), F.xi_F(2, w1, w2, xi, legs)]))
    sol, ok = F.solve_lin(rows, 2)
    obF = -(NEW_PHI['A'] + NEW_PHI['lam'])
    res['R7 on F0 descendants'] = {'sum Upsilon^0_Delta on F1: (c_F1, c_F2)': [str(x) for x in sol], 'one-body': str(obF),
                                   'D_1(F1)': {'c1': str(sp.expand(sol[0] + obF)), 'c2': str(sp.expand(sol[1]))}, 'fit exact': ok}
    gates.append(gate('G-R7 on F0: D_1({S(xi),O}) = {S(xi), D_1 O}', res['R7 on F0 descendants']['D_1(F1)'], {'c1': '0', 'c2': '-16'},
                      ok and sp.expand(sol[0] + obF) == 0 and sp.expand(sol[1]) == -16,
                      'tests the gaugino one-body constant 16 = 4 n_F(lam) independently'))
    return res, gates


# ================================================================================================ TO2 families
def so6(dens, Lmax=8):
    alpha, alphap, beta = [sp.sympify(dens[k]) for k in ('same', 'exch', 'trace')]
    ob = -NEW_PHI['A']
    ident = sp.expand(alpha / 2 + ob)
    ok = ident == -8 and alphap / 2 == 8 and beta / 2 == -4
    spec, allok = {}, True
    for L in range(2, Lmax + 1):
        for M in range(0, L // 2 + 1):
            states = [s for s in itertools.product([0, 1], repeat=L) if sum(s) == M]
            idx = {s: i for i, s in enumerate(states)}
            n = len(states)
            Hm = np.zeros((n, n)); Hh = np.zeros((n, n)); Tm = np.zeros((n, n))
            for s in states:
                i = idx[s]
                Tm[idx[s[1:] + s[:1]], i] = 1
                for l in range(L):
                    j = (l + 1) % L
                    t = list(s); t[l], t[j] = t[j], t[l]; t = tuple(t)
                    Hm[i, i] += float(ident); Hm[idx[t], i] += float(alphap / 2)
                    Hh[i, i] += 1; Hh[idx[t], i] -= 1
            w, V = np.linalg.eig(Tm)
            cyc = V[:, np.abs(w - 1) < 1e-9]
            if cyc.shape[1] == 0:
                continue
            Qb, _ = np.linalg.qr(cyc)
            e1 = np.sort(np.linalg.eigvals(Qb.conj().T @ Hm @ Qb).real / -8.0)
            e2 = np.sort(np.linalg.eigvals(Qb.conj().T @ Hh @ Qb).real)
            good = bool(np.allclose(e1, e2, atol=1e-9))
            allok &= good
            spec['L%d_M%d' % (L, M)] = {'E': [round(x, 9) for x in e1], 'Heisenberg': [round(x, 9) for x in e2], 'pass': good}
    return {'density identity': str(ident), 'exchange': str(alphap / 2), 'trace': str(beta / 2), 'spectra': spec}, ok, allok


def twist_new(N, log=print):
    import cq_twist as TW
    F.patch()
    try:
        r = TW.run(N, kinds=('D0', 'Pn'), log=log)
    finally:
        F.unpatch()
    th = sp.Symbol('theta_perp')
    M0 = sp.Matrix([[sp.sympify(x) for x in row] for row in r['D0']['matrix_by_logbasis']['1']])
    logs0 = all(all(sp.sympify(x) == 0 for row in r['D0']['matrix_by_logbasis'][bb] for x in row) for bb in ['log2', 'log3', 'log5', 'log7'])
    ob = -2 * NEW_PHI['A'] - 2 * th * (2 + N)
    D1 = M0 + ob.subs(th, 0) * sp.eye(M0.shape[0])
    ev = sorted([sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m)], key=float)
    target = sorted([-32 * sum(sp.Rational(1, j) for j in range(1, S + 1)) for S in range(0, N + 1, 2)], key=float)
    Pn = sp.Matrix([[sp.sympify(x) for x in row] for row in r['Pn']['matrix_by_logbasis']['1']])
    Pzero = Pn == sp.zeros(*Pn.shape)
    return {'N': N, 'sum_Upsilon0_Delta_matrix': [[str(x) for x in row] for row in M0.tolist()], 'logs_zero': logs0,
            'one_body (symbolic theta)': str(ob), 'D1_eigenvalues (theta=0)': [str(x) for x in ev], 'target -32h(S)': [str(x) for x in target],
            'pass_spectrum': ev == target, 'sum Upsilon_{P_n} = 0 (two-field part)': bool(Pzero)}


def fsl2_new(N, log=print):
    import cq_fsl2 as FS
    F.patch()
    try:
        r = FS.run(N, n=(1, -1j, 0, 0), kinds=('M0', 'Pn'), log=log)
    finally:
        F.unpatch()
    M0 = sp.Matrix([[sp.sympify(x) for x in row] for row in r['M0']['matrix']])
    nb = M0.shape[0]
    ob = 2 * NEW_PHI['lam']
    D1 = M0 - ob * sp.eye(nb)
    ev = sorted([sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m)], key=lambda z: float(sp.re(z)))
    target = sorted([-32 * sum(sp.Rational(1, j) for j in range(1, s + 2)) for s in range(1, N + 1, 2)])
    ok = len(ev) == len(target) and all(sp.simplify(a - b) == 0 for a, b in zip(ev, target))
    return {'N': N, 'sum_Upsilon0_Delta_matrix': r['M0']['matrix'], 'fit_residual': r['M0']['fit_residual'],
            'one_body (theta=0)': str(-ob), 'D1_eigenvalues': [str(x) for x in ev], 'target -32h(n+1)': [str(x) for x in target],
            'pass_spectrum': bool(ok), 'Pn': r.get('Pn')}


def gluon_new(N, log=print):
    import cq_gluon as GL
    F.patch()
    try:
        r = GL.run(N, kinds=('M0', 'Pn', 'ward'), log=log)
    finally:
        F.unpatch()
    M0 = sp.Matrix([[sp.sympify(x) for x in row] for row in r['M0']['letter_matrix']])
    nb = M0.shape[0]
    ob = 2 * NEW_PHI['A']
    D1 = M0 - ob * sp.eye(nb)
    ev = sorted([sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m)], key=lambda z: float(sp.re(z)))
    target = sorted([-32 * sum(sp.Rational(1, j) for j in range(1, s + 3)) for s in range(0, N + 1, 2)])
    ok = len(ev) == len(target) and all(sp.simplify(a - b) == 0 for a, b in zip(ev, target))
    ward = all(v['letter_part_zero'] for v in r['ward'].values())
    return {'N': N, 'sum_Upsilon0_Delta_matrix': r['M0']['letter_matrix'], 'fit_exact': r['M0']['fit_exact'],
            'one_body (theta=0)': str(-ob), 'D1_eigenvalues': [str(x) for x in ev], 'target -32h(n+2)': [str(x) for x in target],
            'pass_spectrum': bool(ok), 'Pn letter part zero': r['Pn']['letter_zero'], 'ward_longitudinal_zero': bool(ward)}


def task_TO2():
    setup()
    res, gates = {}, []
    t0 = time.time()
    lg = lambda s: print('   ', s, flush=True)
    # F1 su(2) from the F0 densities
    D = F.bil_sector(('D0',))
    dens = {k: vs(v) for k, v in D.items()}
    r1, okd, oks = so6(dens)
    res['F1 su(2)'] = r1
    gates.append(gate('G-spec F1 density = -8u(1 - P + K/2)', [r1['density identity'], r1['exchange'], r1['trace']], ['-8', '8', '-4'], okd))
    gates.append(gate('G-spec F1 su(2) cyclic spectra L<=8 = Heisenberg', 'all sectors', 'Heisenberg', oks))
    # F2 su(1|1): op_fam.su11 with the new one-body constants (theta = 0)
    try:
        r2, g2 = F.su11(Lmax=6, log=lg)
        res['F2 su(1|1)'] = {'pass': r2['pass'], 'two_site_D1': r2['two_site_D1'],
                             'Upsilon = 4 lc + C (C from the composite engine; 0 here)': r2['Upsilon0 density = 4 lc + C^0 (per ordered pair and word)']}
        for g_ in g2:
            gates.append(gate(g_[0], str(g_[1]), str(g_[2]), g_[3]))
    except Exception as e:
        res['F2 su(1|1)'] = 'FAILED %r' % e
    # F3 twist two, F4 fermion sl(2), F6 gluon
    tw = {}
    for N in (0, 1, 2, 3, 4):
        tw[N] = twist_new(N, log=lg)
    res['F3 twist two'] = tw
    gates.append(gate('G-spec F3 twist two: D_1 = -32 h(S), S even <= 4', {N: tw[N]['D1_eigenvalues (theta=0)'] for N in tw}, '-32 h(S)',
                      all(tw[N]['pass_spectrum'] for N in tw)))
    gates.append(gate('G-op F3: sum Upsilon_{P_n} = 0 (no composite -1/3 d_n)', {N: tw[N]['sum Upsilon_{P_n} = 0 (two-field part)'] for N in tw},
                      True, all(tw[N]['sum Upsilon_{P_n} = 0 (two-field part)'] for N in tw)))
    fs = {}
    for N in (1, 2, 3):
        fs[N] = fsl2_new(N, log=lg)
    res['F4 fermion sl(2)'] = fs
    gates.append(gate('G-spec F4 fermion sl(2): D_1 = -32 h(n+1), n odd <= 3', {N: fs[N]['D1_eigenvalues'] for N in fs}, '-32 h(n+1)',
                      all(fs[N]['pass_spectrum'] for N in fs)))
    gl = {}
    for N in (0, 1):
        gl[N] = gluon_new(N, log=lg)
    res['F6 gluon sl(2)'] = gl
    gates.append(gate('G-spec F6 gluon sl(2): D_1 = -32 h(n+2), N <= 1', {N: gl[N]['D1_eigenvalues'] for N in gl}, '-32 h(n+2)',
                      all(gl[N]['pass_spectrum'] for N in gl)))
    res['seconds'] = round(time.time() - t0, 1)
    return res, gates
