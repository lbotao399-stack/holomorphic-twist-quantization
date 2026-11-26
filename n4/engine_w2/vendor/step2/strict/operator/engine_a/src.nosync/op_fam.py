"""Engine A (route A), operator side, tasks OP6 / OP7 / G-reg / G-spec on the families (operator_theory.tex Def
def:op-families): every number from the master formula hbar L_1(O)^(1)(x) = sum_{a<b} +- Upsilon_x(X_a,X_b)
- {hbar F_1^(1)(x), O}, the two-body kernels Upsilon_x = [eps^0] of the defect cycles (op_kern.ups), the one-body
terms from op_onebody.  Units u.

F0  scalar bilinears O = int omega (iota_w1 A, iota_w2 A): SO(6) sector values of Upsilon^0_Delta (same order alpha,
    exchanged alpha', trace beta per ordered output word), Upsilon_P, Upsilon^0_M, Upsilon_R, Upsilon^0_eta,
    Upsilon^0_K on the two-output leg set; Q_1 along xi in S_+ (x) W and xibar in S_- (x) W^* fitted on the functionals
    F1..F4 of Cor c7-Q; L_1^(0) (special-edge cycles of the pair without S block) on (c, A_V); D_1 and P_1 with the
    one-body terms; (R7) on the descendants F1 = {S^(1)(xi), O} (pairs (A_perp, lam_+)).
F1  su(2) / SO(6) planar spectra from (alpha, alpha', beta): D_1 density versus -8u (1 - P + K/2) (Minahan-Zarembo,
    Beisert's harmonic action on the scalars), cyclic su(2) spectra L <= 8 versus Heisenberg.
F2  su(1|1): on-shell two-site densities of Upsilon^0_Delta on {Z, psi}, graded cyclic spectra L <= 6 versus the
    harmonic action (ha_su11.json).
F3, F4, F6  twist two, fermion sl(2), gluon sl(2): the family code of step2/composite_qsk/composite/engine_a (cq_twist,
    cq_fsl2, cq_gluon, gauge completion included) with the kernel replaced by Upsilon (monkeypatched cq_gval.kernel);
    D_1 = sum Upsilon^0_Delta - one-body; eigenvalues versus -32 h(S)."""
import itertools, json, os, time
from fractions import Fraction
import numpy as np
import sympy as sp
import op_common as C, op_kern as K, op_onebody as OB, op_tables as T

QC, S1 = C.QC, C.S1
SB = S1.SB
LOGSYM = [sp.Integer(1), sp.Symbol('log2'), sp.Symbol('log3'), sp.Symbol('log5'), sp.Symbol('log7')]


def symv(v):
    return sp.expand(sum((sp.Rational(v[i][0]) + sp.I * sp.Rational(v[i][1])) * LOGSYM[i] for i in range(C.NB)))


def symc(z):
    z = complex(z)
    return sp.nsimplify(round(z.real, 9)) + sp.I * sp.nsimplify(round(z.imag, 9))


def u6(i):
    v = np.zeros(6, complex); v[i] = 1; return v


Q1 = np.array([1, 0, 2, -1]); Q2 = np.array([0, 1, -1, 1])


# ------------------------------------------------------------------------------------------------ patched kernel
_ORIG = {}


def patch():
    """route the composite-engine family code to the defect-cycle kernels: kernel(Xa, Xb, legs, 'D0') ->
    (Upsilon^0_Delta, 0), ('Pv', b) -> (Upsilon_{P_b}, 0) (intrinsic pair sign already in qa_core.pair_value)"""
    GV = C.GV
    if 'kernel' not in _ORIG:
        _ORIG['kernel'] = GV.kernel
    def kern(Xa, Xb, legs, kind):
        if kind == 'D0':
            v = K.ups(('D0',), Xa, Xb, legs)['fin']
        elif isinstance(kind, tuple) and kind[0] == 'Pv':
            v = K.ups(('P', np.asarray(kind[1])), Xa, Xb, legs)['fin']
        else:
            raise ValueError(kind)
        return v, C.vzero()
    GV.kernel = kern


def unpatch():
    if 'kernel' in _ORIG:
        C.GV.kernel = _ORIG['kernel']


# ------------------------------------------------------------------------------------------------ F0
def bil_sector(gk, q1=Q1, q2=Q2):
    """ordered-output values of Upsilon_x on (A_perp, A_perp) -> (A_perp A_perp): same / exchanged / trace / diagonal"""
    out = {}
    for name, (a, b, c, d) in (('same', (0, 1, 0, 1)), ('exch', (0, 1, 1, 0)), ('trace', (0, 0, 1, 1)), ('diag', (0, 0, 0, 0))):
        Xa = ('AW', u6(a), None); Xb = ('AW', u6(b), None)
        legs = [('AW', u6(c), q1), ('AW', u6(d), q2)]
        out[name] = K.ups(gk, Xa, Xb, legs)['fin']
    return out


def xi_F(kind, w1, w2, xi, legs):
    """the functionals F1..F4 of Cor c7-Q on legs (qa_tq4.F_on_legs, exact)"""
    d = {l[0]: l for l in legs}
    tw = complex(np.dot(w1, w2))
    rho = lambda w: sum(w[i] * (SB[4 + i] @ xi) for i in range(6))
    if kind == 1:
        a = d['AW'][1]; l = [x for x in legs if x[0] in ('lamP', 'lamM')][0][1]
        tot = np.dot(w1, a) * np.dot(rho(w2), l) + np.dot(w2, a) * np.dot(rho(w1), l)
    elif kind == 2:
        a = d['AW'][1]; l = [x for x in legs if x[0] in ('lamP', 'lamM')][0][1]
        tot = tw * sum(a[i] * np.dot(SB[4 + i] @ xi, l) for i in range(6))
    elif kind == 3:
        a = d['AV'][1]; l = [x for x in legs if x[0] in ('lamP', 'lamM')][0][1]
        tot = tw * sum(a[m] * np.dot(SB[m] @ xi, l) for m in range(4))
    else:
        c = d['c'][1][0]; ls = [x for x in legs if x[0] in ('lamsP', 'lamsM')][0][1]
        tot = tw * c * np.dot(xi, ls)
    return C.g(tot)


def solve_lin(rows, k):
    """exact solve of sum_j c_j F_j = v over the log basis (Gaussian rationals), from k rows, residual on the rest"""
    A = sp.Matrix([[symc(complex(float(F[0]), float(F[1]))) if False else (sp.Rational(F[0]) + sp.I * sp.Rational(F[1])) for F in Fs] for v, Fs in rows])
    Y = sp.Matrix([symv(v) for v, Fs in rows])
    sol = (A.H * A).inv() * (A.H * Y)
    res = sp.simplify(A * sol - Y)
    return [sp.nsimplify(sp.expand(x)) for x in sol], all(sp.simplify(x) == 0 for x in res)


def q1_bilinears(xi, chir, npts=2, seed=41):
    """two-body part of Q_1(O) along xi: Upsilon_xi(A_perp, A_perp) on the leg sets (AW lam), (AV lam'), (c lam*),
    both output orders (one even output: the functional coefficient is the sum), fitted on F1..F4"""
    R = C.Rng(seed)
    sw = (lambda t: t) if chir == 'P' else (lambda t: {'lamP': 'lamM', 'lamM': 'lamP', 'lamsP': 'lamsM', 'lamsM': 'lamsP'}.get(t, t))
    gk = ('xi', xi)
    fits = {}
    ok_all = True
    for ls, kinds in ((['AW', 'lamP'], (1, 2)), (['AV', 'lamM'], (3,)), (['c', 'lamsP'], (4,))):
        rows = []
        for ip in range(npts + len(kinds)):
            while True:
                w1, w2 = R.gv(6), R.gv(6)
                if ip == 0 and 1 in kinds:
                    w2 = np.dot(w1, w1) * w2 - np.dot(w1, w2) * w1
                    if np.dot(w1, w1) == 0:
                        continue
                    break
                if np.dot(w1, w2) != 0:
                    break
            legs = [(sw(t), R.vec(sw(t)), R.mom()) for t in ls]
            Xa = ('AW', w1, None); Xb = ('AW', w2, None)
            v = C.vadd(K.ups(gk, Xa, Xb, legs)['fin'], K.ups(gk, Xa, Xb, legs[::-1])['fin'])
            Fs = [xi_F(k_, w1, w2, xi, legs) for k_ in kinds]
            rows.append((v, Fs))
        sol, ok = solve_lin(rows, len(kinds))
        ok_all &= ok
        for k_, c_ in zip(kinds, sol):
            fits['a%d' % k_] = str(c_)
        fits['residual_free_%s' % '_'.join(ls)] = ok
    return fits, ok_all


def l0_bilinear(npts=3, seed=77):
    """L_1^(0)(O): special-edge cycles of (A_perp, A_perp) without S block on the outputs (c, A_V), both orders,
    fitted on (w1,w2) int omega (dc, A_V)"""
    R = C.Rng(seed)
    vals = []
    for ip in range(npts):
        while True:
            w1, w2 = R.gv(6), R.gv(6)
            if np.dot(w1, w2) != 0:
                break
        qc, ql = R.mom(), R.mom()
        pol = R.gv(4)
        Xa, Xb = ('AW', w1, None), ('AW', w2, None)
        cvec = np.array([1 + 0j])
        u = C.vadd(K.arity0(Xa, Xb, [('c', cvec, qc), ('AV', pol, ql)])['fin'],
                   K.arity0(Xa, Xb, [('AV', pol, ql), ('c', cvec, qc)])['fin'])
        base = C.g(complex(np.dot(w1, w2)) * 1j * complex(np.dot(qc, pol)))    # (w1,w2) (dc, A_V) on legs
        vals.append(C.vstr(C.vdiv(u, base)))
    return vals


def f0(log=print):
    out = {}
    gates = []
    t0 = time.time()
    D = bil_sector(('D0',))
    out['Upsilon0_Delta_sector'] = {k: C.vstr(v) for k, v in D.items()}
    alpha, alphap, beta = symv(D['same']), symv(D['exch']), symv(D['trace'])
    # traceless symmetric bilinear: sum over both orders = alpha + alpha'; trace bilinear: per I, both orders
    tl = alpha + alphap
    tr = sp.expand(alpha + alphap + 6 * beta)
    out['Upsilon0_Delta(O) traceless'] = str(tl)
    out['Upsilon0_Delta(O) trace (O_tr = sum_I (A_I,A_I))'] = str(tr)
    ob = OB.delta_word([('AW', 0), ('AW', 0)])
    D1tl = sp.expand(tl + ob); D1tr = sp.expand(tr + ob)
    out['D_1 traceless (symbolic theta)'] = str(D1tl); out['D_1 trace (symbolic theta)'] = str(D1tr)
    out['D_1 traceless at action theta'] = str(OB.at_action(D1tl)); out['D_1 trace at action theta'] = str(OB.at_action(D1tr))
    gates.append(('G-reg: Upsilon^0_Delta = 40/3 O (traceless), -104/3 O (trace)', {'traceless': str(tl), 'trace': str(tr)},
                  {'traceless': '40/3', 'trace': '-104/3'}, tl == sp.Rational(40, 3) and tr == sp.Rational(-104, 3)))
    gates.append(('G-reg: D_1 = 0 (traceless), -48 (trace) at theta = -1/3 (action side)',
                  {'traceless': str(OB.at_action(D1tl)), 'trace': str(OB.at_action(D1tr))}, {'traceless': '0', 'trace': '-48'},
                  OB.at_action(D1tl) == 0 and OB.at_action(D1tr) == -48))
    # SO(6) planar density for F1
    out['so6_density_ordered'] = {'alpha (same order)': str(alpha), "alpha' (exchanged)": str(alphap), 'beta (trace)': str(beta)}
    # P_b: Upsilon_P on (0,1,0,1) both orders = c * i b.(q1+q2)
    b = T.B_DIR
    Q2P = np.array([0, 1, -1, 2])                        # b.(q1 + q2) != 0
    Pv = C.vadd(K.ups(('P', b), ('AW', u6(0), None), ('AW', u6(1), None), [('AW', u6(0), Q1), ('AW', u6(1), Q2P)])['fin'],
                K.ups(('P', b), ('AW', u6(0), None), ('AW', u6(1), None), [('AW', u6(1), Q2P), ('AW', u6(0), Q1)])['fin'])
    ib = 1j * complex(np.dot(b, Q1 + Q2P))
    cP = sp.nsimplify(symv(Pv) / symc(ib))
    out['Upsilon_P(O) / d_b O'] = str(cP)
    PtrV = C.vadd(K.ups(('P', b), ('AW', u6(0), None), ('AW', u6(0), None), [('AW', u6(1), Q1), ('AW', u6(1), Q2P)])['fin'],
                  K.ups(('P', b), ('AW', u6(0), None), ('AW', u6(0), None), [('AW', u6(1), Q2P), ('AW', u6(1), Q1)])['fin'])
    out['Upsilon_P trace-type (0,0;1,1)'] = C.vstr(PtrV)
    P1 = sp.expand(cP - OB.thP['perp'])
    out['P_1(O) / d_b O (symbolic thetaP)'] = str(P1)
    gates.append(('G-reg: Upsilon_{P_b} = -1/3 d_b O; P_1 = -(1/3 + theta_P) d_b O', str(cP), '-1/3', cP == sp.Rational(-1, 3) and C.viszero(PtrV)))
    # M, R, eta, K on the two-output leg set
    for nm, gk in (('M0', ('M0', T.OMEGA)), ('R', ('R', T.RMAT))):
        s = bil_sector(gk)
        out['Upsilon_%s sector' % nm] = {k: C.vstr(v) for k, v in s.items()}
    zero_MR = all(C.viszero(v) for nm in ('M0', 'R') for v in bil_sector(('M0', T.OMEGA) if nm == 'M0' else ('R', T.RMAT)).values())
    gates.append(('Thm op-a (c),(d) on F0: Upsilon^0_M = C^0_M = 0, Upsilon_R = 0 on (A_perp,A_perp) -> A_perp A_perp', zero_MR, True, zero_MR))
    # eta and K intrinsic on the bilinear: leg sets (lam) and (none), (AV): values
    R = C.Rng(5)
    w1, w2 = R.gv(6), R.gv(6)
    Xa, Xb = ('AW', w1, None), ('AW', w2, None)
    eta_one = K.ups(('eta0', T.ETA_P), Xa, Xb, [('lamP', R.vec('lamP'), R.mom())])['fin']
    out['Upsilon^0_eta(A_perp,A_perp) on a single lam (colour: zero on the singlet)'] = C.vstr(eta_one)
    K_none = K.ups(('K0', b), Xa, Xb, [], dmax=2)['fin']
    out['Upsilon^0_K(A_perp,A_perp) on (none) (vacuum)'] = C.vstr(K_none)
    # Q_1 along xi, both chiralities
    for chir, xi in (('P', T.XI_P), ('M', T.XI_M)):
        fits, ok = q1_bilinears(xi, chir)
        out['Q_1 two-body fit (xi in %s)' % ('S_+ (x) W' if chir == 'P' else 'S_- (x) W^*')] = fits
        a1 = sp.sympify(fits['a1'])
        cQ = sp.expand(a1 - OB.P_XI.subs(sp.log(sp.Rational(3, 2)), sp.Symbol('log3') - sp.Symbol('log2')) - OB.thXi['perp'])
        out['Q_1(O)|traceless / F1 (symbolic theta^xi_perp)' + chir] = str(cQ)
        tgt = {'a1': 2 * sp.Symbol('log2') - 2 * sp.Symbol('log3'), 'a2': 4 * sp.Symbol('log3') - 4 * sp.Symbol('log2'),
               'a3': 4 * sp.Symbol('log3') - 4 * sp.Symbol('log2'), 'a4': sp.Integer(0)}
        okv = ok and all(sp.simplify(sp.sympify(fits[k_]) - v) == 0 for k_, v in tgt.items())
        gates.append(('G-reg: Q_1 two-body = -2L B1 + 4L B2 + 4L B3 + 0 B4 (xi in %s)' % chir, fits, {k_: str(v) for k_, v in tgt.items()}, okv))
    # L_1^(0)
    l0 = l0_bilinear()
    out['L_1^(0)(O) / ((w1,w2) int omega (dc, A_V)), psi = 0'] = l0
    tgt0 = C.vstr([(Fraction(-2), Fraction(0)), (Fraction(4), Fraction(0)), (Fraction(-4), Fraction(0)), (0, 0), (0, 0)])
    gates.append(('G-reg: L_1^(0)(O) = -(2 + 4L)(w1,w2) int omega (dc, A_V), psi = 0', l0, tgt0, all(x == tgt0 for x in l0)))
    out['seconds'] = round(time.time() - t0, 1)
    log('  F0 bilinears done %.1fs' % (time.time() - t0))
    return out, gates


def f0_R7(npts=3, seed=91, log=print):
    """(R7) one-sided on F0: D_1 on the descendants F1(w1,w2) = {S^(1)(xi), O(w1,w2)} (pairs (A_perp, lam_+) with the
    letter vector rho(w)xi), outputs (A_perp, lam_+) both orders; target D_1(F1) = 0 F1 - 16 F2 (D_1 O = -8 (w1.w2) O_tr,
    {S(xi), O_tr} = 2 int (rho(A_perp) xi, lam))"""
    R = C.Rng(seed)
    xi = T.XI_P
    rho = lambda w: sum(w[i] * (SB[4 + i] @ xi) for i in range(6))
    rows = []
    ob = OB.at_action(OB.delta_word([('AW', 0), ('lamP', 0)]))
    for ip in range(npts):
        w1, w2 = R.gv(6), R.gv(6)
        legs = [('AW', R.vec('AW'), R.mom()), ('lamP', R.vec('lamP'), R.mom())]
        tot = C.vzero()
        for wa, wb in ((w1, w2), (w2, w1)):
            Xa, Xb = ('AW', wa, None), ('lamP', rho(wb), None)
            tot = C.vadd(tot, C.vadd(K.ups(('D0',), Xa, Xb, legs)['fin'], K.ups(('D0',), Xa, Xb, legs[::-1])['fin']))
        F1v = xi_F(1, w1, w2, xi, legs); F2v = xi_F(2, w1, w2, xi, legs)
        rows.append((tot, [F1v, F2v]))
    sol, ok = solve_lin(rows, 2)
    D1F1 = sp.expand(sol[0] + ob); D1F2 = sp.expand(sol[1])
    res = {'sum Upsilon^0_Delta on F1: coefficient of F1': str(sol[0]), 'coefficient of F2': str(sol[1]),
           'one-body on (A_perp, lam) at action theta': str(ob), 'D_1(F1) = c1 F1 + c2 F2': {'c1': str(D1F1), 'c2': str(D1F2)},
           'fit residual free': ok}
    gate = ('G-R (R7) on F0: D_1({S(xi),O}) = {S(xi), D_1 O}: D_1(F1) = 0 F1 - 16 F2', res['D_1(F1) = c1 F1 + c2 F2'],
            {'c1': '0', 'c2': '-16'}, ok and D1F1 == 0 and D1F2 == -16)
    log('  F0 R7: %s' % res)
    return res, [gate]


# ------------------------------------------------------------------------------------------------ F1 (scalars)
def so6_spectra(dens, Lmax=8, log=print):
    """density (units u, planar factor 1/2 per ordered kernel) h = 1/2 (alpha 1 + alpha' P + beta K) minus one-body;
    compare with -8u (1 - P + K/2); su(2) cyclic spectra L <= Lmax vs Heisenberg sum (1 - P)"""
    alpha, alphap, beta = [sp.sympify(dens[k]) for k in ('alpha (same order)', "alpha' (exchanged)", 'beta (trace)')]
    ob = OB.at_action(OB.delta_word([('AW', 0)]))           # per letter
    ident = sp.expand(alpha / 2 + ob)
    res = {'D_1 density: identity': str(ident), 'exchange': str(alphap / 2), 'trace': str(beta / 2),
           'target -8u(1 - P + K/2)': {'identity': '-8', 'exchange': '8', 'trace': '-4'}}
    ok = ident == -8 and alphap / 2 == 8 and beta / 2 == -4
    # su(2) spectra: H = sum_l (ident + exch P); E = D_1 / (-8u) vs eigenvalues of sum (1 - P)
    spec = {}
    allok = True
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
            # cyclic subspace
            w, V = np.linalg.eig(Tm)
            cyc = V[:, np.abs(w - 1) < 1e-9]
            if cyc.shape[1] == 0:
                continue
            Qb, _ = np.linalg.qr(cyc)
            e1 = np.sort(np.linalg.eigvals(Qb.conj().T @ Hm @ Qb).real / -8.0)
            e2 = np.sort(np.linalg.eigvals(Qb.conj().T @ Hh @ Qb).real)
            good = np.allclose(e1, e2, atol=1e-9)
            allok &= good
            spec['L%d_M%d' % (L, M)] = {'E = D_1/(-8u)': [round(x, 10) for x in e1], 'Heisenberg': [round(x, 10) for x in e2], 'pass': bool(good)}
    res['su2_cyclic_spectra'] = spec
    log('  F1 su(2) spectra L<=%d: %s, density MZ: %s' % (Lmax, allok, ok))
    return res, [('G-spec F1: scalar D_1 density = -8u(1 - P + K/2) (Minahan-Zarembo / harmonic action)', res['D_1 density: identity'] + ' | ' + res['exchange'] + ' | ' + res['trace'], '-8 | 8 | -4', ok),
                 ('G-spec F1: su(2) cyclic spectra L <= %d of D_1/(-8u) = Heisenberg sum(1-P)' % Lmax, 'all sectors', 'Heisenberg', allok)]


# ------------------------------------------------------------------------------------------------ F2 su(1|1)
def su11(Lmax=6, log=print):
    import cq_su11 as S11, cq_fsl2 as F2, cq_families as FM
    patch()
    try:
        Zl, Pl = S11.LET['Z'], S11.LET['psi']
        good = [q for q in S11.NULLS if abs(S11.lol('psi', q)) > 1e-9]
        q1, q2 = good[0], good[1]
        lets = {'Z': Zl, 'psi': Pl}
        dens = {}
        pairchk = {}
        for pa, pb in itertools.product(['Z', 'psi'], repeat=2):
            words = [(pa, pb)] if pa == pb else [(pa, pb), (pb, pa)]
            for w in words:
                legs = [S11.leg(w[0], q1), S11.leg(w[1], q2)]
                norm = S11.lol(w[0], q1) * S11.lol(w[1], q2)
                v = K.ups(('D0',), lets[pa], lets[pb], legs)['fin']
                dens[(pa, pb, w)] = sp.nsimplify(F2.symv(v) / 2 / F2.symc(norm))
                # G-D1sum / Conj op-pair on the density: 4 lc + C^0_Delta (two-letter log kernel, composite kernel of Part C)
                lv = C.GV.logkernel(lets[pa], lets[pb], legs)
                cv = C.GV.combine(_ORIG['kernel'](lets[pa], lets[pb], legs, 'D0'), C.GV.VVSIGN)
                ref = C.vadd(C.vscale(lv, (Fraction(4), Fraction(0))), cv)
                pairchk[(pa, pb, w)] = C.veq(v, ref)
        tmap = {'Z': 'AW', 'psi': 'lamP'}
        h2 = {}
        for (pa, pb, w), dv in dens.items():
            ob = (OB.at_action(OB.delta_letter(tmap[pa])) / 2 + OB.at_action(OB.delta_letter(tmap[pb])) / 2) if w == (pa, pb) else 0
            h2.setdefault((pa, pb), {})[w] = sp.nsimplify(dv + ob)
        target = json.load(open(os.path.join(C.ROOT, 'step2', 'composite_qsk', 'composite', 'theory', 'src.nosync', 'ha_su11.json')))
        spec = {}
        allok = True
        for L in range(2, Lmax + 1):
            for M in range(0, L + 1):
                ev = FM.graded_cyclic_spectrum(h2, L, M)
                E_ = [sp.nsimplify(sp.simplify(-e / 8)) for e in ev]
                tgt = []
                for val, mult in target.get('L%d_M%d' % (L, M), []):
                    tgt += [sp.sympify(val)] * mult
                ok = len(E_) == len(tgt) and np.allclose(sorted([float(sp.N(x)) for x in E_]), sorted([float(sp.N(x)) for x in tgt]))
                allok &= bool(ok)
                spec['L%d_M%d' % (L, M)] = {'E_from_D1': [str(x) for x in E_], 'target': [str(x) for x in tgt], 'pass': bool(ok)}
        res = {'two_site_Upsilon0_Delta (units u, planar 1/2, normalised)': {str(k): str(v) for k, v in dens.items()},
               'two_site_D1': {str(k): {str(w): str(v) for w, v in d.items()} for k, d in h2.items()},
               'spectra': spec, 'pass': bool(allok),
               'Upsilon0 density = 4 lc + C^0 (per ordered pair and word)': {str(k): v for k, v in pairchk.items()}}
        okp = all(pairchk.values())
        log('  F2 su(1|1) spectra L<=%d: %s; Upsilon = 4lc + C on the densities: %s' % (Lmax, allok, okp))
        return res, [('G-spec F2: su(1|1) graded cyclic spectra L <= %d of D_1/(-8u) = harmonic action' % Lmax, 'all sectors', 'ha_su11.json', allok),
                     ('G-D1sum / G-D1pair on F2 densities (on shell): Upsilon^0_Delta = 4 lc + C^0_Delta for every ordered pair and word', okp, True, okp)]
    finally:
        unpatch()


# ------------------------------------------------------------------------------------------------ F3, F4, F6
def twist(N, log=print):
    import cq_twist as TW
    patch()
    try:
        r = TW.run(N, kinds=('D0', 'Pn'), log=log)
    finally:
        unpatch()
    M0 = sp.Matrix([[sp.sympify(x) for x in row] for row in r['D0']['matrix_by_logbasis']['1']])
    logs0 = all(all(sp.sympify(x) == 0 for row in r['D0']['matrix_by_logbasis'][bb] for x in row) for bb in ['log2', 'log3', 'log5', 'log7'])
    ob = OB.at_action(OB.delta_letter('AW') * 2 - 2 * OB.thD['perp'] * N).subs(OB.thD['perp'], sp.Rational(-1, 3))
    D1 = M0 + ob * sp.eye(M0.shape[0])
    ev = sorted([sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m)], key=float)
    target = sorted([-32 * sum(sp.Rational(1, j) for j in range(1, S + 1)) for S in range(0, N + 1, 2)], key=float)
    Pn = sp.Matrix([[sp.sympify(x) for x in row] for row in r['Pn']['matrix_by_logbasis']['1']])
    a1, a2 = sp.symbols('a1 a2')
    gP = True
    for ik, k in enumerate(range(N // 2 + 1)):
        img = sum(Pn[a, ik] * a1 ** a * a2 ** (N + 1 - a) for a in range(N + 2))
        Bk = 4 * (a1 ** k * a2 ** (N - k) + a1 ** (N - k) * a2 ** k) if 2 * k != N else 8 * a1 ** k * a2 ** k
        gP &= sp.expand(img - sp.Rational(-1, 3) * (a1 + a2) * Bk) == 0
    out = {'N': N, 'sum_Upsilon0_Delta_matrix': [[str(x) for x in row] for row in M0.tolist()], 'logs_zero': logs0,
           'one_body_at_action': str(ob), 'D1_eigenvalues': [str(x) for x in ev], 'target_-32h(S)': [str(x) for x in target],
           'pass_spectrum': ev == target, 'Upsilon_Pn = -1/3 d_n (two-field part)': bool(gP),
           'seconds': r['D0']['seconds'] + r['Pn']['seconds']}
    log('  twist two N=%d: D1 eig %s target %s, P_n %s' % (N, ev, target, gP))
    return out


def fsl2(N, log=print):
    import cq_fsl2 as FS
    patch()
    try:
        r = FS.run(N, n=(1, -1j, 0, 0), kinds=('M0', 'Pn'), log=log)
    finally:
        unpatch()
    M0 = sp.Matrix([[sp.sympify(x) for x in row] for row in r['M0']['matrix']])
    nb = M0.shape[0]
    ob = (2 * OB.PHI['lam'] + 2 * sp.Rational(-1, 3) * (3 + N))
    D1 = M0 - ob * sp.eye(nb)
    ev = sorted([sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m)], key=lambda z: float(sp.re(z)))
    target = sorted([-32 * sum(sp.Rational(1, j) for j in range(1, s + 2)) for s in range(1, N + 1, 2)])
    ok = len(ev) == len(target) and all(sp.simplify(a - b) == 0 for a, b in zip(ev, target))
    out = {'N': N, 'sum_Upsilon0_Delta_matrix': r['M0']['matrix'], 'fit_residual': r['M0']['fit_residual'],
           'one_body_at_action': str(-ob), 'D1_eigenvalues': [str(x) for x in ev], 'target_-32h(n+1)': [str(x) for x in target],
           'pass_spectrum': bool(ok), 'Pn': r.get('Pn')}
    log('  fermion sl(2) N=%d: D1 eig %s target %s' % (N, ev, target))
    return out


def gluon(N, log=print):
    """gluon sl(2) tr(D_n^k F D_n^{N-k} F) (cq_gluon: gauge completion, on-shell legs) with Upsilon: D_1 = sum Upsilon^0_Delta
    - one-body, one-body -(2 phi_A + 2 theta_V (4 + N)); Ward gate: one longitudinal leg -> two-field part 0"""
    import cq_gluon as GL
    patch()
    try:
        r = GL.run(N, kinds=('M0', 'Pn', 'ward'), log=log)
    finally:
        unpatch()
    M0 = sp.Matrix([[sp.sympify(x) for x in row] for row in r['M0']['letter_matrix']])
    nb = M0.shape[0]
    ob = 2 * OB.PHI['A'] + 2 * sp.Rational(-1, 3) * (4 + N)
    D1 = M0 - ob * sp.eye(nb)
    ev = sorted([sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m)], key=lambda z: float(sp.re(z)))
    target = sorted([-32 * sum(sp.Rational(1, j) for j in range(1, s + 3)) for s in range(0, N + 1, 2)])
    ok = len(ev) == len(target) and all(sp.simplify(a - b) == 0 for a, b in zip(ev, target))
    ward = all(v['letter_part_zero'] for v in r['ward'].values())
    out = {'N': N, 'sum_Upsilon0_Delta_matrix': r['M0']['letter_matrix'], 'fit_exact': r['M0']['fit_exact'],
           'one_body_at_action': str(-ob), 'D1_eigenvalues': [str(x) for x in ev], 'target_-32h(n+2)': [str(x) for x in target],
           'pass_spectrum': bool(ok), 'Pn': {'letter_zero': r['Pn']['letter_zero']}, 'ward_longitudinal_zero': bool(ward)}
    log('  gluon N=%d: D1 eig %s target %s ward %s Pn %s' % (N, ev, target, ward, r['Pn']['letter_zero']))
    return out
