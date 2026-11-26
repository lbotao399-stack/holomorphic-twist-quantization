"""Lane W2, task A1 (position-dependent part): the (xi, eta) arity-two equation on two legs in frame Psi.

R2 = Ob2(xi,eta) - F1([xi,eta]) + {F1(xi), S(eta)} + {S(xi), F1(eta)}        ({F1^(0), S^(2)} = 0 on two legs)
  [xi, eta] = c_D Delta + M_omega + R_r: identified at tree level by S([xi,eta]) = {S(xi),S(eta)} - Q S^(2)(xi, rho(x)eta)
             (classical master equation at arity two, gate G-MME(xi,eta), exact fit onto S(Delta), S(M_e), S(R_e))
  F1(Delta)|_2 = 4 N o j + sum_d th^Delta_d S(Delta)_d   (TA2), F1(M)|_2 = sum_d th^M_d S(M)_d (Ob1(M)|_2 = 0, TA2),
  F1(R)|_2 = sum_d th^R_d S(R)_d,
  F1(xi)|_2 = (L - 79/12)(T1+T2) o j + th^xi_V S^V_2(xi) + th^xi_perp S^perp_2(xi),
  F1(eta)|_2 = sum_mu x^mu (L - 79/12)(T1+T2)(rho(e_mu)eta) o j - (3L - 3/2) s0 - 5/2 u0 + th^eta_V S^V(eta) + th^eta_perp S^perp(eta)
             (pullback of the former arity-one solution; gate G-ar1(eta): Q F1(eta) + {F1^(0), S(eta)} = Ob1(eta) on the engine data).
psi: generic degree -2 functionals of position degree one, psi = sum_mu x^mu psi_mu, psi_mu every two-leg local functional of
weight 5 ((A,c*), (lam*,lam*), (cbar,A*), (cbar, d cbar)); weight-4 translation-invariant degree -2 functionals vanish.
Canonical data per configuration: (alpha, beta^0..3)."""
import os, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
import w2fun as W
import w2sym as WS
import w2dens as D
import w2dfun as DF
import w2lin as WL
import hk2_tasks as T1
import w2_run_eng1 as R1
OUTW = os.path.join(H.OUTD, 'w2')
LOGN = ['1', 'log2', 'log3', 'log5', 'log7']
CPART = [Fraction(-79, 12), Fraction(-1), Fraction(1), Fraction(0), Fraction(0)]          # L - 79/12
CS0 = [Fraction(3, 2), Fraction(3), Fraction(-3), Fraction(0), Fraction(0)]             # -(3L - 3/2)
CU0 = [Fraction(-5, 2), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]             # -5/2
ONE = [Fraction(1)] + [Fraction(0)] * 4
SS = DF.SS
SMALL = ('c', 'cb', 'cbs')


def antis(n, i, j):
    m = np.zeros((n, n)); m[i, j] = 1; m[j, i] = -1
    return m


OMB = [(i, j) for i in range(4) for j in range(i + 1, 4)]
RBS = [(i, j) for i in range(6) for j in range(i + 1, 6)]


def N_j():
    """N o j = 2 int (A, A^* - d cbar) - 4 int (lam^*, lam) - int (c^*, c)"""
    F = D.PF()
    F.add((), 'A', 'As', D.const_blk(2 * np.eye(10)))
    def bcb(k1, k2):
        M = np.zeros((10, 1), dtype=complex)
        for mu in range(4):
            M[mu, 0] = -2 * 1j * k2[mu]
        return M
    F.add((), 'A', 'cb', bcb)
    F.add((), 'ls', 'l', D.const_blk(-4 * np.eye(16)))
    F.add((), 'cs', 'c', D.const_blk(-np.eye(1)))
    return F


def dsAdsA():
    """int (d^*A_V, d^*A_V): blk[i,j] = -k1_i k2_j (mode-model F_dsAdsA)"""
    def b(k1, k2):
        M = np.zeros((10, 10), dtype=complex)
        M[:4, :4] = -np.outer(k1[:4], k2[:4])
        return M
    F = D.PF(); F.add((), 'A', 'A', b)
    return F


# ------------------------------------------------------------------------------------------------ generic psi (vectorised)
PSI_FAM = [('A', 'cs', None), ('ls', 'ls', None), ('cb', 'As', None), ('cb', 'cb', 2)]     # deriv: factor i k_leg2_nu


def psi_labels():
    out = []
    for (s1, s2, der) in PSI_FAM:
        for mu in range(4):
            if der is None:
                if s1 == s2:
                    for i in range(D.DIM[s1]):
                        for j in range(i, D.DIM[s2]):
                            out.append((mu, s1, s2, i, j, None))
                else:
                    for i in range(D.DIM[s1]):
                        for j in range(D.DIM[s2]):
                            out.append((mu, s1, s2, i, j, None))
            else:
                for nu in range(4):
                    out.append((mu, s1, s2, 0, 0, nu))
    return out


def _Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, f12, f21):
    """coefficient matrix of E in the value of Q(int phi_s1^T E f phi_s2) on legs (a1,u1,k1), (a2,u2,k2)"""
    O, Dm = D.OFF, D.DIM
    P = D.PAR
    M = np.zeros((Dm[s1], Dm[s2]), dtype=complex)
    blk = lambda q, s, a: q[O[s]:O[s] + Dm[s], O[a]:O[a] + Dm[a]]
    if s2 == a2:
        M += f12 * np.outer(blk(qk1, s1, a1) @ u1, u2)
    if s2 == a1:
        M += (-1) ** (P[a2] * P[s2]) * f21 * np.outer(blk(qk2, s1, a2) @ u2, u1)
    if s1 == a1:
        M += (-1) ** P[s1] * f12 * np.outer(u1, blk(qk2, s2, a2) @ u2)
    if s1 == a2:
        M += (-1) ** (P[s1] * P[a1]) * (-1) ** P[s1] * f21 * np.outer(u2, blk(qk1, s2, a1) @ u1)
    return M


def psi_canon_rows(qp, labels, t1, u1, t2, u2, p):
    """canonical vectors (alpha, beta0..3) of Q(x^mu psi_E) for every label"""
    a1 = D.SLOT_OF_LT.get(t1, t1); a2 = D.SLOT_OF_LT.get(t2, t2)
    p = np.asarray(p, dtype=complex)
    E = np.eye(4)
    out = np.zeros((len(labels), 5), dtype=complex)
    qk1 = qp(p)
    cache = {}
    for mu in range(4):
        vals = []
        for t in D.TV:
            k2 = -p - t * E[mu]
            qk2 = qp(k2)
            fam = {}
            for (s1, s2, der) in PSI_FAM:
                if der is None:
                    fam[(s1, s2, None)] = _Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1.0, 1.0)
                else:
                    for nu in range(4):
                        fam[(s1, s2, nu)] = _Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1j * k2[nu], 1j * p[nu])
            vals.append(fam)
        cache[mu] = vals
    for n, (mu, s1, s2, i, j, nu) in enumerate(labels):
        vals = cache[mu]
        key = (s1, s2, nu)
        def ev(fam):
            M = fam[key]
            if s1 == s2 and nu is None and i != j:
                return M[i, j] + M[j, i]
            return M[i, j]
        w = [ev(f) for f in vals]
        out[n, 0] = -1j * sum(c * v for c, v in zip(D.W1, w))
        out[n, 1 + mu] = -1j * w[0]
    return out


# ------------------------------------------------------------------------------------------------ tree columns
def build_tree(xi, eta, log=print):
    t0 = time.time()
    qp = D.qpoly()
    log('   qpoly %.0f s' % (time.time() - t0))
    gS = D.gpoly(lambda mm: W.S2xi(mm, xi), 0)
    gT = D.gpoly(lambda mm: W.T1j(mm, xi) + W.T2(mm, xi), 0)
    gV = D.gpoly(lambda mm: W.SV(mm, xi), 0)
    gP = D.gpoly(lambda mm: W.Sperp(mm, xi), 0)
    g0 = D.gpoly(lambda mm: T1.F_dsAdsA(mm), 0)
    log('   gpolys %.0f s' % (time.time() - t0))
    Seta = DF.S_eta(eta)
    SV_eta = D.PF(); SP_eta = DF.s0(eta); T12_eta = D.PF()
    for mu in range(4):
        x = SS[mu] @ eta
        SV_eta = SV_eta + DF.S_xi(x, ('T1', 'T3')).times_x(mu)
        SP_eta = SP_eta + DF.S_xi(x, ('T2', 'T4')).times_x(mu)
        T12_eta = T12_eta + DF.S_xi(x, ('T1', 'T2')).times_x(mu)
    tree = {'qp': qp, 'gS': gS, 'g0': g0, 'Seta': Seta}
    # classical MME: X = {S(xi), S(eta)} - Q S^(2)(xi, rho(x) eta)
    X = D.brd(gS, 0, Seta) + D.Qd(DF.S2_xieta(xi, eta), qp).scale(-1)
    tree['X'] = X
    gens = {'Delta': DF.S_Delta()}
    for (i, j) in OMB:
        gens['M%d%d' % (i, j)] = DF.S_M(antis(4, i, j))
    for (i, j) in RBS:
        gens['R%d%d' % (i, j)] = DF.S_R(antis(6, i, j))
    tree['gens'] = gens
    # R2 columns
    known = [('K_T12', D.brd(gT, 0, Seta) + D.brd(gS, 0, T12_eta), CPART),
             ('K_s0', D.brd(gS, 0, DF.s0(eta)), CS0),
             ('K_u0', D.brd(gS, 0, DF.u0(eta)), CU0)]
    theta = [('thx_V', D.brd(gV, 0, Seta)), ('thx_perp', D.brd(gP, 0, Seta)),
             ('the_V', D.brd(gS, 0, SV_eta)), ('the_perp', D.brd(gS, 0, SP_eta))]
    tree['known'] = known; tree['theta'] = theta
    log('   tree columns %.0f s' % (time.time() - t0))
    return tree


def fit_bracket(tree, configs, log=print):
    """exact fit of X = {S(xi),S(eta)} - Q S^(2) onto S(Delta), S(M_ij), S(R_ij) on the configurations"""
    names = list(tree['gens'])
    rows, rhs = [], []
    for (t1, u1, t2, u2, p) in configs:
        xv = D.canon_vec(tree['X'], t1, u1, t2, u2, p)[:5]
        gv = [D.canon_vec(tree['gens'][nm], t1, u1, t2, u2, p)[:5] for nm in names]
        for c in range(5):
            rows.append([gv[k][c] for k in range(len(names))]); rhs.append(xv[c])
    A = np.array(rows); b = np.array(rhs)
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    res = float(np.abs(A @ x - b).max())
    coef = {nm: complex(np.round(x[k].real, 9), np.round(x[k].imag, 9)) for k, nm in enumerate(names)}
    return coef, res, float(np.abs(b).max())


def run(tag, xi, eta, log=print, nfit=4, zero_ob=()):
    data = json.load(open(os.path.join(OUTW, tag + '.json')))
    t0 = time.time()
    tree = build_tree(xi, eta, log)
    # G-MME / bracket identification on tree configurations
    R = np.random.default_rng(77)
    def rpol(t):
        B = H.E.BASIS[t]
        while True:
            c = R.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
    cfgs = []
    for (t1, t2) in R1.BOS:
        for _ in range(nfit):
            p = R1.MOMS[R.integers(0, len(R1.MOMS))]
            cfgs.append((t1, rpol(t1), t2, rpol(t2), p))
    coef, res, scale = fit_bracket(tree, cfgs)
    cD = coef['Delta']
    om = sum(coef['M%d%d' % ij].real * antis(4, *ij) for ij in OMB) + 1j * sum(coef['M%d%d' % ij].imag * antis(4, *ij) for ij in OMB)
    rr = sum(coef['R%d%d' % ij].real * antis(6, *ij) for ij in RBS) + 1j * sum(coef['R%d%d' % ij].imag * antis(6, *ij) for ij in RBS)
    pair = complex(np.asarray(xi) @ np.asarray(eta))
    out = {'tag': tag, 'G-MME(xi,eta) fit residual': res, 'scale': scale, 'c_D': str(cD), '(xi,eta)': str(pair),
           'c_D / (xi,eta)': str(cD / pair) if abs(pair) > 0 else 'pairing 0',
           'omega': np.round(om, 6).tolist().__str__(), 'r': np.round(rr, 6).tolist().__str__()}
    log('   bracket: c_D %s, (xi,eta) %s, fit residual %.2e (scale %.1f)' % (cD, pair, res, scale))
    # F1([xi, eta]) columns
    SDel = tree['gens']['Delta']
    def comb(prefix, pairs_, cfun, n):
        F = D.PF()
        for ij in pairs_:
            c = cfun(ij)
            if abs(c) > 1e-12:
                F = F + tree['gens']['%s%d%d' % ((prefix,) + ij)].scale(c)
        return F
    SM = comb('M', OMB, lambda ij: complex(coef['M%d%d' % ij]), 4)
    SR = comb('R', RBS, lambda ij: complex(coef['R%d%d' % ij]), 6)
    known = list(tree['known'])
    theta = list(tree['theta'])
    if abs(cD) > 1e-12:
        known.append(('K_NDelta', N_j().scale(-4 * cD), ONE))
        for d in ('perp', 'lam', 'VPsi'):
            theta.append(('thD_' + d, DF.sector(SDel, d).scale(-cD)))
    if SM.d:
        for d in ('perp', 'lam', 'VPsi'):
            theta.append(('thM_' + d, DF.sector(SM, d).scale(-1)))
    if SR.d:
        for d in ('perp', 'lam'):
            theta.append(('thR_' + d, DF.sector(SR, d).scale(-1)))
    labels = psi_labels()
    log('   columns: %d known, %d theta, %d psi; %.0f s' % (len(known), len(theta), len(labels), time.time() - t0))
    # rows
    rowsR, rhsR = [], [[] for _ in range(5)]
    poles = []
    ncfg = 0
    for key, recs in data.items():
        t1, t2 = key.split('|')
        for r in recs:
            u1 = np.array([complex(a, b) for a, b in r['u1']]); u2 = np.array([complex(a, b) for a, b in r['u2']])
            p = r['p']
            ob = [[(Fraction(a), Fraction(b)) for a, b in r['val'][k]] for k in ('0', '0b0', '0b1', '0b2', '0b3')]
            if key in zero_ob:                       # negative control: drop the obstruction in this sector
                ob = [[(Fraction(0), Fraction(0))] * 5 for _ in range(5)]
            poles.append(all(all(Fraction(x[0]) == 0 and Fraction(x[1]) == 0 for x in r['val'][k]) for k in ('1', '1b0', '1b1', '1b2', '1b3')))
            kv = [([WS.cround(z) for z in D.canon_vec(F, t1, u1, t2, u2, p)[:5]], co) for _, F, co in known]
            tv = [[WS.cround(z) for z in D.canon_vec(F, t1, u1, t2, u2, p)[:5]] for _, F in theta]
            qv = psi_canon_rows(tree['qp'], labels, t1, u1, t2, u2, p)
            qv = [[WS.cround(z) for z in row] for row in qv]
            ncfg += 1
            for c in range(5):
                for part in (0, 1):
                    row = []
                    for qrow in qv:
                        qr, qi = qrow[c]
                        row += ([-qr, qi] if part == 0 else [-qi, -qr])
                    for trow in tv:
                        tr, ti = trow[c]
                        row += ([tr, -ti] if part == 0 else [ti, tr])
                    rowsR.append(row)
                    for bidx in range(5):
                        val = -(ob[c][bidx][part])
                        for (kvv, co) in kv:
                            kr, ki = kvv[c]
                            val -= co[bidx] * (kr if part == 0 else ki)
                        rhsR[bidx].append(val)
        log('   rows: sector %s done (%d configs so far) %.0f s' % (key, ncfg, time.time() - t0))
    names_keep = []
    for nm, _ in theta:
        names_keep += [nm + '.re', nm + '.im']
    res = WL.solve_conditions(rowsR, rhsR, 2 * len(labels), names_keep)
    out.update({'configs': ncfg, 'equations (real)': len(rowsR), 'aux unknowns (real)': 2 * len(labels),
                'rank aux': res['rank_aux'], 'rank': res['rank'], 'consistent': dict(zip(LOGN, res['consistent'])),
                'poles zero': all(poles), 'seconds': round(time.time() - t0, 1),
                'theta names': [nm for nm, _ in theta], 'known names': [nm for nm, _, _ in known]})
    out['conditions'] = [{'lhs': {k: str(v) for k, v in cf.items()}, 'rhs': {LOGN[i]: str(rh[i]) for i in range(5) if rh[i]}}
                         for cf, rh in res['conditions']]
    return out
