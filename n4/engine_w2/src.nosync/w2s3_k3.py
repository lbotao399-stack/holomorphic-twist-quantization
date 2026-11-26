"""Lane W2 session 3, item (a): the Konishi class at weight 3 in the rebuild engine (frame Psi), complete two-letter data and
BRST reduction.

Operator Omega'_T = Lambda_0(xi') O_T (weight 5/2), O_T = sum T_IJ (A_I, A_J);  generator xi_0 (even ghost t); arity zero (ghost c).
One-loop component on Omega'_T, two-letter outputs (R8: a one-loop graph meets O in at most two letters):
   L_1 Omega' = L_1^(0) Omega' + t L_1^(1)(xi_0) Omega',
   L_1^(0) Omega'      = sum_pairs Upsilon_0(X_a, X_b)          (special-edge cycles with vertices of I only; c-sector outputs)
                         - {F_1^(0), Omega'}                    (= 0 on two letters: F_1^(0)|_2 has no antifield)
   L_1^(1)(xi_0) Omega' = sum_pairs Upsilon_xi0(X_a, X_b) - {F_1^(1)(xi_0), Omega'},
   F_1^(1)(xi)|_2 = (L - 79/12)(T1 + T2) o j + th_V S^V_2(xi) o j + th_perp S^perp_2(xi).
Tree differential on operators: L_0 = Q + t Lambda_0(xi_0), Q = {S_free^Psi, -}, Lambda_0(xi_0) = {S_2(xi_0), -} (manuscript bracket,
symbols fitted exactly on the mode model, w2dens.qpoly / gpoly).
Full evaluation of an engine output on two legs: f(l1, l2) = ups([l1, l2]) + (-1)^{|l1||l2|} ups([l2, l1]) (both chain orders).
Class equation (two letters, exact, every log channel separately):
   L_1 Omega'|_2 = L_0 Y|_2 + beta t B_V + sum_k eps_k t (piece_k of Lambda_0(xi_0) Omega'|_2)
   Y = sum y_{M alpha} (A_M, lam_alpha) + sum z_alpha (c, lam^*_alpha)   (all weight-5/2, ghost-number-0 two-letter operators),
   pieces of the classical image (letter-counting coboundaries [L_0, e], e = sum kappa_Phi N_Phi, and the D_0 grading):
      (lam, lam), (A_perp, d A_V), (A_perp, d A_perp).
B_V = sum_{mu in V} (Gamma(xi_0, lam)_mu, Gamma(xi', lam)_mu) (W1's structure, = Lambda_0(xi_0) X_V|_2, X_V = sum_mu (A_mu, Gamma(xi',lam)_mu)).
Q X_V|_2 = sum_mu (d_mu c, Gamma(xi', lam)_mu) = s_c X_V|_2."""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO, hk2_konishi as HK
import w2dens as D, w2fun as W, w2lin2 as WL2, w2lin as WL
C, K, F, T = HO.C, HO.K, HO.F, HO.T
S1m = HO.S1
SB = [np.asarray(m) for m in S1m.SB]
OUTW = os.path.join(H.OUTD, 'w2')
LOGN = ['1', 'log2', 'log3', 'log5', 'log7']
PAR_LT = {'AV': 0, 'AW': 0, 'lamP': 1, 'lamM': 1, 'c': 1, 'AsV': 1, 'AsW': 1, 'cb': 1, 'cbs': 0, 'lamsP': 0, 'lamsM': 0, 'cs': 0}


def slotvec(t, u):
    """letter-type polarisation (operator engine: AW 6, AV 4, lam 16, scalars 1) -> PF slot vector"""
    u = np.asarray(u, dtype=complex)
    if t in ('AW', 'AsW'):
        return np.concatenate([np.zeros(4, complex), u])
    if t in ('AV', 'AsV'):
        return np.concatenate([u, np.zeros(6, complex)])
    return u


def pf_eval(Fp, t1, u1, k1, t2, u2, k2):
    """full evaluation of an (unintegrated) two-letter operator in PF form at independent leg momenta"""
    U1, U2 = slotvec(t1, u1), slotvec(t2, u2)
    k1 = np.asarray(k1, dtype=complex); k2 = np.asarray(k2, dtype=complex)
    return sum((D.term_value(tm, t1, U1, k1, t2, U2, k2) for tm in Fp.d.get((), [])), 0j)


def vec5(v):
    """engine 5-vector of Gaussian rationals -> list of 5 complex Fractions (re, im)"""
    return [(Fraction(a), Fraction(b)) for (a, b) in v]


def add5(a, b, s=1):
    return [(x[0] + s * y[0], x[1] + s * y[1]) for x, y in zip(a, b)]


def zero5():
    return [(Fraction(0), Fraction(0))] * 5


def cfrac(z):
    re, im = WS_cround(z)
    return (re, im)


def WS_cround(z, den=1 << 16):
    z = complex(z)
    re = Fraction(z.real).limit_denominator(den); im = Fraction(z.imag).limit_denominator(den)
    assert abs(float(re) - z.real) < 1e-8 and abs(float(im) - z.imag) < 1e-8, z
    return re, im


class Setup:
    def __init__(self, xi0, xip, theta=None):
        HO.setup()
        self.xi0 = np.asarray(xi0, dtype=complex); self.xip = np.asarray(xip, dtype=complex)
        t0 = time.time()
        self.qp = D.qpoly()
        self.gx = D.gpoly(lambda mm: W.S2xi(mm, self.xi0), 0)
        self.gT12 = D.gpoly(lambda mm: W.T1j(mm, self.xi0) + W.T2(mm, self.xi0), 0)
        self.gSV = D.gpoly(lambda mm: W.SV(mm, self.xi0), 0)
        self.gSp = D.gpoly(lambda mm: W.Sperp(mm, self.xi0), 0)
        self.tsym = time.time() - t0

    def omega(self, Tm):
        M = np.zeros((10, 16), dtype=complex)
        for I in range(6):
            for J in range(6):
                if Tm[I, J] != 0:
                    M[4 + I] += 2 * Tm[I, J] * (SB[4 + J] @ self.xip)
        Fp = D.PF(); Fp.add((), 'A', 'l', D.const_blk(M))
        words = []
        for I in range(6):
            for J in range(6):
                if Tm[I, J] == 0:
                    continue
                words.append((Tm[I, J], HK.e6(I), HK.rho_xi(HK.e6(J), self.xip)))
                words.append((Tm[I, J], HK.e6(J), HK.rho_xi(HK.e6(I), self.xip)))
        return Fp, words

    def BV(self):
        M = np.zeros((16, 16), dtype=complex)
        for mu in range(4):
            M += np.outer(self.xi0 @ SB[mu], self.xip @ SB[mu])
        Fp = D.PF(); Fp.add((), 'l', 'l', D.const_blk(M))
        return Fp

    def XV(self):
        M = np.zeros((10, 16), dtype=complex)
        for mu in range(4):
            M[mu] = self.xip @ SB[mu]
        Fp = D.PF(); Fp.add((), 'A', 'l', D.const_blk(M))
        return Fp


def engine_full(words, gk, legs, arity0=False):
    """full evaluation of the two-body output on the leg pair: both chain orders"""
    (t1, u1, k1), (t2, u2, k2) = legs
    sg = (-1) ** (PAR_LT[t1] * PAR_LT[t2])
    acc = C.vzero()
    for order, s in (([legs[0], legs[1]], 1), ([legs[1], legs[0]], sg)):
        for coef, wa, zb in words:
            Xa, Xb = ('AW', wa, None), ('lamP', zb, None)
            v = K.arity0(Xa, Xb, order)['fin'] if arity0 else K.ups(gk, Xa, Xb, order)['fin']
            acc = C.vadd(acc, C.vscale(v, C.g(coef * s)))
    return acc


# ------------------------------------------------------------------------------------------------ configurations
T_SECT = [('lamM', 'lamM'), ('lamP', 'lamP'), ('lamP', 'lamM'), ('AW', 'AV'), ('AW', 'AW'), ('AV', 'AV'),
          ('c', 'AsW'), ('c', 'AsV'), ('AW', 'cbs'), ('AV', 'cbs'), ('c', 'cb')]
C_SECT = [('c', 'lamM'), ('c', 'lamP')]
DIMLT = {'AW': 6, 'AV': 4, 'AsW': 6, 'AsV': 4, 'c': 1, 'cb': 1, 'cbs': 1, 'lamP': 16, 'lamM': 16}


def rpol(R, t):
    if t in ('lamP', 'lamM'):
        return np.asarray(C.Rng(int(R.integers(1, 10 ** 6))).vec(t), dtype=complex)
    while True:
        x = (R.integers(-2, 3, DIMLT[t]) + 1j * R.integers(-2, 3, DIMLT[t])).astype(complex)
        if x.any():
            return x


def rmom(R):
    while True:
        q = R.integers(-2, 3, 4)
        if q.any():
            return q


def run(Tname, Tm, S, nconf=None, seed=5, theta_syms=True, log=print):
    t0 = time.time()
    R = np.random.default_rng(seed)
    OmF, words = S.omega(Tm)
    # tree pieces
    D3 = D.brd(S.gx, 0, OmF)                   # Lambda_0(xi_0) Omega'
    QOm = D.Qd(OmF, S.qp)                      # Q Omega' (two letters: expected 0)
    def piece(sel):
        out = D.PF()
        for (s1, s2, blk) in D3.d.get((), []):
            if sel(s1, s2):
                out.add((), s1, s2, blk)
        return out
    # split by output sectors at evaluation time instead (pieces are sector restrictions of D3)
    one_T12 = D.brd(S.gT12, 0, OmF)
    one_SV = D.brd(S.gSV, 0, OmF)
    one_Sp = D.brd(S.gSp, 0, OmF)
    BVF, XVF = S.BV(), S.XV()
    QXV = D.Qd(XVF, S.qp); LXV = D.brd(S.gx, 0, XVF)
    # Y basis
    Ylab, QY, LY = [], [], []
    for Mi in range(10):
        for a in range(16):
            M = np.zeros((10, 16), complex); M[Mi, a] = 1
            Yf = D.PF(); Yf.add((), 'A', 'l', D.const_blk(M))
            Ylab.append(('A%d' % Mi, 'l%d' % a)); QY.append(D.Qd(Yf, S.qp)); LY.append(D.brd(S.gx, 0, Yf))
    for a in range(16):
        M = np.zeros((1, 16), complex); M[0, a] = 1
        Yf = D.PF(); Yf.add((), 'c', 'ls', D.const_blk(M))
        Ylab.append(('c', 'ls%d' % a)); QY.append(D.Qd(Yf, S.qp)); LY.append(D.brd(S.gx, 0, Yf))
    QY1 = []
    for Mi in range(10):
        M = np.zeros((1, 10), complex); M[0, Mi] = 1
        Yf = D.PF(); Yf.add((), 'cb', 'A', D.const_blk(M))
        Ylab.append(('t cb', 'A%d' % Mi)); QY1.append(D.Qd(Yf, S.qp))
    ny = len(Ylab)
    log('  %s: tree images built (%.0f s), %d Y unknowns' % (Tname, time.time() - t0, ny))
    nconf = nconf or {}
    rows, rhs = [], []            # rows: list of lists (Fractions) over unknowns [y (2*ny real?)] -> complex handled by splitting
    # unknowns are complex: y = yr + i yi; we solve over Q(i) by splitting each complex equation into re/im with unknowns (yr, yi)
    names_keep = ['beta_r', 'beta_i', 'e_ll_r', 'e_ll_i', 'e_pV_r', 'e_pV_i', 'e_pp_r', 'e_pp_i']
    th = ['thV', 'thP']
    records = []
    for sect_list, kind in ((T_SECT, 't'), (C_SECT, 'c')):
        for (t1, t2) in sect_list:
            n = nconf.get((t1, t2), 8 if ('lam' in t1 or 'lam' in t2) else 6)
            for k in range(n):
                u1, u2 = rpol(R, t1), rpol(R, t2)
                k1, k2 = rmom(R), rmom(R)
                legs = [(t1, u1, k1), (t2, u2, k2)]
                if kind == 't':
                    two = engine_full(words, ('xi', S.xi0), legs)
                    lhs_tree = {'T12': pf_eval(one_T12, t1, u1, k1, t2, u2, k2), 'SV': pf_eval(one_SV, t1, u1, k1, t2, u2, k2),
                                'Sp': pf_eval(one_Sp, t1, u1, k1, t2, u2, k2)}
                    img = [pf_eval(L_, t1, u1, k1, t2, u2, k2) for L_ in LY] + [pf_eval(Q_, t1, u1, k1, t2, u2, k2) for Q_ in QY1]
                    d3 = pf_eval(D3, t1, u1, k1, t2, u2, k2)
                    bv = pf_eval(BVF, t1, u1, k1, t2, u2, k2)
                    lxv = pf_eval(LXV, t1, u1, k1, t2, u2, k2)
                    qxv = 0j
                else:
                    two = engine_full(words, None, legs, arity0=True)
                    lhs_tree = {'T12': 0j, 'SV': 0j, 'Sp': 0j}
                    img = [pf_eval(Q_, t1, u1, k1, t2, u2, k2) for Q_ in QY] + [0j] * len(QY1)
                    d3 = pf_eval(QOm, t1, u1, k1, t2, u2, k2)          # Q Omega' (must be 0)
                    bv = 0j
                    lxv = 0j
                    qxv = pf_eval(QXV, t1, u1, k1, t2, u2, k2)
                records.append({'kind': kind, 'sect': (t1, t2), 'legs': [[str(complex(z)) for z in np.ravel(u1)], [int(x) for x in k1],
                                [str(complex(z)) for z in np.ravel(u2)], [int(x) for x in k2]],
                                'two': [list(map(str, z)) for z in two], 'tree': lhs_tree,
                                'img': img, 'd3': d3, 'bv': bv, 'lxv': lxv, 'qxv': qxv})
            log('  %s %s sector %s,%s: %d configs (%.0f s)' % (Tname, kind, t1, t2, n, time.time() - t0))
    return records, Ylab


def solve(records, Ylab, log=print):
    """exact solve per log channel; theta symbols handled by linearity: the one-body tree terms enter the rhs as
    -[(L - 79/12) T12 + th_V SV + th_P Sp]; the rhs components: channel vectors for the numbers, and separate rhs for th_V, th_P"""
    ny = len(Ylab)
    # unknown columns (complex -> two real columns each): y (ny), beta, eps_ll, eps_pV, eps_pp
    def sect_piece(rec):
        t1, t2 = rec['sect']
        if rec['kind'] != 't':
            return (0j, 0j, 0j)
        d3 = rec['d3']
        if t1.startswith('lam') and t2.startswith('lam'):
            return (d3, 0j, 0j)
        if (t1, t2) == ('AW', 'AV'):
            return (0j, d3, 0j)
        if (t1, t2) == ('AW', 'AW'):
            return (0j, 0j, d3)
        return (0j, 0j, 0j)
    rows, rhs = [], {nm: [] for nm in LOGN + ['thV', 'thP']}
    for rec in records:
        coeffs = list(rec['img']) + [rec['bv']] + list(sect_piece(rec))
        two = [(Fraction(a), Fraction(b)) for a, b in [tuple(map(Fraction, z)) for z in rec['two']]]
        # one-body: -{F_1^(1)(xi_0), Omega'}: -(L - 79/12) T12 - thV SV - thP Sp ; L = log3 - log2
        t12 = complex(rec['tree']['T12']); sv = complex(rec['tree']['SV']); spp = complex(rec['tree']['Sp'])
        ch = {nm: complex(float(two[i][0]), float(two[i][1])) for i, nm in enumerate(LOGN)}
        ch['1'] += (79 / 12) * t12
        ch['log3'] += -t12
        ch['log2'] += t12
        ch['thV'] = -sv
        ch['thP'] = -spp
        # complex equation sum_j coeff_j x_j = rhs  ->  real: sum (cr xr - ci xi) = rr ; imag: sum (ci xr + cr xi) = ri
        cr = [WS_cround(c) for c in coeffs]
        rowr, rowi = [], []
        for (a, b) in cr:
            rowr += [a, -b]; rowi += [b, a]
        rows.append(rowr); rows.append(rowi)
        for nm in rhs:
            re, im = WS_cround(ch[nm])
            rhs[nm].append(re); rhs[nm].append(im)
    ncol = 2 * (ny + 4)
    keep = ['beta_r', 'beta_i', 'ell_r', 'ell_i', 'epV_r', 'epV_i', 'epp_r', 'epp_i']
    rl = [rhs[nm] for nm in LOGN + ['thV', 'thP']]
    res = WL2.solve_sep(rows, rl, 2 * ny, keep)
    return res, rows, rl


def conditions_readable(res, names=LOGN + ['thV', 'thP']):
    out = []
    for coeffs, rh in res['conditions']:
        out.append({'unknowns': {k: str(v) for k, v in coeffs.items()}, 'rhs': {names[k]: (str(v) if v is not None else 'inconsistent')
                                                                                for k, v in enumerate(rh)}})
    return out


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'generic'
    if which == 'generic':
        xi0 = T.XI_P; xip = H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1))
    elif which == 'w1pair':
        import sympy as _sp
        d = json.load(open(os.path.join(OUTW, 'S3_rank1_pair.json')))
        xi0 = 2 * np.array([complex(_sp.sympify(z)) for z in d['xi0']]); xip = 2 * np.array([complex(_sp.sympify(z)) for z in d['xip']])   # x2: Gaussian-integer vertices
    else:
        raise SystemExit('unknown choice')
    S = Setup(xi0, xip)
    out = {'choice': which, 'Gamma(xi0,xip)': str(np.round([np.asarray(xi0) @ SB[M] @ np.asarray(xip) for M in range(10)], 6).tolist())}
    for tn, Tm in (('K', np.eye(6, dtype=complex)), ('20prime', np.diag([1, -1, 0, 0, 0, 0]).astype(complex))):
        NC = {('lamM', 'lamM'): 40, ('lamP', 'lamP'): 40, ('lamP', 'lamM'): 40, ('AW', 'AV'): 45, ('AW', 'AW'): 30, ('AV', 'AV'): 30,
              ('c', 'AsW'): 15, ('c', 'AsV'): 15, ('AW', 'cbs'): 10, ('AV', 'cbs'): 10, ('c', 'cb'): 12, ('c', 'lamM'): 45, ('c', 'lamP'): 30}
        if len(sys.argv) > 2:
            NC = {k: max(1, int(v * float(sys.argv[2]))) for k, v in NC.items()}
        recs, Ylab = run(tn, Tm, S, nconf=NC)
        json.dump({'records': recs, 'Ylab': Ylab}, open(os.path.join(OUTW, 'S3_k3_%s_%s_records.json' % (which, tn)), 'w'), default=str)
        res, rows, rl = solve(recs, Ylab)
        out[tn] = {'consistent per channel': dict(zip(LOGN + ['thV', 'thP'], res['consistent'])), 'rank': res['rank'],
                   'rank_aux': res['rank_aux'], 'rows': res['rows'], 'cols': res['cols'],
                   'second prime agrees': res.get('second prime agrees'), 'conditions': conditions_readable(res),
                   'max |Q Omega\'| on c-sector configs': max(abs(r['d3']) for r in recs if r['kind'] == 'c'),
                   'c-sector two-body zero': all(all(Fraction(a) == 0 and Fraction(b) == 0 for a, b in [tuple(z) for z in r['two']])
                                                 for r in recs if r['kind'] == 'c')}
        print(tn, json.dumps(out[tn], indent=1, default=str), flush=True)
    json.dump(out, open(os.path.join(OUTW, 'S3_k3_%s.json' % which), 'w'), indent=1, default=str)
