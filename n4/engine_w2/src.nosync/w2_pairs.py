"""Lane W2, task A1 (translation-invariant part): the arity-two equations on two legs in frame Psi for the odd pairs
(xi_+, xi_-), (xi_+, xi'_+), (xi_-, xi'_-) and the mixed pairs (xi_+-, P_b).

Residual (eq at-eqs, corrected Wess-Zumino signs):  R2 = Ob2 - F1([x,y]) - (-1)^{|x|}({F1(x),S(y)} + {S(x),F1(y)})
- {F1^(0), S^(2)(x,y)}, with (units u, L = log 3/2)
   F1(xi)|_2 = (L - 79/12)(T1 + T2) o j + th^xi_V S^V_2(xi) o j + th^xi_perp S^perp_2(xi)      (pullback of the former
              arity-one solution: Ob^(1)_Psi(xi) = Ob^(1)(xi) o j, S^(1)_Psi(xi) = S^(1)(xi) o j, F1^(0) unchanged)
   F1(P_b)|_2 = sum_d th^P_d S(P_b)_d, d in {perp, lam, VPsi}  (TA2: Ob^(1)(P_b)|_2 = 0)
   {F1^(0), S^(2)} = 0 on two legs (no antifield in F1^(0)|_2 = 27/16 int(d*A_V, d*A_V), none paired in S^(2)_Psi).
The class of R2 vanishes iff R2 = Q psi for a local psi of degree -2.  psi runs over the GENERIC (non-covariant) basis of
all two-leg local functionals of degree -2, the right Weyl weight and statistics (complete by construction; a covariant
R2 is exact iff it is exact on the generic space).  The equations are imposed on configurations (sector, momentum,
polarisations); Ob2 from the engine (w2_run_eng1.py), every tree functional from the mode model through the matrix
calculus w2sym (gated against the GA mode model).  Each log component is a separate rational system; the auxiliary
unknowns psi are eliminated (mod-p row reduction, rational reconstruction): the remaining rows are the conditions."""
import os, json, time, itertools
from fractions import Fraction
import numpy as np
import hk2 as H
import w2fun as W
import w2sym as WS
import w2lin as WL
import w2_run_eng1 as R1
OUTW = os.path.join(H.OUTD, 'w2')
LOGN = ['1', 'log2', 'log3', 'log5', 'log7']
CPART = [Fraction(-79, 12), Fraction(-1), Fraction(1), Fraction(0), Fraction(0)]     # L - 79/12 on the log basis


def fr(s):
    return Fraction(s)


def v5_of(raw):
    return [(fr(a), fr(b)) for a, b in raw]


# ------------------------------------------------------------------------------------------------ generic psi
def psi_generic(mm, kind):
    out = []
    if kind == 'even5':        # degree -2, weight 5, even: (A,c*), (lam*,lam*), (cbar,A*), (cbar, d cbar)
        for M in range(10):
            out.append(('A%d.cs' % M, mm.quad('A', 'cs', lambda i, j, p1, p2, M=M: 1 if i == M else 0)))
        for a in range(16):
            for b in range(a, 16):
                out.append(('ls%d.ls%d' % (a, b), mm.quad('ls', 'ls', lambda i, j, p1, p2, a=a, b=b: 1 if (i, j) == (a, b) else 0)))
        for M in range(10):
            out.append(('cb.As%d' % M, mm.quad('cb', 'As', lambda i, j, p1, p2, M=M: 1 if j == M else 0)))
        for mu in range(4):
            out.append(('cb.d%dcb' % mu, mm.quad('cb', 'cb', lambda i, j, p1, p2, mu=mu: 1j * p2[mu])))
    elif kind == 'odd11/2':    # degree -2, weight 11/2, odd: (A*,lam*), (lam,c*), (d cbar, lam*)
        for M in range(10):
            for a in range(16):
                out.append(('As%d.ls%d' % (M, a), mm.quad('As', 'ls', lambda i, j, p1, p2, M=M, a=a: 1 if (i, j) == (M, a) else 0)))
        for a in range(16):
            out.append(('l%d.cs' % a, mm.quad('l', 'cs', lambda i, j, p1, p2, a=a: 1 if i == a else 0)))
        for a in range(16):
            for mu in range(4):
                out.append(('d%dcb.ls%d' % (mu, a), mm.quad('cb', 'ls', lambda i, j, p1, p2, a=a, mu=mu: 1j * p1[mu] if j == a else 0)))
    else:
        raise ValueError(kind)
    return out


# ------------------------------------------------------------------------------------------------ problem setup
def columns_oddodd(S, xi1, xi2, with_P=True):
    """returns (known: [(name, C, coefficient 5-vector)], theta: [(name, C)]) as matrices at the momentum of S"""
    mm = S.mm
    sx1, sx2 = W.S2xi(mm, xi1), W.S2xi(mm, xi2)
    C_s2 = S.from_ga(sx2)
    pieces1 = {'T12': W.T1j(mm, xi1) + W.T2(mm, xi1), 'V': W.SV(mm, xi1), 'perp': W.Sperp(mm, xi1)}
    pieces2 = {'T12': W.T1j(mm, xi2) + W.T2(mm, xi2), 'V': W.SV(mm, xi2), 'perp': W.Sperp(mm, xi2)}
    g1 = S.brmaps(sx1, 0)
    br1 = {k: WS.Sym.br(S.brmaps(F, 0), 0, C_s2) for k, F in pieces1.items()}       # {piece(xi1), S(xi2)}
    br2 = {k: WS.Sym.br(g1, 0, S.from_ga(F)) for k, F in pieces2.items()}          # {S(xi1), piece(xi2)}
    known = [('{T12j(x1),S(x2)}+{S(x1),T12j(x2)}', br1['T12'] + br2['T12'], CPART)]
    theta = [('th1_V', br1['V']), ('th1_perp', br1['perp']), ('th2_V', br2['V']), ('th2_perp', br2['perp'])]
    if with_P:
        G = W.gam(xi1, xi2)[:4]
        for d in ('perp', 'lam', 'VPsi'):
            theta.append(('thP_' + d, -S.from_ga(W.SP(mm, G, d))))
    return known, theta


def columns_oddP(S, xi, b):
    mm = S.mm
    sx = W.S2xi(mm, xi)
    gx = S.brmaps(sx, 0)
    theta = [('thP_' + d, WS.Sym.br(gx, 0, S.from_ga(W.SP(mm, b, d)))) for d in ('perp', 'lam', 'VPsi')]
    # {F1(xi), S(P_b)}: zero for translation-invariant F1(xi) (checked as a column)
    SPb = S.from_ga(W.SP(mm, b, 'all'))
    pieces = {'T12': W.T1j(mm, xi) + W.T2(mm, xi), 'V': W.SV(mm, xi), 'perp': W.Sperp(mm, xi)}
    chk = {k: float(np.abs(WS.Sym.br(S.brmaps(F, 0), 0, SPb)).max()) for k, F in pieces.items()}
    return [], theta, chk


def analyse(tag, kind, xi1, xi2=None, b=None, log=print, seed_hold=1, sectors=None):
    data = json.load(open(os.path.join(OUTW, tag + '.json')))
    moms = R1.MOMS
    t0 = time.time()
    cols_cache = {}
    psi_names = None
    rows_by_cfg = []
    poles = []
    checks = {}
    for mi, p in enumerate(moms):
        S = WS.Sym(p)
        if kind == 'oddodd':
            known, theta = columns_oddodd(S, xi1, xi2, with_P=(np.abs(W.gam(xi1, xi2)[:4]).max() > 0))
            pk = 'even5'
        else:
            known, theta, chk = columns_oddP(S, xi1, b)
            checks['{F1(xi),S(P_b)} max |.| (p=%s)' % p] = chk
            pk = 'odd11/2'
        psis = psi_generic(S.mm, pk)
        if psi_names is None:
            psi_names = [nm for nm, _ in psis]
        Qpsi = [S.Q(S.from_ga(F)) for _, F in psis]
        cols_cache[mi] = (known, theta, Qpsi)
        log('   %s: momentum %s columns built (%d theta, %d psi) %.0f s' % (tag, p, len(theta), len(psis), time.time() - t0))
    theta_names = [nm for nm, _ in cols_cache[0][1]]
    # rows
    for key, recs in data.items():
        t1, t2 = key.split('|')
        if sectors is not None and key not in sectors:
            continue
        for r in recs:
            mi = r['mi']
            known, theta, Qpsi = cols_cache[mi]
            u1 = np.array([complex(a, b_) for a, b_ in r['u1']]); u2 = np.array([complex(a, b_) for a, b_ in r['u2']])
            ob = v5_of(r['val']['0'])
            pl = v5_of(r['val']['1'])
            poles.append(all(x == (0, 0) for x in pl))
            kv = [(WS.cround(WS.Sym.value(C, t1, u1, t2, u2)), co) for _, C, co in known]
            tv = [WS.cround(WS.Sym.value(C, t1, u1, t2, u2)) for _, C in theta]
            qv = [WS.cround(WS.Sym.value(C, t1, u1, t2, u2)) for C in Qpsi]
            rows_by_cfg.append((key, ob, kv, tv, qv))
    # real system: unknowns y (complex, 2 each), theta (complex, 2 each); equations: real and imaginary parts
    K = len(psi_names); T = len(theta_names)
    names_keep = []
    for nm in theta_names:
        names_keep += [nm + '.re', nm + '.im']
    rows, rhs = [], [[] for _ in range(5)]
    for (key, ob, kv, tv, qv) in rows_by_cfg:
        # equation:  sum_theta theta T - sum_k y_k Qpsi_k = -(Ob2 + sum_j coef_j K_j)   (complex)
        for part in (0, 1):                      # 0: real, 1: imaginary
            row = []
            for (qr, qi) in qv:                  # -y_k Qpsi_k, y = yr + i yi
                if part == 0:
                    row += [-qr, qi]
                else:
                    row += [-qi, -qr]
            for (tr, ti) in tv:                  # theta T, theta = thr + i thi
                if part == 0:
                    row += [tr, -ti]
                else:
                    row += [ti, tr]
            rows.append(row)
            for bidx in range(5):
                val = -(ob[bidx][part])
                for (kr, ki), co in kv:
                    val -= co[bidx] * (kr if part == 0 else ki)
                rhs[bidx].append(val)
    res = WL.solve_conditions(rows, rhs, 2 * K, names_keep)
    out = {'tag': tag, 'configs': len(rows_by_cfg), 'equations (real)': len(rows), 'aux unknowns (real)': 2 * K,
           'theta unknowns (real)': len(names_keep), 'rank aux': res['rank_aux'], 'rank': res['rank'],
           'consistent per log component': dict(zip(LOGN, res['consistent'])), 'poles zero on every config': all(poles),
           'checks': checks, 'seconds': round(time.time() - t0, 1)}
    conds = []
    for coeffs, rh in res['conditions']:
        conds.append({'lhs': {k: str(v) for k, v in coeffs.items()}, 'rhs': {LOGN[i]: str(rh[i]) for i in range(5) if rh[i]}})
    out['conditions'] = conds
    return out


def pretty(cond):
    lhs = ' + '.join('%s %s' % (v, k) for k, v in cond['lhs'].items())
    rhs = ' + '.join('%s %s' % (v, k) for k, v in cond['rhs'].items()) or '0'
    return '%s = %s' % (lhs, rhs)
