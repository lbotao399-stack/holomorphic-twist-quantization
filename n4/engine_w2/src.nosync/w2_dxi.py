"""Lane W2, task A1: (Delta, xi) on two legs in frame Psi (position degree <= 1).
R2 = Ob2(Delta,xi) - F1([Delta,xi]) - {F1(Delta),S(xi)} - {S(Delta),F1(xi)}        (S^(2)(Delta,xi) = 0)
  [Delta, xi] = lambda xi with lambda from the tree identity S([Delta,xi]) = -{S(Delta),S(xi)} = -{S(xi),S(Delta)}
  (graded antisymmetry, |S(Delta)| = 1, |S(xi)| = 0: {S(Delta),S(xi)} = {S(xi),S(Delta)});
  F1(Delta) = 4 N o j + sum_d th^D_d S(Delta)_d, F1(xi) = (L - 79/12)(T1+T2) o j + th^xi_V S^V_2 + th^xi_perp S^perp_2.
psi: generic, odd, degree -2: x^0 (cbar, lam*) (weight 9/2), x^mu {(A*, lam*), (lam, c*), (d cbar, lam*)} (weight 11/2).
Engine: Ob2 = raw (x = Delta even), canonical alpha, beta^mu (sa_ob.density, spec Delta, other xi).
usage: python3 w2_dxi.py engine [nlam,na,ns] | analyse"""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS, w2dens as D, w2dfun as DF, w2lin as WL, w2eng as WE
import w2_xieta as XE, w2_run_eng1 as R1
SA, SO = H.SA, H.SO
OUTW = XE.OUTW
XI = R1.XI['P1']
FAM = [((), 'cb', 'ls', None), ('x', 'As', 'ls', None), ('x', 'l', 'cs', None), ('x', 'cb', 'ls', 1)]


def labels():
    out = []
    for (mono, s1, s2, der) in FAM:
        mus = [None] if mono == () else list(range(4))
        for mu in mus:
            if der is None:
                for i in range(D.DIM[s1]):
                    for j in range(D.DIM[s2]):
                        out.append((mu, s1, s2, i, j, None))
            else:
                for j in range(D.DIM[s2]):
                    for nu in range(4):
                        out.append((mu, s1, s2, 0, j, nu))
    return out


def rows_psi(qp, labs, t1, u1, t2, u2, p):
    a1 = D.SLOT_OF_LT.get(t1, t1); a2 = D.SLOT_OF_LT.get(t2, t2)
    p = np.asarray(p, dtype=complex); E = np.eye(4)
    qk1 = qp(p)
    def fams(k2):
        qk2 = qp(k2); f = {}
        for (mono, s1, s2, der) in FAM:
            if der is None:
                f[(s1, s2, None)] = XE._Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1.0, 1.0)
            else:
                for nu in range(4):      # derivative on leg 1 (cbar): factor i k1_nu on (s1 at k1), i k2_nu when swapped
                    f[(s1, s2, nu)] = XE._Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1j * p[nu], 1j * k2[nu])
        return f
    base = fams(-p)
    cache = {mu: [fams(-p - t * E[mu]) for t in D.TV] for mu in range(4)}
    out = np.zeros((len(labs), 5), dtype=complex)
    for n, (mu, s1, s2, i, j, nu) in enumerate(labs):
        key = (s1, s2, nu)
        if mu is None:
            out[n, 0] = base[key][i, j]
        else:
            w = [f[key][i, j] for f in cache[mu]]
            out[n, 0] = -1j * sum(c * v for c, v in zip(D.W1, w))
            out[n, 1 + mu] = -1j * w[0]
    return out


def ob_dxi(L):
    d = SO.density({'kind': 'Delta'}, L, other={'kind': 'xi', 'xi': XI}, what=('fin', ('pole', 1)))
    out = {}
    for w, wn in (('fin', '0'), (('pole', 1), '1')):
        out[wn] = d[w]['alpha'].get('(Y0,Y1)', SA.vzero())
        for mu in range(4):
            out[wn + 'b%d' % mu] = d[w]['beta'][mu].get('(Y0,Y1)', SA.vzero())
    return out


def analyse(log=print):
    t0 = time.time()
    data = json.load(open(os.path.join(OUTW, 'DX.json')))
    qp = D.qpoly()
    gS = D.gpoly(lambda mm: W.S2xi(mm, XI), 0)
    gT = D.gpoly(lambda mm: W.T1j(mm, XI) + W.T2(mm, XI), 0)
    gV = D.gpoly(lambda mm: W.SV(mm, XI), 0)
    gP = D.gpoly(lambda mm: W.Sperp(mm, XI), 0)
    SDel = DF.S_Delta()
    # [Delta, xi] = lam xi : fit -{S(xi),S(Delta)} onto S(xi)
    Xb = D.brd(gS, 0, SDel).scale(-1)
    Sx = DF.S_xi(XI)
    R = np.random.default_rng(5)
    def rpol(t):
        B = H.E.BASIS[t]
        while True:
            c = R.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
    num = den = 0j; resid = 0.0
    for (t1, t2) in R1.FER:
        for _ in range(3):
            u1, u2 = rpol(t1), rpol(t2); p = R1.MOMS[R.integers(0, 6)]
            a = np.array(D.canon_vec(Xb, t1, u1, t2, u2, p)[:5]); b = np.array(D.canon_vec(Sx, t1, u1, t2, u2, p)[:5])
            num += np.vdot(b, a); den += np.vdot(b, b)
    lam = num / den
    for (t1, t2) in R1.FER:
        u1, u2 = rpol(t1), rpol(t2); p = R1.MOMS[0]
        a = np.array(D.canon_vec(Xb, t1, u1, t2, u2, p)[:5]); b = np.array(D.canon_vec(Sx, t1, u1, t2, u2, p)[:5])
        resid = max(resid, float(np.abs(a - lam * b).max()))
    lam = complex(round(lam.real, 9), round(lam.imag, 9))
    log('   [Delta,xi] = %s xi (residual %.1e) %.0f s' % (lam, resid, time.time() - t0))
    T12 = DF.S_xi(XI, ('T1', 'T2')); SVx = DF.S_xi(XI, ('T1', 'T3')); SPx = DF.S_xi(XI, ('T2', 'T4'))
    known = [('T12 part', T12.scale(-lam) + D.brd(gT, 0, SDel).scale(-1), XE.CPART),
             ('N part', D.brd(gS, 0, XE.N_j()).scale(-4), XE.ONE)]
    theta = [('thx_V', SVx.scale(-lam) + D.brd(gV, 0, SDel).scale(-1)), ('thx_perp', SPx.scale(-lam) + D.brd(gP, 0, SDel).scale(-1))]
    for d in ('perp', 'lam', 'VPsi'):
        theta.append(('thD_' + d, D.brd(gS, 0, DF.sector(SDel, d)).scale(-1)))
    labs = labels()
    log('   columns %d theta, %d psi %.0f s' % (len(theta), len(labs), time.time() - t0))
    rows, rhs = [], [[] for _ in range(5)]
    ncfg = 0
    for key, recs in data.items():
        t1, t2 = key.split('|')
        for r in recs:
            u1 = np.array([complex(a, b) for a, b in r['u1']]); u2 = np.array([complex(a, b) for a, b in r['u2']])
            p = r['p']
            ob = [[(Fraction(a), Fraction(b)) for a, b in r['val'][k]] for k in ('0', '0b0', '0b1', '0b2', '0b3')]
            kv = [([WS.cround(z) for z in D.canon_vec(Fn, t1, u1, t2, u2, p)[:5]], co) for _, Fn, co in known]
            tv = [[WS.cround(z) for z in D.canon_vec(Fn, t1, u1, t2, u2, p)[:5]] for _, Fn in theta]
            qv = [[WS.cround(z) for z in row] for row in rows_psi(qp, labs, t1, u1, t2, u2, p)]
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
                    rows.append(row)
                    for bidx in range(5):
                        val = -(ob[c][bidx][part])
                        for (kvv, co) in kv:
                            kr, ki = kvv[c]
                            val -= co[bidx] * (kr if part == 0 else ki)
                        rhs[bidx].append(val)
    nk = []
    for nm, _ in theta:
        nk += [nm + '.re', nm + '.im']
    sol = WL.solve_conditions(rows, rhs, 2 * len(labs), nk)
    return {'[Delta,xi]/xi': str(lam), 'bracket fit residual': resid, 'configs': ncfg, 'aux unknowns (real)': 2 * len(labs),
            'rank aux': sol['rank_aux'], 'rank': sol['rank'], 'consistent': dict(zip(XE.LOGN, sol['consistent'])),
            'conditions': [{'lhs': {k: str(v) for k, v in cf.items()}, 'rhs': {XE.LOGN[i]: str(rh[i]) for i in range(5) if rh[i]}}
                           for cf, rh in sol['conditions']], 'seconds': round(time.time() - t0, 1)}


if __name__ == '__main__':
    if sys.argv[1] == 'engine':
        nl, na, ns = (int(x) for x in sys.argv[2].split(',')) if len(sys.argv) > 2 else (6, 4, 1)
        SMALL = ('c', 'cb', 'cbs')
        npol = {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if 'lam' in s[0] + s[1] else na)) for s in R1.FER}
        WE.run_configs('DX', R1.FER, R1.MOMS, npol, ob_dxi, 61)
        print('JOB DX done', flush=True)
    else:
        r = analyse()
        json.dump(r, open(os.path.join(OUTW, 'A1_DX.json'), 'w'), indent=1, default=str)
        print(json.dumps(r, indent=1, default=str))
