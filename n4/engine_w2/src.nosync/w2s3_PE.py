"""Lane W2 session 3, item (b): the pair (eta, P_b) on two legs in frame Psi, T = infinity (position degree <= 1, from eta).
Ordering x = eta (odd), y = P_b (even); Def def:w2-eqs:
   Ob2(eta, P) = (-1)^{|eta|} [c^P c^eta] = -raw     (raw: sa_ob.density(spec = eta, other = P), slots x = eta, y = P)
   tree identity S([x,y]) = -(-1)^{|x|} {S(x),S(y)}  =>  S([eta,P]) = +{S(eta),S(P)} = s(0,1) {S(P),S(eta)}   (fit onto S(xi_z))
   R2(eta, P) = Ob2(eta,P) - F1([eta,P]) + {F1(eta), S(P)} + {S(eta), F1(P)}
   F1(eta)|_2 = sum_mu x^mu (L - 79/12)(T1+T2)(rho_mu eta) o j - (3L - 3/2) s0 - 5/2 u0 + th^eta_V S^V(eta) + th^eta_perp S^perp(eta),
   F1(P)|_2 = sum_d th^P_d S(P)_d (d = perp, lam, VPsi),  F1(xi_z)|_2 = (L - 79/12)(T1+T2)(xi_z) o j + th^z_V S^V_2(xi_z) + th^z_perp S^perp_2(xi_z).
Brackets with a translation-invariant first argument acting on the position-dependent one (w2dens.brd: exact).
psi: odd generic degree -2 functionals of position degree <= 1 of the weight of the pair (= (Delta, xi) family, w2_dxi.FAM).
usage: python3 w2s3_PE.py engine [nlam,na,ns] | analyse"""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS, w2dens as D, w2dfun as DF, w2lin2 as WL2, w2eng as WE
import w2_xieta as XE, w2_run_eng1 as R1, w2_run_eng2 as R2_, w2_dxi as DXI, w2_KP as KP
SA, SO = H.SA, H.SO
OUTW = XE.OUTW
SS = [np.asarray(m) for m in H.S1.SS]
ETA = np.asarray(R2_.ETA['P1'])
BP = np.array([1, 0, 1, -1])


def ob_eP(L):
    d = SO.density({'kind': 'eta', 'eta': ETA}, L, other={'kind': 'P', 'b': BP}, what=('fin', ('pole', 1)))
    out = {}
    for w, wn in (('fin', '0'), (('pole', 1), '1')):
        out[wn] = SA.vscale(d[w]['alpha'].get('(Y0,Y1)', SA.vzero()), (-1, 0))
        for mu in range(4):
            out[wn + 'b%d' % mu] = SA.vscale(d[w]['beta'][mu].get('(Y0,Y1)', SA.vzero()), (-1, 0))
    return out


def eta_parts(eta):
    SV_e = D.PF(); SP_e = DF.s0(eta); T12_e = D.PF()
    for mu in range(4):
        x = SS[mu] @ eta
        SV_e = SV_e + DF.S_xi(x, ('T1', 'T3')).times_x(mu)
        SP_e = SP_e + DF.S_xi(x, ('T2', 'T4')).times_x(mu)
        T12_e = T12_e + DF.S_xi(x, ('T1', 'T2')).times_x(mu)
    return SV_e, SP_e, T12_e


def fit_xi(X, log=print):
    """xi_z with S_2(xi_z) = X (translation-invariant two-leg functional), least squares on canonical alpha"""
    basis = [DF.S_xi(np.eye(16)[a]) for a in range(16)]
    R = np.random.default_rng(9)
    rows, rhs = [], []
    for (t1, t2) in R1.FER + R1.BOS:
        for _ in range(2):
            u1, u2 = DXI_rpol(R, t1), DXI_rpol(R, t2); p = R1.MOMS[int(R.integers(0, 6))]
            rows.append([D.canon_vec(b, t1, u1, t2, u2, p)[0] for b in basis]); rhs.append(D.canon_vec(X, t1, u1, t2, u2, p)[0])
    A = np.array(rows); b = np.array(rhs)
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    return np.round(x.real, 9) + 1j * np.round(x.imag, 9), float(np.abs(A @ x - b).max()), float(np.abs(b).max())


def DXI_rpol(R, t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)


def analyse(tag='PE', log=print, neg=None):
    t0 = time.time()
    data = json.load(open(os.path.join(OUTW, tag + '.json')))
    qp = D.qpoly()
    SPb = DF.S_P(BP)
    gSP = D.gpoly(lambda mm: XE_mm(mm, SPb), 1)
    Seta = DF.S_eta(ETA)
    s01 = KP.sgn(0, 1)
    X = D.brd(gSP, 1, Seta).scale(s01)                       # {S(eta), S(P)} = s(0,1) {S(P), S(eta)}
    xz, res, sc = fit_xi(X)
    log('   [eta,P] = xi_z, fit residual %.1e (scale %.1f); xi_z = %s  (%.0f s)' % (res, sc, np.round(xz, 6).tolist(), time.time() - t0))
    chir = 'P' if np.allclose(H.S1.G5S @ xz, xz) else ('M' if np.allclose(H.S1.G5S @ xz, -xz) else 'mixed')
    gTz = D.gpoly(lambda mm: W.T1j(mm, xz) + W.T2(mm, xz), 0)
    SVe, SPe, T12e = eta_parts(ETA)
    T12z = DF.S_xi(xz, ('T1', 'T2')); SVz = DF.S_xi(xz, ('T1', 'T3')); SPz = DF.S_xi(xz, ('T2', 'T4'))
    # known columns: (coefficient vector over the log basis, functional)
    #  -F1([eta,P])|_T12 = -(L - 79/12) T12(xi_z);  +{F1(eta), S(P)} = s(0,1){S(P), F1(eta)} (T12, s0, u0 parts)
    known = [('T12', T12z.scale(-1) + D.brd(gSP, 1, T12e).scale(s01), XE.CPART),
             ('s0', D.brd(gSP, 1, DF.s0(ETA)).scale(s01), XE.CS0),
             ('u0', D.brd(gSP, 1, DF.u0(ETA)).scale(s01), XE.CU0)]
    theta = [('the_V', D.brd(gSP, 1, SVe).scale(s01)), ('the_perp', D.brd(gSP, 1, SPe).scale(s01)),
             ('thz_V', SVz.scale(-1)), ('thz_perp', SPz.scale(-1))]
    for d in ('perp', 'lam', 'VPsi'):
        Sd = DF.sector(SPb, d)
        gd = D.gpoly(lambda mm, Sd=Sd: XE_mm(mm, Sd), 1)
        theta.append(('thP_' + d, D.brd(gd, 1, Seta).scale(s01)))       # {S(eta), F1(P)} = s(0,1){F1(P), S(eta)}
    if neg == 'sign':
        known = [(nm, Fn.scale(-1) if nm != 'T12' else Fn, co) for nm, Fn, co in known]
    if neg == 'T12':
        known = [(nm, Fn.scale(-1) if nm == 'T12' else Fn, co) for nm, Fn, co in known]
    obsc = 0 if neg == 'noOb' else 1
    labs = DXI.labels()
    log('   columns: %d theta, %d psi (%.0f s)' % (len(theta), len(labs), time.time() - t0))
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
            qv = [[WS.cround(z) for z in row] for row in DXI.rows_psi(qp, labs, t1, u1, t2, u2, p)]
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
                        val = -(ob[c][bidx][part]) * obsc
                        for (kvv, co) in kv:
                            kr, ki = kvv[c]
                            val -= co[bidx] * (kr if part == 0 else ki)
                        rhs[bidx].append(val)
    nk = []
    for nm, _ in theta:
        nk += [nm + '.re', nm + '.im']
    sol = WL2.solve_sep(rows, rhs, 2 * len(labs), nk)
    poles = max((abs(Fraction(a)) + abs(Fraction(b)) for recs in data.values() for r in recs
                 for k in r['val'] if k.startswith('1') for a, b in r['val'][k]), default=0)
    return {'[eta,P] = xi_z': np.round(xz, 6).tolist(), 'xi_z chirality': chir, 'bracket fit residual': res, 'configs': ncfg,
            'aux unknowns (real)': 2 * len(labs), 'rank aux': sol['rank_aux'], 'rank': sol['rank'],
            'consistent (independent channels)': dict(zip(XE.LOGN, sol['consistent'])), 'inconsistent rows': dict(zip(XE.LOGN, sol['n_inconsistent_rows'])),
            'second prime agrees': sol.get('second prime agrees'), 'max |pole entry|': str(poles),
            'conditions': [{'lhs': {k: str(v) for k, v in cf.items()}, 'rhs': {XE.LOGN[i]: str(rh[i]) for i in range(5) if rh[i]}}
                           for cf, rh in sol['conditions']], 'seconds': round(time.time() - t0, 1)}


def XE_mm(mm, Fp):
    import w2_ee_mme as EM
    return EM.pf_to_mm(mm, Fp)


if __name__ == '__main__':
    if sys.argv[1] == 'engine':
        nl, na, ns = (int(x) for x in sys.argv[2].split(',')) if len(sys.argv) > 2 else (6, 4, 1)
        SMALL = ('c', 'cb', 'cbs')
        npol = {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if 'lam' in s[0] + s[1] else na)) for s in R1.FER}
        WE.run_configs('PE', R1.FER, R1.MOMS, npol, ob_eP, 71)
        print('JOB PE done', flush=True)
    else:
        neg = sys.argv[2] if len(sys.argv) > 2 else None
        r = analyse(neg=neg)
        json.dump(r, open(os.path.join(OUTW, 'A1_PE%s.json' % ('' if neg is None else '_NEG' + neg)), 'w'), indent=1, default=str)
        print(json.dumps(r, indent=1, default=str))
