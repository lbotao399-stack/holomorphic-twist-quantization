"""Lane W2, task A1: the (K_b, P_b') arity-two equation on two legs in frame Psi (T = infinity).
R2 = Ob2(K,P) - F1([K,P]) - ({F1(K),S(P)} + {S(K),F1(P)})          (even-even; S^(2)(K,P) = 0)
  [K_b, P_b'] identified at tree level: S([K,P]) = -{S(K),S(P)} = {S(P),S(K)} (exact fit onto S(Delta), S(M_ij));
  F1(K_b)|_2 = -4 (b,x) N o j + sum_d th^K_d S(K_b)_d   (A2),   F1(P)|_2 = sum_d th^P_d S(P)_d,
  F1(Delta)|_2 = 4 N o j + sum_d th^D_d S(Delta)_d,  F1(M)|_2 = sum_d th^M_d S(M)_d.
Brackets with a position-dependent first argument through graded antisymmetry, {F,G} = -(-1)^{|F|+|G|+(|F|+1)(|G|+1)} {G,F}
(gate: checked in the mode model).  psi as in w2_xieta (position degree one, generic, weight 5); canonical components
alpha, beta, gamma (gamma must vanish: second position part = translations, Ob2(P,P) = 0)."""
import os, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
import w2fun as W
import w2sym as WS
import w2dens as D
import w2dfun as DF
import w2lin as WL
import w2_xieta as XE
import w2_run_eng1 as R1
import w2_run_eng5 as R5
OUTW = os.path.join(H.OUTD, 'w2')
KEYS = ['0', '0b0', '0b1', '0b2', '0b3'] + ['0g%d%d' % (r, s) for r in range(4) for s in range(r, 4)]
ONE = XE.ONE


def antisym_gate():
    """mode model: {F,G} = -(-1)^{|F|+|G|+(|F|+1)(|G|+1)} {G,F} for (odd, odd), (odd, even), (even, even)"""
    import hk2_tasks as T1
    S = WS.Sym([1, 2, -1, 1]); mm = S.mm
    Fo = mm.quad('A', 'As', lambda i, j, p1, p2: 1 if (i, j) == (0, 1) else 0) + T1.F_N(mm, j=True)
    Go = mm.quad('A', 'As', lambda i, j, p1, p2: 1 if (i, j) == (1, 2) else 0)
    Fe = W.S2xi(mm, R1.XI['P1']); Ge = W.T3(mm, R1.XI['M1'])
    out = {}
    for nm, (A, pa, B, pb) in (('odd,odd', (Fo, 1, Go, 1)), ('odd,even', (Fo, 1, Fe, 0)), ('even,even', (Fe, 0, Ge, 0))):
        x = S.from_ga(mm.br(A, B, pa)); y = S.from_ga(mm.br(B, A, pb))
        s = -(-1) ** (pa + pb + (pa + 1) * (pb + 1))
        out[nm] = {'max |{F,G} - s {G,F}|': float(np.abs(x - s * y).max()), 'max |{F,G}|': float(np.abs(x).max()), 's': s}
    return out


def sgn(pa, pb):
    return -(-1) ** (pa + pb + (pa + 1) * (pb + 1))


def run(log=print, b=R5.BK, bp=R5.BP):
    t0 = time.time()
    data = json.load(open(os.path.join(OUTW, 'KP.json')))
    out = {'antisymmetry gate': antisym_gate()}
    qp = D.qpoly()
    gSP = D.gpoly(lambda mm: W.SP(mm, bp, 'all'), 1)
    gSPd = {d: D.gpoly(lambda mm, d=d: W.SP(mm, bp, d), 1) for d in ('perp', 'lam', 'VPsi')}
    SK = DF.S_K(b)
    log('   gpolys %.0f s' % (time.time() - t0))
    # tree bracket identification: S([K,P]) = -{S(K),S(P)} = -sgn(1,1) {S(P),S(K)}
    X = D.brd(gSP, 1, SK).scale(-sgn(1, 1))
    gens = {'Delta': DF.S_Delta()}
    for (i, j) in XE.OMB:
        gens['M%d%d' % (i, j)] = DF.S_M(XE.antis(4, i, j))
    R = np.random.default_rng(78)
    def rpol(t):
        B_ = H.E.BASIS[t]
        while True:
            c = R.integers(-2, 3, size=len(B_))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B_)).astype(complex)
    cfgs = [(t1, rpol(t1), t2, rpol(t2), R1.MOMS[R.integers(0, 6)]) for (t1, t2) in R1.BOS for _ in range(6)]
    coef, res, scale = XE.fit_bracket({'X': X, 'gens': gens}, cfgs)
    cD = coef['Delta']
    out['[K_b, P_bprime] fit'] = {'residual': res, 'scale': scale, 'c_D': str(cD), '(b,bprime)': int(np.dot(b, bp)),
                                  'M': {k: str(v) for k, v in coef.items() if k != 'Delta' and abs(v) > 1e-9}}
    log('   [K,P]: c_D %s, (b,b\') %s, residual %.1e' % (cD, np.dot(b, bp), res))
    SM = D.PF()
    for (i, j) in XE.OMB:
        c = coef['M%d%d' % (i, j)]
        if abs(c) > 1e-12:
            SM = SM + gens['M%d%d' % (i, j)].scale(c)
    # F1(K) and its brackets
    Nx = D.PF()
    for mu in range(4):
        Nx = Nx + XE.N_j().times_x(mu).scale(-4 * b[mu])
    known = [('-{F1(K),S(P)}', D.brd(gSP, 1, Nx).scale(sgn(1, 1)), ONE),       # -{F1K,S(P)} = -s {S(P),F1K}
             ('-F1([K,P]) N part', XE.N_j().scale(-4 * cD), ONE)]
    theta = []
    for d in ('perp', 'lam', 'VPsi'):
        theta.append(('thK_' + d, D.brd(gSP, 1, DF.sector(SK, d)).scale(sgn(1, 1))))
        theta.append(('thP_' + d, D.brd(gSPd[d], 1, SK).scale(sgn(1, 1))))         # -{S(K),F1(P)} = -s {F1(P),S(K)}
        theta.append(('thD_' + d, DF.sector(gens['Delta'], d).scale(-cD)))
        if SM.d:
            theta.append(('thM_' + d, DF.sector(SM, d).scale(-1)))
    labels = XE.psi_labels()
    log('   columns: %d theta, %d psi; %.0f s' % (len(theta), len(labels), time.time() - t0))
    rows, rhs = [], [[] for _ in range(5)]
    gmax = 0.0
    ncfg = 0
    for key, recs in data.items():
        t1, t2 = key.split('|')
        for r in recs:
            u1 = np.array([complex(a, bb) for a, bb in r['u1']]); u2 = np.array([complex(a, bb) for a, bb in r['u2']])
            p = r['p']
            ob = [[(Fraction(a), Fraction(bb)) for a, bb in r['val'][k]] for k in KEYS]
            gmax = max(gmax, max(abs(float(x[0])) + abs(float(x[1])) for k in KEYS[5:] for x in ob[KEYS.index(k)]))
            kv = [([WS.cround(z) for z in D.canon_vec(Fn, t1, u1, t2, u2, p)], co) for _, Fn, co in known]
            tv = [[WS.cround(z) for z in D.canon_vec(Fn, t1, u1, t2, u2, p)] for _, Fn in theta]
            qv = XE.psi_canon_rows(qp, labels, t1, u1, t2, u2, p)
            qv = [[WS.cround(z) for z in row] + [(Fraction(0), Fraction(0))] * 10 for row in qv]
            ncfg += 1
            for c in range(len(KEYS)):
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
        log('   rows %s (%d configs) %.0f s' % (key, ncfg, time.time() - t0))
    names_keep = []
    for nm, _ in theta:
        names_keep += [nm + '.re', nm + '.im']
    sol = WL.solve_conditions(rows, rhs, 2 * len(labels), names_keep)
    out.update({'configs': ncfg, 'max |gamma part of Ob2|': gmax, 'rank aux': sol['rank_aux'], 'rank': sol['rank'],
                'aux unknowns (real)': 2 * len(labels), 'consistent': dict(zip(XE.LOGN, sol['consistent'])),
                'seconds': round(time.time() - t0, 1)})
    out['conditions'] = [{'lhs': {k: str(v) for k, v in cf.items()}, 'rhs': {XE.LOGN[i]: str(rh[i]) for i in range(5) if rh[i]}}
                         for cf, rh in sol['conditions']]
    return out


if __name__ == '__main__':
    H.activate('new')
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'A1_KP.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
