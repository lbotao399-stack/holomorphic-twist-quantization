"""Lane W2 session 2, item (a): the (K_b, P_b') arity-two equation on two legs in frame Psi (T = infinity), corrected.

R2 = Ob2(K,P) - F1([K,P]) - ({F1(K), S(P)} + {S(K), F1(P)})        (K, P even; S^(2)(K,P) = 0; {F1^(0), S^(2)} = 0)
Session-1 script w2_KP.py brought {F1(K),S(P)} and {S(K),F1(P)} to the translation-invariant first argument with
.scale(sgn(1,1)) = {F,G} itself, although its own comment (and the equation) needs -{F,G} = -sgn(1,1){G,F}:  the two
tree brackets entered with the wrong sign.  Graded antisymmetry of the manuscript bracket (mode-model gate, all parities):
    {F,G} = s(|F|,|G|) {G,F},   s(p,q) = -(-1)^{p+q+(p+1)(q+1)},   s(1,1) = -1   (F1(K), S(P), F1(P), S(K) all odd).
Hence  -{F1(K),S(P)} = +{S(P),F1(K)},  -{S(K),F1(P)} = +{F1(P),S(K)}  (brd(gSP, 1, .) and brd(gF1P, 1, S(K)) with +1).
Bracket identification (unchanged, consistent with R2): S([K,P]) = -{S(K),S(P)} = +{S(P),S(K)}.
Unknowns: generic psi of position degree <= 1 (w2_xieta.psi_labels), theta^K_d, theta^P_d, theta^Delta_d, theta^M_d
(d = perp, lam, VPsi), and the coefficients z_j of the closed directions G_j of F1(K_b) (w2_GK.py, complex).
Every log component (1, log2, log3, log5, log7) is solved INDEPENDENTLY (w2lin2.solve_sep), two primes.
Negative controls: the session-1 signs (NEG1); the N o j part of -{F1(K),S(P)} dropped (NEG2)."""
import os, json, time, sys
from fractions import Fraction
import numpy as np
import hk2 as H
import w2fun as W
import w2sym as WS
import w2dens as D
import w2dfun as DF
import w2lin2 as WL2
import w2_xieta as XE
import w2_KP as KP
import w2_run_eng1 as R1
import w2_run_eng5 as R5
import w2_GK as GK
OUTW = os.path.join(H.OUTD, 'w2')
KEYS = KP.KEYS
ONE = XE.ONE
sgn = KP.sgn


def tree_columns(b=R5.BK, bp=R5.BP, log=print, with_G=True):
    t0 = time.time()
    qp = D.qpoly()
    gSP = D.gpoly(lambda mm: W.SP(mm, bp, 'all'), 1)
    gSPd = {d: D.gpoly(lambda mm, d=d: W.SP(mm, bp, d), 1) for d in ('perp', 'lam', 'VPsi')}
    SK = DF.S_K(b)
    log('   gpolys %.0f s' % (time.time() - t0))
    X = D.brd(gSP, 1, SK).scale(-sgn(1, 1))                  # S([K,P]) = +{S(P),S(K)}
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
    SM = D.PF()
    for (i, j) in XE.OMB:
        c = coef['M%d%d' % (i, j)]
        if abs(c) > 1e-12:
            SM = SM + gens['M%d%d' % (i, j)].scale(c)
    Nx = D.PF()
    for mu in range(4):
        Nx = Nx + XE.N_j().times_x(mu).scale(-4 * b[mu])
    cols = {'qp': qp, 'cD': cD, 'fit': {'residual': res, 'scale': scale, 'c_D': str(cD), '(b,bprime)': int(np.dot(b, bp)),
                                         'M': {k: str(v) for k, v in coef.items() if k != 'Delta' and abs(v) > 1e-9}}}
    # corrected signs: -{F,S(P)} = -s{S(P),F} = +{S(P),F}  (s(1,1) = -1)
    cols['known'] = [('-{F1(K)_N,S(P)}', D.brd(gSP, 1, Nx).scale(-sgn(1, 1)), ONE),
                     ('-F1([K,P])_N', XE.N_j().scale(-4 * cD), ONE)]
    cols['known_neg1'] = [('-{F1(K)_N,S(P)} (session-1 sign)', D.brd(gSP, 1, Nx).scale(sgn(1, 1)), ONE),
                          ('-F1([K,P])_N', XE.N_j().scale(-4 * cD), ONE)]
    cols['known_neg2'] = [('-F1([K,P])_N', XE.N_j().scale(-4 * cD), ONE)]
    th, th1 = [], []
    for d in ('perp', 'lam', 'VPsi'):
        th.append(('thK_' + d, D.brd(gSP, 1, DF.sector(SK, d)).scale(-sgn(1, 1))))
        th.append(('thP_' + d, D.brd(gSPd[d], 1, SK).scale(-sgn(1, 1))))
        th.append(('thD_' + d, DF.sector(gens['Delta'], d).scale(-cD)))
        th.append(('thM_' + d, DF.sector(SM, d).scale(-1)))
        th1.append(('thK_' + d, D.brd(gSP, 1, DF.sector(SK, d)).scale(sgn(1, 1))))
        th1.append(('thP_' + d, D.brd(gSPd[d], 1, SK).scale(sgn(1, 1))))
        th1.append(('thD_' + d, DF.sector(gens['Delta'], d).scale(-cD)))
        th1.append(('thM_' + d, DF.sector(SM, d).scale(-1)))
    cols['theta'] = th; cols['theta_neg1'] = th1
    if with_G:
        G = GK.closed_functionals(b)
        Gc = []
        for j in range(0, len(G), 2):                         # kernel vectors come in pairs (G, iG): one complex unknown each
            Gc.append(('z%d' % (j // 2), D.brd(gSP, 1, G[j]).scale(-sgn(1, 1))))
        cols['G'] = Gc
    else:
        cols['G'] = []
    log('   tree columns %.0f s' % (time.time() - t0))
    return cols


def assemble(cols, data, which='ok', extra_cfgs=()):
    known = cols['known'] if which == 'ok' else cols['known_' + which]
    theta = cols['theta'] if which in ('ok', 'neg2') else cols['theta_' + which]
    theta = theta + cols['G']
    labels = XE.psi_labels()
    rows, rhs = [], [[] for _ in range(5)]
    ncfg = 0
    recs_all = []
    for key, recs in data.items():
        t1, t2 = key.split('|')
        for r in recs:
            u1 = np.array([complex(a, bb) for a, bb in r['u1']]); u2 = np.array([complex(a, bb) for a, bb in r['u2']])
            ob = [[(Fraction(a), Fraction(bb)) for a, bb in r['val'][k]] for k in KEYS]
            recs_all.append((t1, u1, t2, u2, r['p'], ob))
    for (t1, u1, t2, u2, p) in extra_cfgs:
        recs_all.append((t1, u1, t2, u2, p, [[(Fraction(0), Fraction(0))] * 5 for _ in KEYS]))
    for (t1, u1, t2, u2, p, ob) in recs_all:
        kv = [([WS.cround(z) for z in D.canon_vec(Fn, t1, u1, t2, u2, p)], co) for _, Fn, co in known]
        tv = [[WS.cround(z) for z in D.canon_vec(Fn, t1, u1, t2, u2, p)] for _, Fn in theta]
        qv = XE.psi_canon_rows(cols['qp'], labels, t1, u1, t2, u2, p)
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
    names_keep = []
    for nm, _ in theta:
        names_keep += [nm + '.re', nm + '.im']
    return rows, rhs, 2 * len(labels), names_keep, ncfg


def pretty(sol, names_keep):
    out = []
    for cf, rh in sol['conditions']:
        lhs = ' + '.join('%s %s' % (v, k) for k, v in cf.items())
        rr = {XE.LOGN[i]: str(rh[i]) for i in range(5) if rh[i] is not None and rh[i] != 0}
        out.append('%s = %s' % (lhs, rr if rr else 0))
    return out


def run(log=print, b=R5.BK, bp=R5.BP, with_G=True, n_extra=0, tag='KP'):
    t0 = time.time()
    data = json.load(open(os.path.join(OUTW, tag + '.json')))
    gmax = 0.0
    for key, recs in data.items():
        for r in recs:
            for k in KEYS:
                for x in r['val'][k]:
                    gmax = max(gmax, abs(float(Fraction(x[0]))) + abs(float(Fraction(x[1]))))
    out = {'antisymmetry gate': KP.antisym_gate(), 'max |Ob2(K,P)| over all engine configurations and channels': gmax}
    cols = tree_columns(b, bp, log, with_G)
    out['[K_b, P_bprime] fit'] = cols['fit']
    extra = []
    if n_extra:
        Rr = np.random.default_rng(991)
        def rpol(t):
            B_ = H.E.BASIS[t]
            while True:
                c = Rr.integers(-2, 3, size=len(B_))
                if c.any():
                    return sum(ci * np.asarray(v) for ci, v in zip(c, B_)).astype(complex)
        moms = [[1, 1, -2, 1], [2, 0, 1, 1], [0, -1, 1, 2], [1, 2, 0, -1], [-1, 2, 1, 1], [2, 1, -1, 0]]
        for (t1, t2) in R1.BOS:
            for k in range(n_extra):
                extra.append((t1, rpol(t1), t2, rpol(t2), moms[k % len(moms)]))
    for which in ('ok', 'neg1', 'neg2'):
        rows, rhs, ne, nk, ncfg = assemble(cols, data, which, extra if which == 'ok' else ())
        sol = WL2.solve_sep(rows, rhs, ne, nk)
        out[which] = {'configs': ncfg, 'equations (real)': len(rows), 'aux unknowns (real)': ne, 'kept unknowns (real)': len(nk),
                      'rank aux': sol['rank_aux'], 'rank': sol['rank'],
                      'consistent per channel (independent)': dict(zip(XE.LOGN, sol['consistent'])),
                      'inconsistent rows per channel': dict(zip(XE.LOGN, sol['n_inconsistent_rows'])),
                      'second prime agrees': sol.get('second prime agrees'),
                      'conditions': pretty(sol, nk) if all(sol['consistent']) else None}
        log('   %s: consistent %s, rank aux %d / %d, %.0f s' % (which, sol['consistent'], sol['rank_aux'], ne, time.time() - t0))
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    H.activate('new')
    ne = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    tag = sys.argv[2] if len(sys.argv) > 2 else 'KP'
    if tag == 'KP_e0':                       # W1 comparison point b = b' = e_0 ((b,b') = 1, M = 0); G-directions = sector parts + exact
        e0 = np.array([1, 0, 0, 0])
        r = run(n_extra=ne, b=e0, bp=e0, with_G=False, tag=tag)
    else:
        r = run(n_extra=ne, tag=tag)
    json.dump(r, open(os.path.join(OUTW, 'A1_%s2.json' % tag), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
