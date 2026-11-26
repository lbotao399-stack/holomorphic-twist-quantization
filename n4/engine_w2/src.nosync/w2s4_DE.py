"""Lane W2 session 4, item (c): the pair (Delta, eta) at arity two on two legs, frame Psi, T = infinity.

x = Delta (even, S(Delta) of position degree one), y = eta = ETA['P1'] in S_+ (x) W^* (odd, position degree one).
Tree (w2s3_tree.py): S([Delta,eta]) = -{S(Delta),S(eta)} = S(eta), [Delta, eta] = +eta;  S^(2)(Delta,eta) = 0.
Def def:w2-eqs ((-1)^{|Delta|} = 1):
   R2 = Ob2(Delta,eta) - F1(eta) - {F1(Delta),S(eta)} - {S(Delta),F1(eta)}
   F1(Delta) = 4 N o j + sum_d th^D_d S(Delta)_d,
   F1(eta)   = sum_mu x^mu (L - 79/12)(T1+T2)(rho_mu eta) o j - (3L - 3/2) s0 - 5/2 u0 + th^eta_V S^V(eta) + th^eta_perp S^perp(eta)
   -{4 N o j, S(eta)}: translation-invariant first argument (w2dens.brd, exact);
   {S(Delta)_d, S(eta)}, {S(Delta), F1(eta)}: both position dependent (w2br2.canon_bracket_pf, exact two-injection bracket).
Ob2(Delta,eta) = raw engine data (w2s4_run.py DE: central-difference two-injection driver, gate t_w2s4_eng.py).
psi: the family of w2s4_KX (odd, degree -2, functional weight -1/2, position degree <= 2; 2464 complex unknowns).
Controls: NEG-ob (Ob2 dropped), NEG-N (N o j part of F1(Delta) dropped), NEG-z (particular part of F1(eta) dropped),
NEG-sgn (sign of the two tree brackets flipped).
usage: python3 w2s4_DE.py solve"""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2br2 as B2, w2s4_lin as L4, w2s4_psi as PS, w2s4_eng as S4, w2s4_KX as KXM
import w2_xieta as XE, w2_run_eng1 as R1, w2_ee_mme as EM, w2s4_run as RUN
OUTW = KXM.OUTW
ETA = np.asarray(RUN.ETA['P1'])
FAM = KXM.FAM
KEYS = KXM.KEYS
Z = KXM.Z
DEX_SECTORS = [('cb', 'lamP'), ('cb', 'lamM'), ('cbs', 'lamsP'), ('cbs', 'lamsM')]


class Col:
    """a column given by its canonical data on a configuration (callable), not by a PF"""
    def __init__(self, fn):
        self.fn = fn


def tree(log=print):
    t0 = time.time()
    qp = KXM.cached('qpoly', D.qpoly)
    gN = KXM.cached('gN', lambda: D.gpoly(lambda mm: EM.pf_to_mm(mm, XE.N_j()), 1))
    SD = DF.S_Delta()
    Seta = DF.S_eta(ETA)
    SVe, SPe, T12e = KXM.eta_parts(ETA)
    s0e, u0e = DF.s0(ETA), DF.u0(ETA)
    symD = {m: B2.Sym2(SD.d[m], 1) for m in SD.d if SD.d[m]}
    secs = {d: DF.sector(SD, d) for d in ('perp', 'lam', 'VPsi')}
    symS = {d: {m: B2.Sym2(F.d[m], 1) for m in F.d if F.d[m]} for d, F in secs.items()}
    log('   symbols %.0f s' % (time.time() - t0))
    def brD(F):          # {S(Delta), F}
        return Col(lambda t1, u1, t2, u2, p, F=F: B2.canon_bracket_pf(lambda m: symD[m], SD, F, t1, u1, t2, u2, p))
    def brS(d):          # {S(Delta)_d, S(eta)}
        return Col(lambda t1, u1, t2, u2, p, d=d: B2.canon_bracket_pf(lambda m: symS[d][m], secs[d], Seta, t1, u1, t2, u2, p))
    def comb(*parts):
        return Col(lambda t1, u1, t2, u2, p: sum(c * (pt.fn(t1, u1, t2, u2, p) if isinstance(pt, Col)
                                                       else np.array(D.canon_vec(pt, t1, u1, t2, u2, p), dtype=complex))
                                                 for c, pt in parts))
    # tree check: -{S(Delta),S(eta)} = S(eta) on a few configurations
    Rr = S4.WE.Rng(5); mx = 0.0; sc = 0.0
    for (t1, t2) in R1.FER[:6]:
        u1, u2 = Rr.pol(t1), Rr.pol(t2); p = R1.MOMS[1]
        a = -brD(Seta).fn(t1, u1, t2, u2, p); b = np.array(D.canon_vec(Seta, t1, u1, t2, u2, p))
        mx = max(mx, float(np.abs(a - b).max())); sc = max(sc, float(np.abs(b).max()))
    cols = {'qp': qp, 'info': {'[Delta,eta] = +eta: max |-{S(D),S(eta)} - S(eta)|': mx, 'scale': sc}}
    log('   tree check %s (%.0f s)' % (cols['info'], time.time() - t0))
    cols['known'] = {
        'KN': (D.brd(gN, 1, Seta).scale(-4), XE.ONE),                                   # -{4 N o j, S(eta)}
        'zT12': (comb((-1, T12e), (-1, brD(T12e))), XE.CPART),                          # -F1(eta) - {S(D), F1(eta)}: particular parts
        'zs0': (comb((-1, s0e), (-1, brD(s0e))), XE.CS0),
        'zu0': (comb((-1, u0e), (-1, brD(u0e))), XE.CU0)}
    th = {}
    for d in ('perp', 'lam', 'VPsi'):
        th['thD_' + d] = comb((-1, brS(d)))                                             # -{th S(D)_d, S(eta)}
    th['the_V'] = comb((-1, SVe), (-1, brD(SVe)))
    th['the_perp'] = comb((-1, SPe), (-1, brD(SPe)))
    cols['theta'] = th
    log('   tree columns %.0f s' % (time.time() - t0))
    return cols


def cv(F, t1, u1, t2, u2, p):
    if isinstance(F, Col):
        return np.asarray(F.fn(t1, u1, t2, u2, p), dtype=complex)
    return np.array(D.canon_vec(F, t1, u1, t2, u2, p), dtype=complex)


def config_rows(cols, labs, cfg, theta_names):
    t1, u1, t2, u2, p = cfg
    q = PS.canon_rows(cols['qp'], FAM, labs, t1, u1, t2, u2, p)
    U = np.zeros((15, len(labs) + len(theta_names)), dtype=complex)
    U[:, :len(labs)] = -q.T
    for k, nm in enumerate(theta_names):
        U[:, len(labs) + k] = cv(cols['theta'][nm], t1, u1, t2, u2, p)
    R, I_ = L4.to_scaled(U)
    kv = {}
    for nm, (F, co) in cols['known'].items():
        Rk, Ik = L4.to_scaled(cv(F, t1, u1, t2, u2, p))
        kv[nm] = [(Fraction(int(a), L4.DSCALE), Fraction(int(b), L4.DSCALE)) for a, b in zip(Rk, Ik)]
    return (R, I_), kv


def assemble(cols, labs, recs, theta_names, variant='ok'):
    sg = -1 if variant == 'sgn' else 1
    drop = {'N': ('KN',), 'z': ('zT12', 'zs0', 'zu0')}.get(variant, ())
    flip = [len(labs) + k for k, nm in enumerate(theta_names) if nm.startswith('thD_')]
    blocks, rhs = [], [[] for _ in range(5)]
    for cfg, ob, ((R, I_), kv) in recs:
        if sg == -1:
            R = R.copy(); I_ = I_.copy(); R[:, flip] *= -1; I_[:, flip] *= -1
        blocks.append((R, I_))
        for c in range(15):
            for ch in range(5):
                val = Z if (ob is None or variant == 'ob') else KXM.cneg(ob[c][ch])
                for nm, (F, co) in cols['known'].items():
                    if nm in drop or co[ch] == 0:
                        continue
                    kz = kv[nm][c]
                    s_ = sg if nm == 'KN' else 1
                    val = (val[0] - s_ * co[ch] * kz[0], val[1] - s_ * co[ch] * kz[1])
                rhs[ch].append(val)
    return blocks, rhs


def run_solve(log=print, holdout_every=5):
    t0 = time.time()
    data = S4.merge('DE', int(os.environ.get('NPARTS', '1')))
    for key, rr in S4.merge('DEx', 1).items():                      # extension: (cb,lam+-), (cbs,lams+-) with k = 1, 2 (w2s4_DEx.py)
        have = {(r['mi'], r['k']) for r in data.get(key, [])}
        data.setdefault(key, []).extend(r for r in rr if (r['mi'], r['k']) not in have)
    secs, fn, seed, npl = RUN.JOBS['DE']
    npx = RUN.npol_of(secs, *npl)
    for s_ in DEX_SECTORS:
        npx[s_] = 3
    cfgs = S4.config_list2(secs, R1.MOMS, npx, seed)
    cols = tree(log)
    labs = PS.labels(FAM)
    tn = list(cols['theta'])
    idx = {(key, r['mi'], r['k']): r for key, recs in data.items() for r in recs}
    recs = []; gmax = Fraction(0); nlog = Fraction(0); pmax = Fraction(0)
    for (key, mi, k, p, u1, u2) in cfgs:
        r = idx.get((key, mi, k))
        if r is None:
            continue
        assert np.allclose(np.array([complex(a, b) for a, b in r['u1']]), u1)
        ob = [[(Fraction(a), Fraction(b)) for a, b in r['val'][kk]] for kk in KEYS]
        for kk in r['val']:
            if kk.startswith('1'):
                for a, b in r['val'][kk]:
                    pmax = max(pmax, abs(Fraction(a)) + abs(Fraction(b)))
        t1, t2 = key.split('|')
        cfg = (t1, u1, t2, u2, p)
        recs.append((cfg, ob, config_rows(cols, labs, cfg, tn)))
        for c in range(15):
            gmax = max(gmax, abs(ob[c][0][0]) + abs(ob[c][0][1]))
            for ch in range(1, 5):
                nlog = max(nlog, abs(ob[c][ch][0]) + abs(ob[c][ch][1]))
    log('   %d configurations with engine data (%.0f s)' % (len(recs), time.time() - t0))
    out = {'pair': '(Delta, eta)', 'configs': len(recs), 'tree': cols['info'], 'max |Ob2| rational': str(gmax),
           'max |Ob2| log channels': str(nlog), 'max |pole entry|': str(pmax), 'psi unknowns (complex)': len(labs), 'theta': tn}
    for variant in ('ok', 'ob', 'N', 'z', 'sgn'):
        blocks, rhs = assemble(cols, labs, recs, tn, variant)
        sol = L4.solve_blocks(blocks, rhs, len(labs), tn)
        del blocks
        out[variant] = {'rank psi block': sol['rank_aux'], 'rank': sol['rank'],
                        'consistent per channel': dict(zip(XE.LOGN, sol['consistent'])),
                        'inconsistent rows per channel': dict(zip(XE.LOGN, sol['n_inconsistent_rows'])),
                        'embeddings agree': sol['embeddings agree'], 'second prime agrees': sol.get('second prime agrees'),
                        'conditions reproduced at the second prime': sol.get('conditions reproduced at the second prime'),
                        'conditions': L4.pretty(sol['conditions'], XE.LOGN)}
        log('   %s: consistent %s, rank psi %d, %.0f s' % (variant, sol['consistent'], sol['rank_aux'], time.time() - t0))
    if holdout_every:
        keep = [r for i, r in enumerate(recs) if i % holdout_every]
        blocks, rhs = assemble(cols, labs, keep, tn)
        solk = L4.solve_blocks(blocks, rhs, len(labs), tn, primes=(L4.P1,))
        del blocks
        out['hold-out'] = {'configs kept': len(keep), 'rank (kept) psi / all': [solk['rank_aux'], solk['rank']],
                           'consistent (kept)': solk['consistent'],
                           'conditions identical to the full set': L4.pretty(solk['conditions'], XE.LOGN) == out['ok']['conditions']}
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    r = run_solve()
    json.dump(r, open(os.path.join(OUTW, 'S4_DE_solve.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
