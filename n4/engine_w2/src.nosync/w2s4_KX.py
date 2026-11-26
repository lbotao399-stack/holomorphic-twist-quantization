"""Lane W2 session 4, item (a): the pair (K_b, xi) at arity two on two legs, frame Psi, T = infinity.

x = K_b (even; S(K_b) of position degree two incl. s_{K_b}Psi), y = xi = XI['P1'] in S_+ (x) W (odd, translation invariant),
b = (1,-1,2,1).  Tree (w2s3_tree.py): S([K,xi]) = -{S(K),S(xi)} = S(eta_z), eta_z = rho(b)^T xi = sum_m b_m SS[m]^T xi in
S_- (x) W ([K,Q] = S); S^(2)(K,xi) = 0.  Def def:w2-eqs, (-1)^{|K|} = 1:
   R2 = Ob2(K,xi) - F1(eta_z) - {F1(K),S(xi)} - {S(K),F1(xi)}                ({F1^(0),S^(2)} = 0)
   -{F1(K),S(xi)} = -s(1,0){S(xi),F1(K)},  -{S(K),F1(xi)} = -s(1,0){F1(xi),S(K)},  s(1,0) = +1  (translation-invariant
   argument first: w2dens.brd exact)
   F1(K)    = -4 (b,x) N o j + sum_d th^K_d S(K)_d                       (d = perp, lam, VPsi; Prop. prop:w2-GK)
   F1(xi)   = (L - 79/12)(T1+T2)(xi) o j + th^xi_V S^V_2(xi) + th^xi_perp S^perp_2(xi)
   F1(eta_z)= sum_mu x^mu (L - 79/12)(T1+T2)(rho_mu eta_z) o j - (3L - 3/2) s0(eta_z) - 5/2 u0(eta_z)
              + th^z_V S^V(eta_z) + th^z_perp S^perp(eta_z)
Ob2(K,xi) = raw engine data (out.nosync/w2/KX.json, w2s3_KX.py), canonical alpha, beta^mu, gamma^{rs}, eps^0, 5 channels.
psi: generic, odd, degree -2, functional weight -1/2: x^mu (cbar, lam*), x^r x^s {(A*, lam*), (lam, c*), (d cbar, lam*)}
(2464 complex unknowns).  Equations over Q(i) (w2s4_lin), every channel independently, two primes.
Controls: NEG-ob (Ob2 dropped), NEG-N (N o j part of F1(K) dropped), NEG-sgn (sign of the two tree brackets flipped),
NEG-z (particular part of F1(eta_z) dropped), NEG-x (particular part of F1(xi) dropped).
usage: python3 w2s4_KX.py sat | solve [tag]"""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS, w2dens as D, w2dfun as DF, w2s4_lin as L4, w2s4_psi as PS, w2s4_eng as S4
import w2_xieta as XE, w2_run_eng1 as R1, w2_run_eng5 as R5, w2_KP as KP
SA = H.SA
OUTW = os.path.join(H.OUTD, 'w2')
SS = [np.asarray(m) for m in H.S1.SS]
XI = np.asarray(R1.XI['P1']); BK = R5.BK
FAM = [(1, 'cb', 'ls', None), (2, 'As', 'ls', None), (2, 'l', 'cs', None), (2, 'cb', 'ls', 1)]
KEYS = ['0', '0b0', '0b1', '0b2', '0b3'] + ['0g%d%d' % rs for rs in D.MONOS2]
SMALL = ('c', 'cb', 'cbs')
NPOL = {s: (1 if (s[0] in SMALL or s[1] in SMALL) else (4 if 'lam' in s[0] + s[1] else 2)) for s in R1.FER}
SEED = 81
Z = (Fraction(0), Fraction(0))


def eta_parts(eta):
    eta = np.asarray(eta, dtype=complex)
    SV_e = D.PF(); SP_e = DF.s0(eta); T12_e = D.PF()
    for mu in range(4):
        x = SS[mu] @ eta
        SV_e = SV_e + DF.S_xi(x, ('T1', 'T3')).times_x(mu)
        SP_e = SP_e + DF.S_xi(x, ('T2', 'T4')).times_x(mu)
        T12_e = T12_e + DF.S_xi(x, ('T1', 'T2')).times_x(mu)
    return SV_e, SP_e, T12_e


def cached(name, fn):
    """PolySym symbols cached on disk (exactly the objects w2dens.qpoly / gpoly return)"""
    import pickle
    path = os.path.join(OUTW, 'cache_%s.pkl' % name)
    if os.path.exists(path):
        return pickle.load(open(path, 'rb'))
    v = fn()
    pickle.dump(v, open(path, 'wb'))
    return v


def tree(log=print):
    t0 = time.time()
    qp = cached('qpoly', D.qpoly)
    xt = 'xiP1'
    gSx = cached('gS_' + xt, lambda: D.gpoly(lambda mm: W.S2xi(mm, XI), 0))
    gT = cached('gT12_' + xt, lambda: D.gpoly(lambda mm: W.T1j(mm, XI) + W.T2(mm, XI), 0))
    gV = cached('gSV_' + xt, lambda: D.gpoly(lambda mm: W.SV(mm, XI), 0))
    gP = cached('gSperp_' + xt, lambda: D.gpoly(lambda mm: W.Sperp(mm, XI), 0))
    s10 = KP.sgn(1, 0)
    SK = DF.S_K(BK)
    log('   symbols %.0f s' % (time.time() - t0))
    # bracket: S([K,xi]) = -{S(K),S(xi)} = -s(1,0){S(xi),S(K)}  -> fit onto S(eta), eta in the 16-dim basis
    X = D.brd(gSx, 0, SK).scale(-s10)
    basis = [DF.S_eta(np.eye(16)[a]) for a in range(16)]
    Rr = np.random.default_rng(3)
    rows, rhs = [], []
    for (t1, t2) in R1.FER + R1.BOS:
        for _ in range(2):
            B1, B2 = H.E.BASIS[t1], H.E.BASIS[t2]
            u1 = sum(int(c) * np.asarray(v) for c, v in zip(Rr.integers(-2, 3, size=len(B1)), B1)).astype(complex)
            u2 = sum(int(c) * np.asarray(v) for c, v in zip(Rr.integers(-2, 3, size=len(B2)), B2)).astype(complex)
            if not (u1.any() and u2.any()):
                continue
            p = R1.MOMS[int(Rr.integers(0, 6))]
            bv = [np.array(D.canon_vec(b_, t1, u1, t2, u2, p)) for b_ in basis]
            xv = np.array(D.canon_vec(X, t1, u1, t2, u2, p))
            for c in range(15):
                rows.append([v[c] for v in bv]); rhs.append(xv[c])
    A = np.array(rows); bb = np.array(rhs)
    z, *_ = np.linalg.lstsq(A, bb, rcond=None)
    fit_res = float(np.abs(A @ z - bb).max())
    etaz = np.round(z.real, 9) + 1j * np.round(z.imag, 9)
    pred = np.asarray(sum(BK[m] * (SS[m].T @ XI) for m in range(4)))
    info = {'[K,xi] fit residual': fit_res, 'scale': float(np.abs(bb).max()), 'eta_z - rho(b)^T xi': float(np.abs(etaz - pred).max()),
            'eta_z chirality': 'M' if np.allclose(H.S1.G5S @ etaz, -etaz) else ('P' if np.allclose(H.S1.G5S @ etaz, etaz) else 'mixed')}
    log('   [K,xi] = eta_z: %s (%.0f s)' % (info, time.time() - t0))
    etaz = pred
    SVz, SPz, T12z = eta_parts(etaz)
    Nx = D.PF()
    for mu in range(4):
        Nx = Nx + XE.N_j().times_x(mu).scale(-4 * BK[mu])
    cols = {'qp': qp, 'info': info}
    cols['known'] = {
        'KN': (D.brd(gSx, 0, Nx).scale(-s10), XE.ONE),                    # -{F1(K)_N, S(xi)}
        'xT12': (D.brd(gT, 0, SK).scale(-s10), XE.CPART),                 # -{S(K), F1(xi)_T12}
        'zT12': (T12z.scale(-1), XE.CPART),                               # -F1(eta_z) particular parts
        'zs0': (DF.s0(etaz).scale(-1), XE.CS0),
        'zu0': (DF.u0(etaz).scale(-1), XE.CU0)}
    th = {}
    for d in ('perp', 'lam', 'VPsi'):
        th['thK_' + d] = D.brd(gSx, 0, DF.sector(SK, d)).scale(-s10)      # -{th S(K)_d, S(xi)}
    th['thx_V'] = D.brd(gV, 0, SK).scale(-s10)                           # -{S(K), th S^V_2(xi)}
    th['thx_perp'] = D.brd(gP, 0, SK).scale(-s10)
    th['thz_V'] = SVz.scale(-1)                                           # -th S^V(eta_z)
    th['thz_perp'] = SPz.scale(-1)
    cols['theta'] = th
    log('   tree columns %.0f s' % (time.time() - t0))
    return cols


def cvec(F, t1, u1, t2, u2, p):
    return np.array(D.canon_vec(F, t1, u1, t2, u2, p), dtype=complex)


def config_rows(cols, labs, cfg, theta_names):
    """scaled integer form of the unknown part [-Q psi | theta columns] (15 rows) and the exact known columns
    {name: list of 15 (Fraction re, Fraction im)}"""
    t1, u1, t2, u2, p = cfg
    q = PS.canon_rows(cols['qp'], FAM, labs, t1, u1, t2, u2, p)          # (npsi, 15)
    U = np.zeros((15, len(labs) + len(theta_names)), dtype=complex)
    U[:, :len(labs)] = -q.T
    for k, nm in enumerate(theta_names):
        U[:, len(labs) + k] = cvec(cols['theta'][nm], t1, u1, t2, u2, p)
    R, I_ = L4.to_scaled(U)
    kv = {}
    for nm, (F, co) in cols['known'].items():
        Rk, Ik = L4.to_scaled(cvec(F, t1, u1, t2, u2, p))
        kv[nm] = [(Fraction(int(a), L4.DSCALE), Fraction(int(b), L4.DSCALE)) for a, b in zip(Rk, Ik)]
    return (R, I_), kv


def cneg(z):
    return (-z[0], -z[1])


def assemble(cols, labs, recs, theta_names, variant='ok'):
    """recs: list of (cfg, ob (15 x 5 Gaussian rationals) or None, ((R, I), kv)).
    Unknown part: [-Q psi | theta]; rhs_ch = -Ob2_ch - sum_known co_ch known."""
    sg = -1 if variant == 'sgn' else 1
    drop = {'N': ('KN',), 'z': ('zT12', 'zs0', 'zu0'), 'x': ('xT12',)}.get(variant, ())
    flip = [len(labs) + k for k, nm in enumerate(theta_names) if nm.startswith('thK_') or nm.startswith('thx_')]
    blocks, rhs = [], [[] for _ in range(5)]
    for cfg, ob, ((R, I_), kv) in recs:
        if sg == -1:
            R = R.copy(); I_ = I_.copy(); R[:, flip] *= -1; I_[:, flip] *= -1
        blocks.append((R, I_))
        for c in range(15):
            for ch in range(5):
                val = Z if (ob is None or variant == 'ob') else cneg(ob[c][ch])
                for nm, (F, co) in cols['known'].items():
                    if nm in drop or co[ch] == 0:
                        continue
                    kz = kv[nm][c]
                    s_ = sg if nm in ('KN', 'xT12') else 1
                    val = (val[0] - s_ * co[ch] * kz[0], val[1] - s_ * co[ch] * kz[1])
                rhs[ch].append(val)
    return blocks, rhs


def load(tag='KX'):
    path = os.path.join(OUTW, tag + '.json')
    data = json.load(open(path))
    out = {}
    for key, recs in data.items():
        for r in recs:
            ob = [[(Fraction(a), Fraction(b)) for a, b in r['val'][k]] for k in KEYS]
            out[(key, r['mi'], r['k'])] = (r, ob)
    return out


def all_configs():
    return S4.config_list(R1.FER, R1.MOMS, NPOL, SEED)


def run_sat(log=print, extra_factor=1):
    """psi-block rank on the full configuration list of the KX run (no engine data needed) and the rank of Q on the family
    on an independent configuration set"""
    t0 = time.time()
    cols = tree(log)
    labs = PS.labels(FAM)
    tn = list(cols['theta'])
    recs = []
    for (key, mi, k, p, u1, u2) in all_configs():
        t1, t2 = key.split('|')
        cfg = (t1, u1, t2, u2, p)
        recs.append((cfg, None, config_rows(cols, labs, cfg, tn)))
    blocks, rhs = assemble(cols, labs, recs, tn)
    sol = L4.solve_blocks(blocks, [rhs[0]], len(labs), tn, primes=(L4.P1,))
    out = {'configs': len(recs), 'psi unknowns (complex)': len(labs), 'rank psi block (engine configs)': sol['rank_aux'],
           'rank psi + theta': sol['rank'], 'tree': cols['info']}
    log('   engine configs: %s (%.0f s)' % (out, time.time() - t0))
    del blocks, recs
    Rr = S4.WE.Rng(4242)
    recs2 = []
    for (t1, t2) in R1.FER:
        for mi in range(6):
            for k in range(NPOL[(t1, t2)] + 1):
                u1, u2 = Rr.pol(t1), Rr.pol(t2)
                cfg = (t1, u1, t2, u2, np.asarray(R1.MOMS[mi]))
                recs2.append((cfg, None, config_rows(cols, labs, cfg, tn)))
    blocks, rhs2 = assemble(cols, labs, recs2, tn)
    sol2 = L4.solve_blocks(blocks, [rhs2[0]], len(labs), tn, primes=(L4.P1,))
    out['independent configs'] = len(recs2)
    out['rank of Q on the psi family (independent set)'] = sol2['rank_aux']
    out['rank psi + theta (independent set)'] = sol2['rank']
    out['saturated'] = out['rank psi block (engine configs)'] == out['rank of Q on the psi family (independent set)']
    out['seconds'] = round(time.time() - t0, 1)
    return out


def run_solve(tag='KX', log=print, holdout_every=5):
    t0 = time.time()
    data = load(tag)
    cols = tree(log)
    labs = PS.labels(FAM)
    tn = list(cols['theta'])
    recs = []
    gmax = Fraction(0); nlog = Fraction(0)
    for (key, mi, k, p, u1, u2) in all_configs():
        if (key, mi, k) not in data:
            continue
        r, ob = data[(key, mi, k)]
        assert np.allclose(np.array([complex(a, b) for a, b in r['u1']]), u1) and np.allclose(np.array([complex(a, b) for a, b in r['u2']]), u2)
        t1, t2 = key.split('|')
        cfg = (t1, u1, t2, u2, p)
        recs.append((cfg, ob, config_rows(cols, labs, cfg, tn)))
        for c in range(15):
            gmax = max(gmax, abs(ob[c][0][0]) + abs(ob[c][0][1]))
            for ch in range(1, 5):
                nlog = max(nlog, abs(ob[c][ch][0]) + abs(ob[c][ch][1]))
    n_main = len(recs)
    # extra configurations (w2s4_KXe.py: (cb, lam+-), (cbs, lams+-), 2 polarisation pairs x 6 momenta, per-sector streams)
    import w2s4_KXe as KXE
    extra = S4.merge('KXe', 1)
    idx = {(key, r['mi'], r['k']): r for key, rr in extra.items() for r in rr}
    for (key, mi, k, p, u1, u2) in S4.config_list2(KXE.SECTORS, R1.MOMS, {s_: 2 for s_ in KXE.SECTORS}, KXE.SEED):
        r = idx.get((key, mi, k))
        if r is None:
            continue
        assert np.allclose(np.array([complex(a, b) for a, b in r['u1']]), u1)
        ob = [[(Fraction(a), Fraction(b)) for a, b in r['val'][kk]] for kk in KEYS]
        t1, t2 = key.split('|')
        cfg = (t1, u1, t2, u2, p)
        recs.append((cfg, ob, config_rows(cols, labs, cfg, tn)))
        for c in range(15):
            gmax = max(gmax, abs(ob[c][0][0]) + abs(ob[c][0][1]))
            for ch in range(1, 5):
                nlog = max(nlog, abs(ob[c][ch][0]) + abs(ob[c][ch][1]))
    log('   %d configurations with engine data (%d KX + %d KXe) (%.0f s)' % (len(recs), n_main, len(recs) - n_main, time.time() - t0))
    out = {'tag': tag, 'configs': len(recs), 'configs KX / KXe': [n_main, len(recs) - n_main], 'tree': cols['info'], 'max |Ob2| rational': str(gmax), 'max |Ob2| log channels': str(nlog),
           'psi unknowns (complex)': len(labs), 'theta': tn}
    for variant in ('ok', 'ob', 'N', 'sgn', 'z', 'x'):
        blocks, rhs = assemble(cols, labs, recs, tn, variant)
        sol = L4.solve_blocks(blocks, rhs, len(labs), tn)
        del blocks
        res = {'rank psi block': sol['rank_aux'], 'rank': sol['rank'],
               'consistent per channel': dict(zip(XE.LOGN, sol['consistent'])),
               'inconsistent rows per channel': dict(zip(XE.LOGN, sol['n_inconsistent_rows'])),
               'embeddings agree': sol['embeddings agree'], 'second prime agrees': sol.get('second prime agrees'),
               'conditions reproduced at the second prime': sol.get('conditions reproduced at the second prime'),
               'conditions': L4.pretty(sol['conditions'], XE.LOGN)}
        out[variant] = res
        log('   %s: consistent %s, rank psi %d, %.0f s' % (variant, sol['consistent'], sol['rank_aux'], time.time() - t0))
    if holdout_every:
        keep = [r for i, r in enumerate(recs) if i % holdout_every]
        hold = [r for i, r in enumerate(recs) if not i % holdout_every]
        blocks, rhs = assemble(cols, labs, keep, tn)
        solk = L4.solve_blocks(blocks, rhs, len(labs), tn, primes=(L4.P1,))
        del blocks
        blocks, rhs = assemble(cols, labs, keep + hold, tn)
        sola = L4.solve_blocks(blocks, rhs, len(labs), tn, primes=(L4.P1,))
        del blocks
        out['hold-out'] = {'configs kept': len(keep), 'configs held out': len(hold),
                           'rank (kept) psi / all': [solk['rank_aux'], solk['rank']], 'rank (all) psi / all': [sola['rank_aux'], sola['rank']],
                           'consistent (kept)': solk['consistent'], 'consistent (all)': sola['consistent'],
                           'conditions identical': L4.pretty(solk['conditions'], XE.LOGN) == L4.pretty(sola['conditions'], XE.LOGN)}
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'sat'
    if mode == 'sat':
        r = run_sat()
        json.dump(r, open(os.path.join(OUTW, 'S4_KX_sat.json'), 'w'), indent=1, default=str)
    else:
        tag = sys.argv[2] if len(sys.argv) > 2 else 'KX'
        r = run_solve(tag)
        json.dump(r, open(os.path.join(OUTW, 'S4_%s_solve.json' % tag), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
