"""Lane W2 session 4, item (b): the pair (K_b, eta) at arity two on two legs, frame Psi, T = infinity, position degree <= 3.

x = K_b, b = e_0 (even; S(K_b) of position degree two incl. s_{K_b}Psi), y = eta_w in S_+ (x) W^* (odd, position degree one), a weight
vector of the R-symmetry torus T_R (t_w2s4_wt.py; generic S_+ part).  Tree: [K_b, eta] = 0 (checked below on the 35 components).
Def def:w2-eqs ((-1)^{|K|} = 1, S^(2)(K,eta) = 0, F1([K,eta]) = 0):
   R2 = Ob2(K,eta) - {F1(K),S(eta)} - {S(K),F1(eta)},     {F,G} = s(1,0){G,F} = {G,F}   (|F1(K)| = |S(K)| = 1, |S(eta)| = 0)
   F1(K) = -4 (b,x) N o j + sum_d th^K_d S(K)_d,  F1(eta) = sum_mu x^mu (L-79/12)(T1+T2)(rho_mu eta) o j - (3L-3/2) s0 - 5/2 u0
           + th^eta_V S^V(eta) + th^eta_perp S^perp(eta);
   brackets: w2s4_br3.canon_bracket3_pf (two-injection bracket, canonical data to position degree three).
Ob2 = raw engine data (w2s4_KE.py, out.nosync/w2/KE_p*of*.json), 35 canonical components, eps^0 (eps^-1 recorded).
psi: odd, degree -2, functional weight -3/2, position degree <= 3: x^r x^s (cbar, lam*), x^r x^s x^t {(A*, lam*), (lam, c*), (d cbar, lam*)}
(4960 generic), restricted to the T_R weight -lambda_eta (w2s4_wt.restriction; complete by torus averaging).
Controls: NEG-ob, NEG-N, NEG-z (particular parts of F1(eta) dropped), NEG-sgn.
usage: python3 w2s4_KEa.py sat | solve"""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2br2 as B2, w2s4_lin as L4, w2s4_psi as PS, w2s4_eng as S4, w2s4_KX as KXM, w2s4_wt as WT
import w2s4_br3 as BR3, w2s4_KE as KE
import w2_xieta as XE, w2_run_eng1 as R1
OUTW = KXM.OUTW
FAMKE = [(2, 'cb', 'ls', None), (3, 'As', 'ls', None), (3, 'l', 'cs', None), (3, 'cb', 'ls', 1)]
KEYS35 = ['0', '0b0', '0b1', '0b2', '0b3'] + ['0g%d%d' % rs for rs in D.MONOS2] + ['0d%d%d%d' % k for k in PS.MONOS3]
Z = KXM.Z
NPOL = (1, 1, 1)
SEED = 95


class Col3:
    def __init__(self, fn):
        self.fn = fn


def tree(log=print):
    t0 = time.time()
    eta = KE.eta_w(); b = KE.BK0
    qp = KXM.cached('qpoly', D.qpoly)
    SK = DF.S_K(b)
    Seta = DF.S_eta(eta)
    SVe, SPe, T12e = KXM.eta_parts(eta)
    pcs = {'S': Seta, 'T12': T12e, 's0': DF.s0(eta), 'u0': DF.u0(eta), 'SV': SVe, 'SP': SPe}
    sym = {k: {m: B2.Sym2(F.d[m], 0) for m in F.d if F.d[m]} for k, F in pcs.items()}
    log('   Sym2 symbols %.0f s' % (time.time() - t0))
    def br(k, F):                       # {pcs[k], F}
        return Col3(lambda t1, u1, t2, u2, p, k=k, F=F: BR3.canon_bracket3_pf(lambda m: sym[k][m], pcs[k], F, t1, u1, t2, u2, p))
    Nx = D.PF()
    for mu in range(4):
        Nx = Nx + XE.N_j().times_x(mu).scale(-4 * b[mu])
    cols = {'qp': qp, 'eta': eta}
    neg = lambda c: Col3(lambda t1, u1, t2, u2, p, c=c: -c.fn(t1, u1, t2, u2, p))
    cols['known'] = {'KN': (neg(br('S', Nx)), XE.ONE), 'zT12': (neg(br('T12', SK)), XE.CPART),
                     'zs0': (neg(br('s0', SK)), XE.CS0), 'zu0': (neg(br('u0', SK)), XE.CU0)}
    th = {}
    for d in ('perp', 'lam', 'VPsi'):
        th['thK_' + d] = neg(br('S', DF.sector(SK, d)))
    th['the_V'] = neg(br('SV', SK)); th['the_perp'] = neg(br('SP', SK))
    cols['theta'] = th
    # tree checks: [K, eta] = 0 on 35 components; br3 == w2br2 at total degree <= 2
    Rr = S4.WE.Rng(6); mx = sc = d2 = 0.0
    for (t1, t2) in R1.FER[:4] + R1.FER[8:]:
        u1, u2 = Rr.pol(t1), Rr.pol(t2); p = R1.MOMS[2]
        X = br('S', SK).fn(t1, u1, t2, u2, p)
        mx = max(mx, float(np.abs(X).max()))
        a3 = br('S', Nx).fn(t1, u1, t2, u2, p)
        a2 = B2.canon_bracket_pf(lambda m: sym['S'][m], Seta, Nx, t1, u1, t2, u2, p)
        d2 = max(d2, float(np.abs(a3[:15] - a2).max())); sc = max(sc, float(np.abs(a2).max()))
    cols['info'] = {'max |{S(eta),S(K)}| (35 components)': mx, 'br3 vs w2br2 (degree <= 2): max |diff|': d2, 'scale': sc}
    log('   tree checks %s (%.0f s)' % (cols['info'], time.time() - t0))
    lam = WT.eta_weight(eta)
    labs = PS.labels(FAMKE)
    T, desc = WT.restriction(FAMKE, labs, -lam)
    cols['labs'] = labs; cols['T'] = T
    cols['info']['psi generic / restricted'] = [len(labs), T.shape[1]]
    return cols


def cv(F, t1, u1, t2, u2, p):
    if isinstance(F, Col3):
        return np.asarray(F.fn(t1, u1, t2, u2, p), dtype=complex)
    return BR3.canon_pf3(F, t1, u1, t2, u2, p)


def config_rows(cols, cfg, theta_names):
    t1, u1, t2, u2, p = cfg
    q = PS.canon_rows_poly(cols['qp'], FAMKE, cols['labs'], t1, u1, t2, u2, p).T @ cols['T']     # (35, nres)
    nres = q.shape[1]
    U = np.zeros((35, nres + len(theta_names)), dtype=complex)
    U[:, :nres] = -q
    for k, nm in enumerate(theta_names):
        U[:, nres + k] = cv(cols['theta'][nm], t1, u1, t2, u2, p)
    R, I_ = L4.to_scaled(U)
    kv = {}
    for nm, (F, co) in cols['known'].items():
        Rk, Ik = L4.to_scaled(cv(F, t1, u1, t2, u2, p))
        kv[nm] = [(Fraction(int(a), L4.DSCALE), Fraction(int(b), L4.DSCALE)) for a, b in zip(Rk, Ik)]
    return (R, I_), kv


def assemble(cols, recs, theta_names, variant='ok'):
    nres = cols['T'].shape[1]
    sg = -1 if variant == 'sgn' else 1
    drop = {'N': ('KN',), 'z': ('zT12', 'zs0', 'zu0')}.get(variant, ())
    flip = [nres + k for k in range(len(theta_names))]
    blocks, rhs = [], [[] for _ in range(5)]
    for cfg, ob, ((R, I_), kv) in recs:
        if sg == -1:
            R = R.copy(); I_ = I_.copy(); R[:, flip] *= -1; I_[:, flip] *= -1
        blocks.append((R, I_))
        for c in range(35):
            for ch in range(5):
                val = Z if (ob is None or variant == 'ob') else KXM.cneg(ob[c][ch])
                for nm, (F, co) in cols['known'].items():
                    if nm in drop or co[ch] == 0:
                        continue
                    kz = kv[nm][c]
                    val = (val[0] - sg * co[ch] * kz[0], val[1] - sg * co[ch] * kz[1])
                rhs[ch].append(val)
    return blocks, rhs


def cfg_list(npol=NPOL):
    SMALL = KE.SMALL
    nl, na, ns = npol
    np_ = {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if 'lam' in s[0] + s[1] else na)) for s in R1.FER}
    return S4.config_list2(R1.FER, R1.MOMS, np_, SEED)


def run_sat(log=print):
    t0 = time.time()
    cols = tree(log)
    tn = list(cols['theta'])
    recs = [((k.split('|')[0], u1, k.split('|')[1], u2, p), None, config_rows(cols, (k.split('|')[0], u1, k.split('|')[1], u2, p), tn))
            for (k, mi, kk, p, u1, u2) in cfg_list()]
    blocks, rhs = assemble(cols, recs, tn)
    nres = cols['T'].shape[1]
    sol = L4.solve_blocks(blocks, [rhs[0]], nres, tn, primes=(L4.P1,))
    out = {'info': cols['info'], 'configs': len(recs), 'rank psi block (engine configs)': sol['rank_aux'], 'rank psi + theta': sol['rank']}
    Rr = S4.WE.Rng(4244); recs2 = []
    for (t1, t2) in R1.FER:
        for mi in range(6):
            for k in range(2):
                u1, u2 = Rr.pol(t1), Rr.pol(t2); p = np.asarray(R1.MOMS[mi])
                recs2.append(((t1, u1, t2, u2, p), None, config_rows(cols, (t1, u1, t2, u2, p), tn)))
    blocks, rhs2 = assemble(cols, recs2, tn)
    sol2 = L4.solve_blocks(blocks, [rhs2[0]], nres, tn, primes=(L4.P1,))
    out.update({'independent configs': len(recs2), 'rank of Q on the restricted family (independent set)': sol2['rank_aux'],
                'rank psi + theta (independent set)': sol2['rank'],
                'saturated': sol['rank_aux'] == sol2['rank_aux'], 'seconds': round(time.time() - t0, 1)})
    return out


def run_solve(log=print, holdout_every=5):
    t0 = time.time()
    data = S4.merge('KE', int(os.environ.get('NPARTS', '2')))
    idx = {(key, r['mi'], r['k']): r for key, recs in data.items() for r in recs}
    cols = tree(log)
    tn = list(cols['theta'])
    recs = []; gmax = Fraction(0); nlog = Fraction(0); pmax = Fraction(0); dmax = Fraction(0)
    for (key, mi, k, p, u1, u2) in cfg_list():
        r = idx.get((key, mi, k))
        if r is None:
            continue
        assert np.allclose(np.array([complex(a, b) for a, b in r['u1']]), u1)
        ob = [[(Fraction(a), Fraction(b)) for a, b in r['val'][kk]] for kk in KEYS35]
        for kk, v in r['val'].items():
            if kk.startswith('1'):
                for a, b in v:
                    pmax = max(pmax, abs(Fraction(a)) + abs(Fraction(b)))
            if kk.startswith('0d'):
                for a, b in v:
                    dmax = max(dmax, abs(Fraction(a)) + abs(Fraction(b)))
        t1, t2 = key.split('|')
        cfg = (t1, u1, t2, u2, p)
        recs.append((cfg, ob, config_rows(cols, cfg, tn)))
        for c in range(35):
            gmax = max(gmax, abs(ob[c][0][0]) + abs(ob[c][0][1]))
            for ch in range(1, 5):
                nlog = max(nlog, abs(ob[c][ch][0]) + abs(ob[c][ch][1]))
    log('   %d configurations with engine data (%.0f s)' % (len(recs), time.time() - t0))
    nres = cols['T'].shape[1]
    out = {'pair': '(K_e0, eta_w)', 'configs': len(recs), 'info': cols['info'], 'max |Ob2| rational': str(gmax),
           'max |Ob2| log channels': str(nlog), 'max |Ob2 delta components|': str(dmax), 'max |pole entry|': str(pmax), 'theta': tn}
    for variant in ('ok', 'ob', 'N', 'z', 'sgn'):
        blocks, rhs = assemble(cols, recs, tn, variant)
        sol = L4.solve_blocks(blocks, rhs, nres, tn)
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
        blocks, rhs = assemble(cols, keep, tn)
        solk = L4.solve_blocks(blocks, rhs, nres, tn, primes=(L4.P1,))
        out['hold-out'] = {'configs kept': len(keep), 'rank (kept) psi / all': [solk['rank_aux'], solk['rank']],
                           'consistent (kept)': solk['consistent'],
                           'conditions identical to the full set': L4.pretty(solk['conditions'], XE.LOGN) == out['ok']['conditions']}
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__' and sys.argv[1] in ('sat', 'solve'):
    mode = sys.argv[1]
    r = run_sat() if mode == 'sat' else run_solve()
    json.dump(r, open(os.path.join(OUTW, 'S4_KE_%s.json' % mode), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))


def run_sat0(log=print):
    """psi-only saturation of the restricted (K_b, eta) family: all three KE parts versus an independent set"""
    import w2s4_wt as WT_
    t0 = time.time()
    eta = KE.eta_w()
    qp = KXM.cached('qpoly', D.qpoly)
    labs = PS.labels(FAMKE)
    T, desc = WT_.restriction(FAMKE, labs, -WT_.eta_weight(eta))
    def rows(cfgs):
        blocks = []
        for (t1, u1, t2, u2, p) in cfgs:
            q = PS.canon_rows_poly(qp, FAMKE, labs, t1, u1, t2, u2, p).T @ T
            blocks.append(L4.to_scaled(-q))
        rhs = [[Z] * sum(b[0].shape[0] for b in blocks)]
        return L4.solve_blocks(blocks, rhs, T.shape[1], [], primes=(L4.P1,))['rank_aux']
    eng = [(k.split('|')[0], u1, k.split('|')[1], u2, p) for (k, mi, kk, p, u1, u2) in cfg_list()]
    parts = {pt: [c for c, cc in zip(eng, cfg_list()) if S4.part_of(cc[0], cc[1], cc[2], 3) == pt] for pt in range(3)}
    out = {'restricted psi': T.shape[1], 'rank part 0': rows(parts[0]), 'rank parts 0+1': rows(parts[0] + parts[1]), 'rank all 72': rows(eng)}
    Rr = S4.WE.Rng(4245); ind = []
    for (t1, t2) in R1.FER:
        for mi in range(6):
            for k in range(3):
                ind.append((t1, Rr.pol(t1), t2, Rr.pol(t2), np.asarray(R1.MOMS[mi])))
    out['rank of Q on the restricted family (216 independent configs)'] = rows(ind)
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__' and sys.argv[1] == 'sat0':
    r = run_sat0()
    json.dump(r, open(os.path.join(OUTW, 'S4_KE_sat0.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
