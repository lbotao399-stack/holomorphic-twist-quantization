"""Lane W2 session 4, item (c): the pair (eta_+, eta_-) at arity two on two legs, frame Psi, T = infinity ({S, Sbar} = K).

x = eta_+ = ETA['P1'] in S_+ (x) W^*, y = eta_- = ETA['M1'] in S_- (x) W (both odd, position degree one).
Tree (Theorem thm:w2-eecme): {S(eta_+),S(eta_-)} - Q S^(2)_Psi(eps_+,eps_-) = S(K_b), b = (-10,-6,2,16)  ([eta_+,eta_-] = K_b).
Def def:w2-eqs ((-1)^{|eta|} = -1; {F1^(0), S^(2)}|_2 = 0):
   R2 = Ob2(eta_+,eta_-) - F1(K_b) + {F1(eta_+),S(eta_-)} + {S(eta_+),F1(eta_-)}
   F1(K_b)   = -4 (b,x) N o j + sum_d th^K_d S(K_b)_d
   F1(eta)   = sum_mu x^mu (L - 79/12)(T1+T2)(rho_mu eta) o j - (3L - 3/2) s0 - 5/2 u0 + th^eta_V S^V(eta) + th^eta_perp S^perp(eta)
   brackets of two position-dependent functionals: w2br2.canon_bracket_pf (exact two-injection bracket, gates t_w2br2.py).
Ob2 = -(two-letter cycles) + (cycles with one S^(2)_Psi(eps_+(x), eps_-(x)) block) (w2s4_run.py EE_PM).
psi: generic, even, degree -2, functional weight -1, position degree 2: x^r x^s {(A, c*), (lam*, lam*), (cbar, A*), (cbar, d cbar)}
(1600 complex unknowns; position degree <= 1 has no such functional: int x (cbar, cbar) = 0).
Controls: NEG-ob, NEG-K (the N o j part of F1(K_b) dropped), NEG-z (the particular parts of F1(eta_+-) dropped), NEG-sgn.
usage: python3 w2s4_EE.py sat | solve [job]"""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2br2 as B2, w2s4_lin as L4, w2s4_psi as PS, w2s4_eng as S4, w2s4_KX as KXM, w2s4_DE as DEM
import w2_xieta as XE, w2_run_eng1 as R1, w2s4_run as RUN
OUTW = KXM.OUTW
Col = DEM.Col
FAM = [(2, 'A', 'cs', None), (2, 'ls', 'ls', None), (2, 'cb', 'As', None), (2, 'cb', 'cb', 1)]
KEYS = KXM.KEYS
Z = KXM.Z
PAIRS = {'EE_PM': (np.asarray(RUN.ETA['P1']), np.asarray(RUN.ETA['M1']), np.array([-10, -6, 2, 16])),
         'EE_PP': (np.asarray(RUN.ETA['P1']), np.asarray(RUN.ETAP2), None)}


def pieces(eta):
    SVe, SPe, T12e = KXM.eta_parts(eta)
    return {'S': DF.S_eta(eta), 'T12': T12e, 's0': DF.s0(eta), 'u0': DF.u0(eta), 'SV': SVe, 'SP': SPe}


def tree(job, log=print):
    t0 = time.time()
    e1, e2, b = PAIRS[job]
    qp = KXM.cached('qpoly', D.qpoly)
    P1, P2 = pieces(e1), pieces(e2)
    sym = {}
    def sym_of(tag, F):
        if tag not in sym:
            sym[tag] = {m: B2.Sym2(F.d[m], 0) for m in F.d if F.d[m]}
        return sym[tag]
    def br(tagG, G, F):          # {G, F}, G of monomial degree <= 1
        s = sym_of(tagG, G)
        return Col(lambda t1, u1, t2, u2, p: B2.canon_bracket_pf(lambda m: s[m], G, F, t1, u1, t2, u2, p))
    for k in P1:
        sym_of('1' + k, P1[k])
    sym_of('1S', P1['S'])
    log('   symbols %.0f s' % (time.time() - t0))
    cols = {'qp': qp, 'info': {'b': None if b is None else b.tolist()}}
    known, th = {}, {}
    if b is not None:
        Nx = D.PF()
        for mu in range(4):
            Nx = Nx + XE.N_j().times_x(mu).scale(4 * b[mu])
        known['KN'] = (Nx, XE.ONE)                                            # -F1(K_b)_N = +4 (b,x) N o j
        SK = DF.S_K(b)
        for d in ('perp', 'lam', 'VPsi'):
            th['thK_' + d] = DF.sector(SK, d).scale(-1)                       # -th S(K_b)_d
    def two(k, co):                                                           # {F1(e1)_k, S(e2)} + {S(e1), F1(e2)_k}
        a = br('1' + k, P1[k], P2['S']); c = br('1S', P1['S'], P2[k])
        return (Col(lambda t1, u1, t2, u2, p: a.fn(t1, u1, t2, u2, p) + c.fn(t1, u1, t2, u2, p)), co)
    known['zT12'] = two('T12', XE.CPART)
    known['zs0'] = two('s0', XE.CS0)
    known['zu0'] = two('u0', XE.CU0)
    th['the1_V'] = br('1SV', P1['SV'], P2['S'])
    th['the1_perp'] = br('1SP', P1['SP'], P2['S'])
    th['the2_V'] = br('1S', P1['S'], P2['SV'])
    th['the2_perp'] = br('1S', P1['S'], P2['SP'])
    cols['known'] = known; cols['theta'] = th
    log('   tree columns %.0f s' % (time.time() - t0))
    return cols


def config_rows(cols, labs, cfg, theta_names, known=True):
    t1, u1, t2, u2, p = cfg
    q = PS.canon_rows(cols['qp'], FAM, labs, t1, u1, t2, u2, p)
    U = np.zeros((15, len(labs) + len(theta_names)), dtype=complex)
    U[:, :len(labs)] = -q.T
    for k, nm in enumerate(theta_names):
        U[:, len(labs) + k] = DEM.cv(cols['theta'][nm], t1, u1, t2, u2, p)
    R, I_ = L4.to_scaled(U)
    kv = {}
    for nm, (F, co) in (cols['known'].items() if known else []):
        Rk, Ik = L4.to_scaled(DEM.cv(F, t1, u1, t2, u2, p))
        kv[nm] = [(Fraction(int(a), L4.DSCALE), Fraction(int(b), L4.DSCALE)) for a, b in zip(Rk, Ik)]
    return (R, I_), kv


def assemble(cols, labs, recs, theta_names, variant='ok'):
    sg = -1 if variant == 'sgn' else 1
    drop = {'K': ('KN',), 'z': ('zT12', 'zs0', 'zu0')}.get(variant, ())
    flip = [len(labs) + k for k, nm in enumerate(theta_names) if nm.startswith('the')]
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
                    s_ = sg if nm.startswith('z') else 1
                    val = (val[0] - s_ * co[ch] * kz[0], val[1] - s_ * co[ch] * kz[1])
                rhs[ch].append(val)
    return blocks, rhs


def cfg_list(job):
    secs, fn, seed, npl = RUN.JOBS[job]
    return S4.config_list2(secs, R1.MOMS, RUN.npol_of(secs, *npl), seed)


def run_sat(job='EE_PM', log=print):
    """rank of the psi block only (no tree columns)"""
    t0 = time.time()
    cols = {'qp': KXM.cached('qpoly', D.qpoly), 'known': {}, 'theta': {}}
    labs = PS.labels(FAM)
    tn = []
    recs = []
    for (key, mi, k, p, u1, u2) in cfg_list(job):
        t1, t2 = key.split('|')
        cfg = (t1, u1, t2, u2, p)
        recs.append((cfg, None, config_rows(cols, labs, cfg, tn, known=False)))
    blocks, rhs = assemble(cols, labs, recs, tn)
    sol = L4.solve_blocks(blocks, [rhs[0]], len(labs), tn, primes=(L4.P1,))
    out = {'job': job, 'configs': len(recs), 'psi unknowns (complex)': len(labs), 'rank psi block (engine configs)': sol['rank_aux'],
           'rank psi + theta': sol['rank']}
    del blocks, recs
    Rr = S4.WE.Rng(4243)
    recs2 = []
    secs = RUN.JOBS[job][0]
    npl = RUN.npol_of(secs, *RUN.JOBS[job][3])
    for (t1, t2) in secs:
        for mi in range(6):
            for k in range(npl[(t1, t2)] + 1):
                u1, u2 = Rr.pol(t1), Rr.pol(t2)
                cfg = (t1, u1, t2, u2, np.asarray(R1.MOMS[mi]))
                recs2.append((cfg, None, config_rows(cols, labs, cfg, tn, known=False)))
    blocks, rhs2 = assemble(cols, labs, recs2, tn)
    sol2 = L4.solve_blocks(blocks, [rhs2[0]], len(labs), tn, primes=(L4.P1,))
    out['independent configs'] = len(recs2)
    out['rank of Q on the psi family (independent set)'] = sol2['rank_aux']
    out['rank psi + theta (independent set)'] = sol2['rank']
    out['saturated'] = out['rank psi block (engine configs)'] == out['rank of Q on the psi family (independent set)']
    out['seconds'] = round(time.time() - t0, 1)
    return out


def run_solve(job='EE_PM', log=print, holdout_every=5):
    t0 = time.time()
    data = S4.merge(job, int(os.environ.get('NPARTS', '1')))
    cols = tree(job, log)
    labs = PS.labels(FAM)
    tn = list(cols['theta'])
    idx = {(key, r['mi'], r['k']): r for key, recs in data.items() for r in recs}
    recs = []; gmax = Fraction(0); nlog = Fraction(0); pmax = Fraction(0)
    for (key, mi, k, p, u1, u2) in cfg_list(job):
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
    out = {'pair': job, 'configs': len(recs), 'tree': cols['info'], 'max |Ob2| rational': str(gmax), 'max |Ob2| log channels': str(nlog),
           'max |pole entry|': str(pmax), 'psi unknowns (complex)': len(labs), 'theta': tn}
    for variant in ('ok', 'ob', 'K', 'z', 'sgn'):
        if variant == 'K' and 'KN' not in cols['known']:
            continue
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
    mode = sys.argv[1]; job = sys.argv[2] if len(sys.argv) > 2 else 'EE_PM'
    r = run_sat(job) if mode == 'sat' else run_solve(job)
    json.dump(r, open(os.path.join(OUTW, 'S4_%s_%s.json' % (job, mode)), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
