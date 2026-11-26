"""Rerun of the class-level twisted comparison (step2/next/twist: twdriver.assemble2/assemble3, qa2 arity-two cycles)
in the square-zero gauge fixing (frame Psi): the twist modules are imported read-only after hk2.activate('new'), so every
defect kernel (arities 0, 1, 2 along the rank-one xi = u (x) z) is computed with the lines A(x)A, lambda(x)lambda,
c(x)cbar, cbar(x)c, the vertex -([A,c], d cbar), S^(1)_Psi(xi) = S^(1)(xi) o j (lambda-cbar vertex), and the special
edge on (cbar, cbar^*).  For square-zero xi, u_12 = Gamma(xi,xi)|_V = 0, so the cbar cbar vertex of S^(2)_Psi(xi,xi)
vanishes.  Inputs and the letter-by-letter projection onto H(Q^xi_free) are those of the former run (functionals of the
minimal fields; the cbar pair is acyclic and j is a quasi-isomorphism), outputs requested on the same letters.
Specs: run_entries.py, run_bb.py, run_flav.py of step2/next/twist/src.nosync."""
import os, sys, json, time
import hk2 as H
TWS = os.path.join(H.OLD, 'step2', 'next', 'twist', 'src.nosync')
OUTD = os.path.join(H.OUTD, 'twist')
os.makedirs(OUTD, exist_ok=True)


class _Orig54:
    """temporarily the original 54-space qa_s1 functions (single-letter twisted cohomology on the minimal letters)"""
    def __enter__(self):
        Q = H.Q
        self.saved = (H.S1.quad_block, H.S1.odd_terms, Q.SD, Q.KN, Q.LP0, Q.LP1, Q.NS, H.S1.NS)
        H.S1.quad_block, H.S1.odd_terms = H._ORIG['quad_block'], H._ORIG['odd_terms']
        Q.SD, Q.KN, Q.LP0, Q.LP1 = H._ORIG['SD'], H._ORIG['KN'], H._ORIG['LP0'], H._ORIG['LP1']
        Q.NS = H.NS54; H.S1.NS = H.NS54
    def __exit__(self, *a):
        Q = H.Q
        (H.S1.quad_block, H.S1.odd_terms, Q.SD, Q.KN, Q.LP0, Q.LP1, Q.NS, H.S1.NS) = self.saved


def _imp():
    if TWS not in sys.path:
        sys.path.insert(0, TWS)
    import env  # noqa: F401
    with _Orig54():
        import freeq
        import sector  # noqa: F401  (module-level kappa_S2 and symbolic M(p) on the 54 minimal letters)
    orig = freeq.Xi_op
    def Xi_op54(xi, p, orig=orig):
        with _Orig54():
            return orig(xi, p)
    freeq.Xi_op = Xi_op54
    import twdriver as D
    return D


def run(which=('entries', 'bb', 'flav'), log=print):
    D = _imp()
    import sympy as sp
    R = sp.Rational
    fn = os.path.join(OUTD, 'entries_new.json')
    done = json.load(open(fn)) if os.path.exists(fn) else {}
    def save():
        json.dump(done, open(fn, 'w'), indent=1, default=str)
    if 'entries' in which:
        specs = []
        for (dU, dV) in ((D.D1, D.D2), (D.D2, D.D1)):
            tag = 'd1d2' if dU == D.D1 else 'd2d1'
            specs.append(('betagamma_00_' + tag, D.L_beta(0), D.L_gamma(0), D.sec_dc(dU), D.sec_dc(dV), 2))
            specs.append(('betabeta_01_c_g2_' + tag, D.L_beta(0), D.L_beta(1), D.sec_dc(dU), D.sec_dgamma(2, dV), 2))
            specs.append(('bgamma_0_c_g0_' + tag, D.L_b(), D.L_gamma(0), D.sec_dc(dU), D.sec_dgamma(0, dV), 2))
            specs.append(('betab_0_b0_c_' + tag, D.L_beta(0), D.L_b(), D.sec_dbeta(0, dU), D.sec_dc(dV), 2))
            specs.append(('betab_0_g1_g2_' + tag, D.L_beta(0), D.L_b(), D.sec_dgamma(1, dU), D.sec_dgamma(2, dV), 2))
            specs.append(('bc_c_c_' + tag, D.L_b(), D.L_c(), D.sec_dc(dU), D.sec_dc(dV), 2))
        for nm, La, Lb, sU, sV, k in specs:
            if nm in done:
                continue
            t0 = time.time()
            r = D.assemble2(La, Lb, sU, sV, log=lambda s: None)
            done[nm] = {'UX': str(r['UX']), 'VX': str(r['VX']), 'parts': {k_: [str(x) for x in v] for k_, v in r['parts'].items()},
                        'time_s': round(time.time() - t0, 1)}
            save(); log('   twist %s: UX = %s VX = %s (%.1fs)' % (nm, r['UX'], r['VX'], time.time() - t0))
    if 'bb' in which:
        specs = []
        for (dU, dV) in ((D.D1, D.D2), (D.D2, D.D1)):
            tag = 'd1d2' if dU == D.D1 else 'd2d1'
            specs.append(('bb_c_b_' + tag, D.L_b(), D.L_b(), D.sec_dc(dU), D.sec_db(dV), (False, False)))
            specs.append(('bb_b0_g0_' + tag, D.L_b(), D.L_b(), D.sec_dbeta(0, dU), D.sec_dgamma(0, dV), (False, False)))
        specs.append(('bc_c_c_d1d2_check', D.L_b(), D.L_c(), D.sec_dc(D.D1), D.sec_dc(D.D2), (False, False)))
        specs.append(('bb_c_b_d1d2_revp', D.L_b(), D.L_b(), D.sec_dc(D.D1), D.sec_db(D.D2), (False, True)))
        specs.append(('bb_c_b_d2d1_revp', D.L_b(), D.L_b(), D.sec_dc(D.D2), D.sec_db(D.D1), (False, True)))
        for nm, La, Lb, sU, sV, rev in specs:
            if nm in done:
                continue
            t0 = time.time()
            r = D.assemble3(La, Lb, sU, sV, log=lambda s: None, rev=rev)
            done[nm] = {'UX': str(r['UX']), 'VX': str(r['VX']), 'parts': {k_: [str(x) for x in v] for k_, v in r['parts'].items()},
                        'time_s': round(time.time() - t0, 1)}
            save(); log('   twist %s: UX = %s VX = %s (%.1fs)' % (nm, r['UX'], r['VX'], time.time() - t0))
    if 'flav' in which:
        specs = [('betagamma_11', D.L_beta(1), D.L_gamma(1), D.sec_dc(D.D1), D.sec_dc(D.D2)),
                 ('betagamma_22', D.L_beta(2), D.L_gamma(2), D.sec_dc(D.D1), D.sec_dc(D.D2)),
                 ('betagamma_01', D.L_beta(0), D.L_gamma(1), D.sec_dc(D.D1), D.sec_dc(D.D2)),
                 ('betabeta_12_c_g0', D.L_beta(1), D.L_beta(2), D.sec_dc(D.D1), D.sec_dgamma(0, D.D2)),
                 ('betabeta_12_c_g0_d2d1', D.L_beta(1), D.L_beta(2), D.sec_dc(D.D2), D.sec_dgamma(0, D.D1)),
                 ('bgamma_1', D.L_b(), D.L_gamma(1), D.sec_dc(D.D1), D.sec_dgamma(1, D.D2)),
                 ('gammagamma_01_c_c', D.L_gamma(0), D.L_gamma(1), D.sec_dc(D.D1), D.sec_dc(D.D2)),
                 ('betac_0', D.L_beta(0), D.L_c(), D.sec_dc(D.D1), D.sec_dgamma(0, D.D2))]
        for nm, La, Lb, sU, sV in specs:
            key = 'flav:' + nm
            if key in done:
                continue
            t0 = time.time()
            r = D.assemble3(La, Lb, sU, sV, log=lambda s: None)
            done[key] = {'UX': str(r['UX']), 'VX': str(r['VX']), 'time_s': round(time.time() - t0, 1)}
            save(); log('   twist %s: UX = %s VX = %s (%.1fs)' % (key, r['UX'], r['VX'], time.time() - t0))
    return done


def compare(done):
    """compare with the former run (results.json of step2/next/twist and its raw entry files)"""
    old = json.load(open(os.path.join(H.OLD, 'step2', 'next', 'twist', 'results.json')))
    oe = dict(old['entries_raw_code_basis'])
    for fnm in ('entries_bb.json',):
        p = os.path.join(TWS, fnm)
        if os.path.exists(p):
            for k, v in json.load(open(p)).items():
                oe.setdefault(k, v)
    for k, v in old.get('entries_flavour_checks', {}).items():
        oe['flav:' + k] = v
    for k, v in old.get('homotopy_check_reversed_complement_on_db', {}).items():
        oe.setdefault(k, v)
    rows, ok = {}, True
    for k, v in done.items():
        if k not in oe:
            rows[k] = {'new': [v['UX'], v['VX']], 'old': None}
            continue
        same = (v['UX'] == oe[k]['UX'] and v['VX'] == oe[k]['VX'])
        rows[k] = {'new': [v['UX'], v['VX']], 'old': [oe[k]['UX'], oe[k]['VX']], 'equal': same}
        ok &= same
    return rows, ok, old['comparison']


def task_TT1():
    """gate 4 of the Konishi priority: the twisted class (BK comparison) in frame Psi equals the former run"""
    done = run(log=lambda s: print(s, flush=True))           # cached in out.nosync/twist/entries_new.json
    rows, ok, comp = compare(done)
    konishi = {k: v for k, v in rows.items() if k.startswith('betagamma_00')}
    res = {'entries (new vs former, code basis UX, VX)': rows, 'all equal to the former run': ok,
           'comparison with BK (former table, ratios r_E = o_E a_U a_V/(a_X a_Y)/b_E)': comp,
           'Konishi entry [BK (3.66)]': {'pair': 'beta_(0) gamma_(0) -> S[c,c]', 'raw': konishi,
                                         'o': 'i/16', 'b_BK': '1/2', 'r': '-i/4 (common constant of all eight channels)'},
           'common constant': '-i/4 in engine units (hbar/(16 pi^2), a_gamma = 1); BK x 1/(32 pi^2) = All-loop (7.4) under C_BK = i C_user'}
    gates = [{'id': 'G-twist: twisted entries (8 BK channels, bc arity two, bb, flavour, reversed homotopy) equal to the former run',
              'value': ok, 'target': True, 'pass': bool(ok),
              'notes': 'frame Psi kernels (c(x)cbar lines, cbar vertex, lambda-cbar vertex); square-zero xi: u12 = 0'},
             {'id': 'G-twist: Konishi entry beta gamma -> S[c,c] unchanged (r = -i/4 with every channel)',
              'value': {k: v['new'] for k, v in konishi.items()}, 'target': {k: v['old'] for k, v in konishi.items()},
              'pass': all(v.get('equal') for v in konishi.values()), 'notes': ''}]
    return res, gates
