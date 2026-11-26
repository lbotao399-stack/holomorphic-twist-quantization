"""Lane W2 session 3 tasks for run_all.py (collectors with gates; producers: t_w2br2.py, w2s3_ee_cme.py PM|PP, w2s3_tree.py,
w2s3_k3.py generic, w2s3_PE.py engine|analyse [sign], w2_KPops.py).  Units u, L = log(3/2)."""
import os, json
import hk2 as H
OUTW = os.path.join(H.OUTD, 'w2')


def _load(name):
    p = os.path.join(OUTW, name)
    return json.load(open(p)) if os.path.exists(p) else None


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def task_TW10():
    """(b) exact two-injection bracket (w2br2): gates G1..G4"""
    r = _load('t_w2br2.json')
    gates = []
    if r is not None:
        gates.append(gate('G-br2 G1: sym2(k,k) = translation-invariant symbol', r['G1 max |sym2(k,k) - gpoly(k)|'], '< 1e-8', r['G1 pass']))
        for g, txt in (('G2', 'G translation invariant = w2dens.brd'), ('G3', 'brd_x failure case {x^nu G, F} = s{F, x^nu G}'),
                       ('G4', 'both position dependent: graded antisymmetry')):
            gates.append(gate('G-br2 %s: %s' % (g, txt), '%.2e / %.1f' % (r[g]['max diff'], r[g]['scale']), '< 1e-8 x scale', r[g]['pass']))
    return {'t_w2br2': r}, gates


def task_TW11():
    """(b) (eta, eta') classical master equation with the exact bracket"""
    res, gates = {}, []
    pm, pp = _load('S3_ee_cme_PM.json'), _load('S3_ee_cme_PP.json')
    if pm is not None:
        res['PM'] = pm
        onlyK = all(k.startswith('K') for k in pm['fit coefficients (nonzero)'])
        gates.append(gate('G-ee CME (eta+,eta-): {S,Sbar} - Q S^(2)_Psi = S(K_b) exactly', [pm['fit coefficients (nonzero)'], pm['residual'], pm['scale']],
                          'only K components, residual < 1e-8 x scale', onlyK and pm['residual'] < 1e-8 * pm['scale']))
        gates.append(gate('G-ee CME NEG: without the cbar cbar term not closed', pm['NEG (no cbar cbar term) residual'], '> 1',
                          pm['NEG (no cbar cbar term) residual'] > 1))
    if pp is not None:
        res['PP'] = pp
        gates.append(gate('G-ee CME (eta+,eta+\'): {S,S\'} - Q S^(2) = 0', pp['scale'], '< 1e-8', pp['scale'] < 1e-8))
    return res, gates


def task_TW12():
    """(b) tree structure constants of (Delta,eta), (eta,P_b), (K_b,xi)"""
    r = _load('S3_tree.json')
    gates = []
    if r is not None:
        for key, tgt in (('(Delta,eta): S([Delta,eta]) = -{S(Delta),S(eta)} = S(eta_z)', ('eta_z / eta', '(1+0j)', 'eta_z - c eta')),
                         ('(eta,P_b): S([eta,P]) = {S(eta),S(P)} = S(xi_z)', ('xi_z / rho(b) eta', '(-1+0j)', 'xi_z - c rho(b) eta')),
                         ('(K_b,xi): S([K,xi]) = -{S(K),S(xi)} = S(eta_z)', ('eta_z / (rho(b)^T xi)', '(1+0j)', 'eta_z - c rho(b)^T xi'))):
            v = r[key]
            ok = v[tgt[0]] == tgt[1] and v[tgt[2]] < 1e-9 and v['residual'] < 1e-8 * v['scale']
            gates.append(gate('G-tree %s' % key, [v[tgt[0]], v['residual'], v['scale']], tgt[1], ok))
    return {'S3_tree': r}, gates


def task_TW13():
    """(a) Konishi weight 3: two-letter BRST reduction, class beta B_V (K) and 0 (20'), theta independence"""
    r = _load('S3_k3_w1pair.json'); rg = _load('S3_k3_generic.json'); cf = _load('S3_k3_csector_fit.json')
    res, gates = {'S3_k3_w1pair': r, 'S3_k3_generic (Gamma(xi_0,xi\')|_perp != 0)': rg, 'c-sector fit': cf}, []
    if cf is not None:
        for nm in ('w1pair', 'generic'):
            v = cf[nm]
            ok = v['sigma_1 (d c Gamma) per channel'][0] == '(-12+0j)' or v['sigma_1 (d c Gamma) per channel'][0] == '(-12-0j)'
            ok = ok and all(x in ('0j', '(-0-0j)', '(-0+0j)', '-0j') for x in v['sigma_1 (d c Gamma) per channel'][1:] + v['sigma_2 (c d Gamma, e.o.m.)'])
            gates.append(gate('G-K3 c-sector arity-zero two-body on K (%s pair) = -12 sum_mu (d_mu c, Gamma(xi\',lam)_mu), e.o.m. structure 0' % nm,
                              [v['sigma_1 (d c Gamma) per channel'][0], v['residual'], v['scale']], '-12, residual < 1e-8 x scale',
                              ok and v['residual'] < 1e-8 * v['scale']))
    if rg is not None:
        gates.append(gate('G-K3 generic pair (Gamma(xi_0,xi\')|_perp != 0): single-component class equation inconsistent (recorded)',
                          rg['K']['consistent per channel'], 'rational channel False', not rg['K']['consistent per channel']['1']))
    if r is not None:
        for tn in ('K', '20prime'):
            x = r[tn]
            okc = all(x['consistent per channel'].values()) and x['second prime agrees']
            gates.append(gate('G-K3 %s: two-letter class equation consistent in every channel and in the theta columns (2 primes)' % tn,
                              x['consistent per channel'], 'all True', okc))
            beta = [c for c in x['conditions'] if c['unknowns'] == {'beta_r': '1'}]
            if beta:
                b = beta[0]['rhs']
                tgt = {'K': '-12', '20prime': '0'}[tn]
                ok = b.get('1') == tgt and all(b.get(k) in ('0', None) for k in ('log2', 'log3', 'log5', 'log7', 'thV', 'thP'))
                gates.append(gate('G-K3 %s: class coefficient beta of B_V (rational, theta independent)' % tn, b, tgt, ok,
                                  'W1: Q_1 O\'(xi_0\')|_lamlam = (gamma_K/2) B_V = -12u B_V (K), 0 (20\')'))
    return res, gates


def task_TW14():
    """(b) (eta, P_b): arity-two equation, generic exactness test, NEG control"""
    res, gates = {}, []
    r = _load('A1_PE.json')
    if r is not None:
        res['PE'] = r
        okc = all(r['consistent (independent channels)'].values()) and r['second prime agrees']
        gates.append(gate('G-PE (eta,P_b): equation consistent in every channel (2 primes)', r['consistent (independent channels)'], 'all True', okc))
        gates.append(gate('G-PE psi block saturated', [r['rank aux'], r['aux unknowns (real)']], 'equal', r['rank aux'] == r['aux unknowns (real)']))
    pe = _load('PE.json')
    if pe is not None:
        from fractions import Fraction
        mx = max((abs(Fraction(a)) + abs(Fraction(b)) for recs in pe.values() for rr in recs for v in rr['val'].values() for a, b in v),
                 default=Fraction(0))
        gates.append(gate('G-PE Ob2(eta,P_b)|_2 = 0 identically (all configs, components, channels, poles)', str(mx), '0', mx == 0))
    if r is not None:
        base = [c for c in r['conditions'] if not any('.im' in k for k in c['lhs'])]
        same = []
        for tag in ('sign', 'T12', 'noOb'):
            n = _load('A1_PE_NEG%s.json' % tag)
            if n is not None:
                res['PE variant ' + tag] = {k: n[k] for k in ('consistent (independent channels)', 'inconsistent rows')}
                same.append([c for c in n['conditions'] if not any('.im' in k for k in c['lhs'])] == base)
        if same:
            gates.append(gate('G-PE theta-free part of R2 exact by itself (variants s0/u0 flipped, T12 flipped, Ob2 dropped: same conditions)',
                              same, 'all True', all(same), 'the content of the pair is the theta conditions'))
    return res, gates


def task_TW15():
    """provenance: [K,P] on the F0 descendants, target and pass computed by w2_KPops.py"""
    r = _load('O_KPops.json')
    gates = []
    if r is not None:
        for tn in ('K', '20prime'):
            gates.append(gate('G-KPops %s: K_1(d_bprime O_T)(0) = -(b,bprime) D_1(O_T) (computed target)' % tn,
                              r[tn]['K_1(d_{bprime} O_T)(0) = two-body + one-body'], r[tn]['target -(b,bprime) D_1(O_T)'], r[tn]['pass']))
    return {'O_KPops': r}, gates
