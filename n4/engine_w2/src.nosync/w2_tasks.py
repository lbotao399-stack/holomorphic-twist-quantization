"""Lane W2 tasks for run_all.py: collect the lane-W2 computations (cached in out.nosync/w2/; the producing scripts are
w2_run_eng1-5.py (engine), w2_run_A1.py, w2_run_xe.py, w2_KP.py, w2_K.py, w2_ar1.py, w2_ops.py, t_w2*.py) into results and
gates.  Re-running a producer refreshes the cache; these tasks only read and check.  Units u, L = log(3/2)."""
import os, json
import hk2 as H
OUTW = os.path.join(H.OUTD, 'w2')


def _load(name):
    p = os.path.join(OUTW, name)
    return json.load(open(p)) if os.path.exists(p) else None


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def _conds(r):
    return [c for c in r.get('conditions (pretty)', [])] if 'conditions (pretty)' in r else \
        ['%s = %s' % (' + '.join('%s %s' % (v, k) for k, v in c['lhs'].items()), ' + '.join('%s %s' % (v, k) for k, v in c['rhs'].items()) or '0')
         for c in r.get('conditions', [])]


def task_TW1():
    """classical structure and the density calculus in frame Psi"""
    res, gates = {}, []
    d = _load('t_w2dens.json'); m = _load('t_w2mme2.json'); s = _load('t_w2sec.json')
    res['density calculus gates'] = d; res['MME (xi,eta) and negative controls'] = m; res['sector closedness'] = s
    if m:
        pp = m.get('xi+,eta+', {})
        ok = float(pp.get('fit residual', 1)) < 1e-9 and float(pp.get('NEG without cbar cbar vertex: fit residual', 0)) > 1
        gates.append(gate('G-MME(xi,eta): {S(xi),S(eta)} - Q S^(2)(xi,rho(x)eta) = S(1/2(xi,eta) Delta + M + R)', pp.get('fit residual'),
                          '0 (NEG without cbar cbar vertex nonzero)', ok))
        pm = m.get('xi+,eta-', {})
        gates.append(gate('G-MME(xi+,eta-): [xi+,eta-] = 0', pm.get('scale'), '0', float(pm.get('scale', 1)) < 1e-9))
        gates.append(gate('G-NEG S(K_b) without s_K Psi not closed', m.get('NEG S(K_b) without s_K Psi: max |canon Q S|'), '> 0',
                          float(m.get('NEG S(K_b) without s_K Psi: max |canon Q S|', 0)) > 1))
    if s:
        okc = all(s['%s %s' % (x, d_)] < 1e-9 for x in ('Delta', 'M', 'P') for d_ in ('perp', 'lam', 'VPsi')) and \
            s['K perp'] < 1e-9 and s['K lam'] < 1e-9 and s['K VPsi + s_K Psi'] < 1e-9 and s['K VPsi'] > 1 and s['Delta V'] > 1
        gates.append(gate('G-sectors: perp, lam, VPsi closed (K: VPsi with s_K Psi); V, cbar separately not', s, 'as stated', okc))
    return res, gates


def task_TW2():
    """A1 translation-invariant pairs + A2 F1(K_b) + arity-one gates"""
    res, gates = {}, []
    for t in ('pm_A', 'pm_B', 'pp_A', 'mm_A', 'xPp_A', 'xPm_A'):
        r = _load('A1_%s.json' % t)
        if r is None:
            continue
        res[t] = {k: r[k] for k in ('configs', 'rank aux', 'aux unknowns (real)', 'consistent per log component')}
        res[t]['conditions'] = [c for c in _conds(r) if '.im' not in c]
        sat = r['rank aux'] == r['aux unknowns (real)']
        gates.append(gate('G-A1 %s solvable, psi block saturated' % t, res[t]['conditions'], 'consistent', all(r['consistent per log component'].values()) and sat))
    a = res.get('pm_A', {}).get('conditions'); b = res.get('pm_B', {}).get('conditions')
    if a and b:
        gates.append(gate('G-A1 (xi+,xi-) two parameter points agree', a, b, a == b))
    k = _load('A2_F1K.json')
    if k:
        res['A2 F1(K_b)'] = k
        z = all(v == 0.0 for v in k['residual of -4(b,x) N o j alone (max per sector, rational part)'].values())
        gates.append(gate('G-A2 F1(K_b)|_2 = -4u (b,x) N o j solves the arity-one equation exactly', k['residual of -4(b,x) N o j alone (max per sector, rational part)'],
                          'all 0', z and all(k['consistent per log component'].values())))
    g = _load('A_ar1_gates.json')
    if g:
        res['arity one along xi, eta'] = g
        ok = all(g[t]['max |Ob1 - (Q F1 + {F1^(0),S})|'] < 1e-9 for t in ('ob1xiP', 'ob1xiM', 'ob1etaP', 'ob1etaM'))
        gates.append(gate('G-ar1 pulled-back F1(xi), F1(eta) solve the frame-Psi equation', {t: g[t]['max |Ob1 - (Q F1 + {F1^(0),S})|'] for t in ('ob1xiP', 'ob1xiM', 'ob1etaP', 'ob1etaM')}, '0', ok))
        okp = all(v['max |new - old|'] == 0.0 for t in ('pullback ob1xiP', 'pullback ob1etaP') for v in g[t].values())
        gates.append(gate('G-ar1 pullback: frame-Psi defect cycles = former ones (shared sectors), cbar^* sectors 0', 'max |new - old| = 0', '0', okp))
    return res, gates


def task_TW3():
    """A1 position-dependent pairs: (xi,eta) both chiralities, (K_b,P_b')"""
    res, gates = {}, []
    for t in ('xe_PM', 'xe_PP', 'xe_PP2', 'DX'):          # 'KP' (session 1) superseded by TW5 (tree-sign error, see notes 11)
        r = _load('A1_%s.json' % t)
        if r is None:
            continue
        res[t] = {k: r.get(k) for k in ('configs', 'rank aux', 'aux unknowns (real)', 'rank', 'consistent', 'c_D', '(xi,eta)', '[Delta,xi]/xi',
                                        'G-MME(xi,eta) fit residual', '[K_b, P_bprime] fit', 'max |gamma part of Ob2|')}
        res[t]['conditions'] = [c for c in _conds(r) if '.im' not in c]
        ok = all(r['consistent'].values()) and r['rank aux'] == r['aux unknowns (real)']
        if t == 'KP':
            gates.append(gate('G-A1 KP (T = infinity): solvable with F1(K_b) = -4(b,x) N o j + sector parts, psi degree <= 1',
                              {'consistent': r['consistent'], 'rank aux': r['rank aux'], 'gamma part': r.get('max |gamma part of Ob2|')},
                              'consistent', all(r['consistent'].values()),
                              'FINDING: rational channel inconsistent (log channels consistent); G^K_j directions, degree-2 psi, finite T not '
                              'included; inconsistency of the sampled subsystem implies inconsistency of the full system'))
            continue
        gates.append(gate('G-A1 %s solvable, psi block saturated' % t, res[t]['conditions'], 'consistent', ok))
    return res, gates


def task_TW4():
    """operator side: K_1 on F0, su(2) Q_1 two-site density"""
    r = _load('O_ops1.json')
    if r is None:
        return {}, []
    return r['results'], r['gates']
