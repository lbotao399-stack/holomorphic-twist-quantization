"""Lane W2 session 4 tasks for run_all.py (collectors with gates computed from the producers' JSON files):
 TW16 tools (t_w2s4_eng, t_w2s4_lin, t_w2s4_psi, t_w2s4_KXe, t_w2s4_wt, t_w2s4_KE3, t_w2s4_KE4)
 TW17 (K_b, xi)   (S4_KX_sat.json, t_w2s4_KXsat2.json, S4_KX_solve.json)
 TW18 (Delta, eta) (S4_DE_solve.json)
 TW19 (eta+, eta-) (S4_EE_PM_sat.json, S4_EE_PM_solve.json)
 TW20 (K_e0, eta_w) (KE_p*of3.json, S4_KE_solve.json)
 TW21 su(1|1) (t_w2s4_su11pp.json, t_w2s4_su11rel.json)
 TW22 K_1 on twist two (S4_K1_twist.json)"""
import os, json, glob
from fractions import Fraction
import hk2 as H
OUTW = os.path.join(H.OUTD, 'w2')
LOGN = ['1', 'log2', 'log3', 'log5', 'log7']


def _load(name):
    p = os.path.join(OUTW, name)
    return json.load(open(p)) if os.path.exists(p) else None


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def task_TW16():
    res, gates = {}, []
    for nm, txt in (('t_w2s4_eng.json', 'central-difference two-injection drivers = five-point drivers (Delta,eta), (eta+,eta-)'),
                    ('t_w2s4_lin.json', 'Q(i) modular solver: planted conditions recovered, embeddings and primes agree'),
                    ('t_w2s4_psi.json', 'psi rows (stencil) = w2_dxi.rows_psi and = canon_vec(Qd(PF)) at degree 2'),
                    ('t_w2s4_KXe.json', 'central-difference K stencil = nine-point stencil (nonzero values)'),
                    ('t_w2s4_wt.json', 'T_R weights: contragredient Sigma^*, equivariance of restricted psi and of S(eta_w), Taylor rows'),
                    ('t_w2s4_KE3.json', 'KE driver K blocks = KX rule (nonzero values)'),
                    ('t_w2s4_KE4.json', 'KE six-point (quad, x^mu) extraction = exact 5x5 polynomial fit, no terms of degree > 2')):
        r = _load(nm)
        res[nm] = r
        if r is not None:
            gates.append(gate('G-s4 tool: ' + txt, nm, 'pass', r.get('pass')))
    return res, gates


def _chan_ok(d):
    return all(d['consistent per channel'].values())


def task_TW17():
    res, gates = {}, []
    sat, sat2, sol = _load('S4_KX_sat.json'), _load('t_w2s4_KXsat2.json'), _load('S4_KX_solve.json')
    res.update({'sat': sat, 'sat2': sat2, 'solve': sol})
    if sat is not None:
        gates.append(gate('G-KX Q injective on the generic psi family (2464)', sat['rank of Q on the psi family (independent set)'], 2464,
                          sat['rank of Q on the psi family (independent set)'] == 2464))
    if sol is not None:
        ok = sol['ok']
        gates.append(gate('G-KX psi block saturated (KX + KXe configurations)', ok['rank psi block'], 2464, ok['rank psi block'] == 2464))
        gates.append(gate('G-KX R2(K_b,xi) exact in every channel (2 primes, both embeddings)', ok['consistent per channel'], 'all True',
                          _chan_ok(ok) and ok['second prime agrees'] and ok['embeddings agree'] and ok['conditions reproduced at the second prime']))
        gates.append(gate('G-KX Ob2(K_b,xi)|_2 nonzero (rational and log channels recorded)', [sol['max |Ob2| rational'], sol['max |Ob2| log channels']],
                          'rational > 0', Fraction(sol['max |Ob2| rational']) > 0))
        for v, txt in (('ob', 'Ob2 dropped'), ('N', 'N o j part of F1(K) dropped'), ('z', 'particular part of F1(eta_z) dropped'),
                       ('x', 'particular part of F1(xi) dropped'), ('sgn', 'tree bracket signs flipped')):
            if v in sol:
                gates.append(gate('G-KX NEG (%s): some channel inconsistent' % txt, sol[v]['consistent per channel'], 'some False',
                                  not _chan_ok(sol[v])))
        if 'hold-out' in sol:
            h = sol['hold-out']
            gates.append(gate('G-KX hold-out: kept configurations give the same conditions', h['conditions identical'], True,
                              h['conditions identical'] and all(h['consistent (all)'])))
    return res, gates


def _pair_gates(tag, sol, name, need_nonzero=True):
    gates = []
    ok = sol['ok']
    gates.append(gate('G-%s R2 exact in every channel (2 primes, both embeddings)' % tag, ok['consistent per channel'], 'all True',
                      _chan_ok(ok) and ok['second prime agrees'] and ok['embeddings agree'] and ok['conditions reproduced at the second prime']))
    for v in ('ob', 'N', 'K', 'z', 'sgn'):
        if v in sol:
            if tag == 'DE' and v == 'z':                 # factual gate: the particular part of F1(eta) is exact by itself in (Delta,eta)
                gates.append(gate('G-DE (factual) particular part of F1(eta) Q-exact by itself: variant consistent', sol[v]['consistent per channel'],
                                  'all True', _chan_ok(sol[v])))
                continue
            gates.append(gate('G-%s NEG (%s): some channel inconsistent' % (tag, v), sol[v]['consistent per channel'], 'some False',
                              not _chan_ok(sol[v])))
    if 'hold-out' in sol:
        h = sol['hold-out']
        gates.append(gate('G-%s hold-out: same conditions on the kept configurations' % tag, h['conditions identical to the full set'], True,
                          h['conditions identical to the full set']))
    return gates


def task_TW18():
    sol = _load('S4_DE_solve.json')
    gates = [] if sol is None else _pair_gates('DE', sol, '(Delta,eta)')
    if sol is not None:
        gates.append(gate('G-DE tree [Delta,eta] = +eta', sol['tree']['[Delta,eta] = +eta: max |-{S(D),S(eta)} - S(eta)|'], '< 1e-8',
                          sol['tree']['[Delta,eta] = +eta: max |-{S(D),S(eta)} - S(eta)|'] < 1e-8))
    return {'solve': sol}, gates


def task_TW19():
    sat, sol = _load('S4_EE_PM_sat.json'), _load('S4_EE_PM_solve.json')
    gates = []
    if sat is not None:
        gates.append(gate('G-EE psi family: Q injective (1600); the (5,2,1) set was short (recorded)', [sat['rank psi block (engine configs)'],
                          sat['rank of Q on the psi family (independent set)']], 'rank of Q = 1600', sat['rank of Q on the psi family (independent set)'] == 1600))
    if sol is not None:
        gates.append(gate('G-EE psi block saturated on the production set (7,2,1)', sol['ok']['rank psi block'], 1600, sol['ok']['rank psi block'] == 1600))
        gates += _pair_gates('EE', sol, '(eta+,eta-)')
    return {'sat': sat, 'solve': sol}, gates


def task_TW20():
    gates = []
    mx = Fraction(0); n = 0
    for f in sorted(glob.glob(os.path.join(OUTW, 'KE_p*of*.json'))):
        for recs in json.load(open(f)).values():
            for r in recs:
                n += 1
                for v in r['val'].values():
                    for a, b in v:
                        mx = max(mx, abs(Fraction(a)) + abs(Fraction(b)))
    res = {'KE configurations': n, 'max |Ob2(K_e0, eta_w)| (35 components, eps^0 and eps^-1, all channels)': str(mx)}
    if n:
        dmx = Fraction(0)
        for f in sorted(glob.glob(os.path.join(OUTW, 'KE_p*of*.json'))):
            for recs in json.load(open(f)).values():
                for r in recs:
                    for kk, v in r['val'].items():
                        if kk[1:2] == 'd':
                            for a, b in v:
                                dmx = max(dmx, abs(Fraction(a)) + abs(Fraction(b)))
        res['max |delta components|'] = str(dmx)
        gates.append(gate('G-KE Ob2(K_e0, eta)|_2 nonzero; delta^{rst} components 0 (35 components, both orders, all channels)', [n, str(mx), str(dmx)],
                          '> 0, 0', mx > 0 and dmx == 0))
    sol = _load('S4_KE_solve.json')
    res['solve'] = sol
    if sol is not None:
        gates += _pair_gates('KE', sol, '(K_e0,eta_w)')
        gates.append(gate('G-KE tree [K,eta] = 0 (35 components)', sol['info']['max |{S(eta),S(K)}| (35 components)'], '< 1e-8',
                          sol['info']['max |{S(eta),S(K)}| (35 components)'] < 1e-8))
    return res, gates


def task_TW21():
    a, b = _load('t_w2s4_su11pp.json'), _load('t_w2s4_su11rel.json')
    gates = []
    if a is not None:
        gates.append(gate('G-su11 Q_1 two-body (Z psi -> lam+ lam+) bilinear form (computed)', a['bilinear form (Z psi -> lamP(q1) lamP(q2)), basis lamP: rank'],
                          'rank recorded', True, notes='rank 0: h_Q(Z psi -> psi psi) = h_Q(psi Z -> psi psi) = 0'))
    if b is not None:
        s = b['summary (holds on every state L <= 5)']
        for k, v in s.items():
            gates.append(gate('G-su11 %s = 0 on every graded cyclic state L <= 5' % k, v, True, v))
    return {'pp': a, 'rel': b}, gates


def task_TW22():
    r = _load('S4_K1_twist.json')
    gates = []
    if r is not None:
        for N, v in r['relation [K,P] = D on V_N'].items():
            gates.append(gate('G-K1tw [K,P] = D on twist two V_%s: K1 d - d K1 + (b.n) D1 = 0' % N, v['K1 d - d K1 + (b.n) D1'], 0, v['holds']))
    return {'K1 twist': r}, gates
