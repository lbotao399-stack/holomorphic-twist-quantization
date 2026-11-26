"""Lane W2 session 2 tasks for run_all.py (collectors with gates; producers: w2_KP2.py, w2_GK.py, w2_GK2.py, w2_KPclass.py,
w2_run_eng5e.py + w2_KP2.py 0 KP_e0, t_w2prof.py, w2_profile_run.py, w2_konishi3.py, w2_su11QS.py, t_w2eng6_smoke.py).
Units u, L = log(3/2)."""
import os, json
import sympy as sp
import hk2 as H
OUTW = os.path.join(H.OUTD, 'w2')


def _load(name):
    p = os.path.join(OUTW, name)
    return json.load(open(p)) if os.path.exists(p) else None


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def task_TW5():
    """(a) (K_b, P_b') at T = infinity: corrected equation, controls, W1 comparison point b = b' = e_0"""
    res, gates = {}, []
    for tag in ('KP2', 'KP_e02'):
        r = _load('A1_%s.json' % tag)
        if r is None:
            continue
        res[tag] = {k: r[k] for k in ('max |Ob2(K,P)| over all engine configurations and channels', '[K_b, P_bprime] fit')}
        for w in ('ok', 'neg1', 'neg2'):
            res[tag][w] = {k: r[w][k] for k in ('configs', 'rank aux', 'consistent per channel (independent)',
                                                'inconsistent rows per channel', 'second prime agrees')}
            if w == 'ok':
                res[tag][w]['conditions'] = [c for c in (r[w]['conditions'] or []) if '.im' not in c]
        okc = all(r['ok']['consistent per channel (independent)'].values()) and r['ok']['second prime agrees']
        neg = (not r['neg1']['consistent per channel (independent)']['1']) and (not r['neg2']['consistent per channel (independent)']['1'])
        gates.append(gate('G-KP %s: Ob2(K,P) = 0 identically' % tag, r['max |Ob2(K,P)| over all engine configurations and channels'], 0,
                          r['max |Ob2(K,P)| over all engine configurations and channels'] == 0))
        gates.append(gate('G-KP %s: corrected equation consistent in every channel (independent rhs, 2 primes)' % tag,
                          r['ok']['consistent per channel (independent)'], 'all True', okc))
        gates.append(gate('G-KP %s NEG: session-1 signs / N part dropped -> rational inconsistent' % tag,
                          [r['neg1']['inconsistent rows per channel'], r['neg2']['inconsistent rows per channel']], 'rational > 0', neg))
    c = _load('A_KPclass.json')
    if c:
        res['class independence (psi degree <= 2)'] = c
        gates.append(gate('G-KP conditions not relaxed by position-degree-2 psi', c, 'independent', c['classes independent modulo exact (psi degree <= 2)']))
    return res, gates


def task_TW6():
    """(a) closed and exact directions of F_1^(1)(K_b)"""
    res, gates = {}, []
    a = _load('A_GK.json'); b = _load('A_GK2.json')
    if a and b:
        res['closed'] = {k: a[k] for k in ('candidates', 'independent', 'rank Q', 'closed (real)', 'sector parts in span of candidates', 'max |Q S(K)_d|')}
        res['exact'] = b
        ok = b['H^{-1} (complex) = closed - exact'] == 3 and b['sector parts inside closed span'] and b['sector parts independent of exact']
        gates.append(gate('G-GK: H^{-1} of F_1^(1)(K_b) directions = the three sector parts (no G^K_j)', b['H^{-1} (complex) = closed - exact'], 3, ok))
    return res, gates


def task_TW7():
    """(e) profiles varpi_k = exp(-u^k): gate k = 1 = heat kernel, invariants, L-containing coordinates"""
    res, gates = {}, []
    t = _load('t_w2prof.json')
    if t:
        res['k = 1 gate (rational cases)'] = t
        gates.append(gate('G-prof: profile evaluator at k = 1 = heat-kernel simplex weights (pairs along Delta, xi, eta, K)', [x['equal'] for x in t], 'all True', all(x['equal'] for x in t)))
    e = _load('E_profiles.json')
    if e:
        res['profiles'] = e
        if 'heat kernel' in e and 'k=1' in e:
            same = all(e['heat kernel'][k] == e['k=1'][k] for k in e['k=1'] if k != 'seconds')
            gates.append(gate('G-prof: every profile-run quantity at k = 1 equal to the heat-kernel run (logs included)', same, True, same))
        inv = all(e[k]['D_1 traceless'] == '0' and e[k]['D_1 trace'] == '-48' for k in e if k.startswith('k='))
        gates.append(gate('G-prof invariants: D_1(20prime) = 0, D_1(K) = -48 for k = 1, 2, 3', {k: [e[k]['D_1 traceless'], e[k]['D_1 trace']] for k in e}, '0, -48', inv))
        j = all(sp.simplify(sp.sympify(e[k]['joining difference [X/Y]_K - [X/Y]_20prime']) + 12) == 0 for k in e)
        gates.append(gate('G-prof invariant: joining difference K - 20prime = -12 for every profile',
                          {k: e[k]['joining difference [X/Y]_K - [X/Y]_20prime'] for k in e}, '-12', j))
    return res, gates


def task_TW8():
    """(d) Konishi at weight 3: Q_1(xi_0) Lambda_0(xi') O_T on the (lam, lam) words"""
    res, gates = {}, []
    k = _load('O_konishi3.json')
    if k:
        res['Konishi weight 3'] = k
    return res, gates


def task_TW9():
    """(c) su(1|1): Q_1, S_1 two-site densities and {Q,S} = D + M + R on cyclic states"""
    res, gates = {}, []
    s = _load('O_su11QS.json')
    if s:
        res['su(1|1)'] = {k: v for k, v in s.items() if not k.startswith('{Q_1')}
        res['su(1|1) relation'] = s.get('{Q_1,S_0} + {Q_0,S_1} - 1/2 (xi,eta) D_1 on cyclic states L <= 5')
        chk = s['{Q_1,S_0} + {Q_0,S_1} - 1/2 (xi,eta) D_1 on cyclic states L <= 5']
        m1 = all(v == 'relation holds' for k, v in chk.items() if int(k.split()[1][1:]) <= 1)
        gates.append(gate('G-su11: {Q_1,S_0} + {Q_0,S_1} = 1/2 (xi,eta) D_1 on every cyclic state with M <= 1 (L <= 5)', m1, True, m1,
                          'M >= 2: (Zpsi->psipsi), (psiZ->psipsi) not resolvable by the two-leg evaluation (identical Grassmann outputs); '
                          'relation on all states iff h_Q(Zpsi->psipsi) - h_Q(psiZ->psipsi) = 8 (diagnostic, notes 11)'))
        gates.append(gate('G-su11: Q_1, S_1 two-site densities constant on shell', s['densities constant on shell (two kinematic points)'], True,
                          s['densities constant on shell (two kinematic points)']))
    return res, gates
