"""Lane W2 session 5 tasks for run_all.py (collectors with gates computed from the producers' JSON files):
 TW23 su(1|1) {Q,S} at order hbar from L o L = 0 with the arity-two and arity-zero pieces (S5_su11_rel.json, producer w2s5_su11.py)"""
import os, json
import sympy as sp
import hk2 as H
OUTW = os.path.join(H.OUTD, 'w2')


def _load(name):
    p = os.path.join(OUTW, name)
    return json.load(open(p)) if os.path.exists(p) else None


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def _c(s):
    return complex(str(s).replace('j', 'j').replace(' ', ''))


def task_TW23():
    r = _load('S5_su11_rel.json')
    gates = []
    if r is None:
        return {}, gates
    lt = r['P1 letter tree data']
    sig = _c(r['P1 sigma = (tr M/6) / (c_D D_0)'])
    cD = _c(r['P1 bracket fit']['c_D']); pr = _c(r['(xi,eta)'])
    gates.append(gate('G-su11rel densities recomputed = session-2 file, constant on shell',
                      [r['densities recomputed = O_su11QS.json'], r['densities constant on shell (second kinematic point)']], [True, True],
                      r['densities recomputed = O_su11QS.json'] and r['densities constant on shell (second kinematic point)']))
    gates.append(gate('G-su11rel tree bracket [xi,eta] = c_D Delta + M + R: c_D = (xi,eta)/2 (exact fit)',
                      {'c_D': str(cD), '(xi,eta)': str(pr), 'residual': r['P1 bracket fit']['fit residual']}, '(xi,eta)/2',
                      abs(cD - pr / 2) < 1e-9 and r['P1 bracket fit']['fit residual'] < 1e-9))
    iso = lt['M sym part isotropic'] in (True, 'True')
    gates.append(gate('G-su11rel tree sigma: sym(S_0 Q_0 on A_perp) = sigma c_D D_0 1, sigma = -1',
                      {'sigma': str(sig), 'isotropic': iso, 'mu': lt['mu = tr M / 6']}, -1, iso and abs(sig + 1) < 1e-9,
                      'sigma = -1: {L(xi),L(eta)} = -L([xi,eta]) on letters (as the Konishi calibration of task TK1)'))
    d2 = r['P2 S^(2)_Psi(xi, rho(x) eta): position degrees of the terms']
    gates.append(gate('G-su11rel L_0^(2)(xi,eta) on underived letters at x_O = 0 vanishes (every term of S^(2)_Psi of position degree 1)',
                      d2, {'degrees': [1]}, d2['degrees'] == [1]))
    gates.append(gate('G-su11rel L_1^(0) on all su(1|1) pairs into ghost-number-one outputs (c,Y) = 0', r['P3 max'], 0, r['P3 max'] == 0))
    nf = len(r['P5 chain: target sigma c_D D_1, failures'])
    gates.append(gate('G-su11rel {Q_1,S_0}+{Q_0,S_1} = sigma c_D D_1 on every graded cyclic state L <= 6',
                      {'states': r['P5 chain: states tested'], 'failures': nf}, 0, nf == 0))
    nn = r['P5 chain: NEG target -sigma c_D D_1, number of failing states']
    gates.append(gate('G-su11rel NEG (target -sigma c_D D_1, the session-2 sign): some state fails', nn, '> 0', nn > 0))
    R = r['P5 density: R - sigma c_D D_1 bond']
    z = all(sp.sympify(x) == 0 for row in R for x in row)
    gates.append(gate('G-su11rel two-site density identity {h_Q,S_0}+{Q_0,h_S} - (c_xi + c_eta) q s = sigma c_D D_1 (exact, all L)', R, 0, z))
    return {'su11 relation': r}, gates


def _jet_check(d, drop=()):
    """first-jet entries / zero-jet entries against BK (3.9): weight 2/3 when the extra output derivative sits on the output attached to the
    input carrying the derivative, 1/3 otherwise (chain order UX: U attached to X; VX: V attached to X); drop: arities removed (NEG)"""
    rows, ok = {}, True
    def val(e, o):
        if not drop:
            return sp.sympify(e[o])
        idx = 0 if o == 'UX' else 1
        return sum(sp.sympify(p[idx]) for a, p in e['by arity (UX, VX)'].items() if a not in drop)
    for k, e in d.items():
        parts = k.split('_')
        if len(parts) < 5 or parts[1] not in ('dX', 'dY') and parts[2] not in ('dX', 'dY'):
            continue
        ch = parts[0]
        on, kt, tag, out = parts[1], parts[2], parts[3], parts[4]
        z = d['%s_%s' % (ch, tag)]
        for o in ('UX', 'VX'):
            att = (on == 'dX' and out == 'outU') or (on == 'dY' and out == 'outV') if o == 'UX' else \
                  (on == 'dX' and out == 'outV') or (on == 'dY' and out == 'outU')
            w = sp.Rational(2, 3) if att else sp.Rational(1, 3)
            pred = w * val(z, o)
            got = val(e, o)
            good = sp.simplify(got - pred) == 0
            ok &= bool(good)
            rows['%s %s' % (k, o)] = {'value': str(got), 'BK (3.9) prediction': str(pred), 'ok': bool(good)}
    return rows, ok


def task_TW24():
    d = _load('S5_twist_entries.json')
    gates = []
    if d is None:
        return {}, gates
    zero = {k: (d[k]['UX'], d[k]['VX']) for k in ('bc_d1d2', 'bc_d2d1', 'betagamma00_d1d2', 'betagamma00_d2d1') if k in d}
    tgt = {'bc_d1d2': ('-1', '1'), 'bc_d2d1': ('1', '-1'), 'betagamma00_d1d2': ('I/16', '-I/16'), 'betagamma00_d2d1': ('-I/16', 'I/16')}
    okz = all(sp.simplify(sp.sympify(zero[k][i]) - sp.sympify(tgt[k][i])) == 0 for k in tgt for i in (0, 1))
    gates.append(gate('G-tw5 zero jet in frame Psi, derivative-letter targets: o_bc = -1, o_betagamma = i/16 (= task TT1 / former run)', zero,
                      tgt, okz, 'arities 0, 1, 2 summed; bc: k0 = k1 = 1/2 of the entry, k2 = 0; betagamma: k0 only'))
    rows, ok = _jet_check(d)
    njet = len(rows)
    gates.append(gate('G-tw5 first displacement jet = BK (3.9) D_{w,z}: input derivative -> 2/3 on the attached output, 1/3 on the other '
                      '(bc, betagamma: k = 1, 2; b gamma (both output orders): k = 1; both chain orders, both derivative orders)', {'entries': njet, 'all ok': ok},
                      True, ok and njet >= 64))
    rows2, ok2 = _jet_check({k: v for k, v in d.items() if k.split('_')[0] in ('bc', 'betagamma00')}, drop=('k2',))
    gates.append(gate('G-tw5 NEG first jet without the arity-two kernels: BK split fails', {'all ok without k2': ok2}, False, not ok2,
                      'the arity-two defect cycles (two S^(1)(xi) vertices) are needed at the first jet'))
    zbg = {k: (d[k]['UX'], d[k]['VX']) for k in ('bgcg_d1d2', 'bgcg_d2d1', 'bggc_d1d2', 'bggc_d2d1') if k in d}
    return {'zero jet': zero, 'zero jet b gamma (derivative-letter targets)': zbg, 'first jet rows': rows,
            'first jet without k2': {k: v for k, v in rows2.items() if not v['ok']}}, gates


def task_TW25():
    """(b) Q_1, S_1 on the scalar twist-two family (weight-vector su(1|1) supercharges), S_0 Q_1 + S_1 Q_0 = sigma c_D D_1 on V_N"""
    t, r = _load('S5_tw2_tree.json'), _load('S5_tw2_rel.json')
    gates = []
    if t is not None:
        cl = t['classical relation on V_N']['m_n convention 0']
        gates.append(gate('G-tw2 weight-vector supercharges: Q_0 Zbar = 0, rho(zZ) rho(n) eta_w = 0 (S_0 d^k Z = 0), T4 x-part exactly along d_n Z (s\' derived)',
                          [t['Q_0 Zbar max (weight vector: 0 expected)'], t['rho(zZ) rho(n) eta_w max'], t["s'"], t["s' fit residual (c_MN along n_M zZ_N)"]],
                          [0, 0, "s' recorded", 0], t['Q_0 Zbar max (weight vector: 0 expected)'] == 0 and t['rho(zZ) rho(n) eta_w max'] == 0
                          and t["s' fit residual (c_MN along n_M zZ_N)"] == 0))
        gates.append(gate('G-tw2 tree: [xi,eta] fit c_D = (xi,eta)/2, sigma = -1, S_0 Q_0 = q(2s + N s\') = sigma (c_D D_0 + M_0 + R_0) on V_N (N <= 3)',
                          {'c_D': t['bracket c_D'], '(xi,eta)': t['(xi,eta)'], 'sigma': t['sigma'], 'V_N': cl['equal']}, True,
                          abs(complex(t['bracket c_D']) - complex(t['(xi,eta)']) / 2) < 1e-9 and abs(complex(t['sigma']) + 1) < 1e-9 and cl['equal']))
    if r is not None:
        for N, v in sorted(r.items()):
            gates.append(gate('G-tw2 {Q,S} = sigma c_D D_1 at order hbar on twist two V_%s (two-letter kernels + derived one-body terms)' % N,
                              v['residual vs sigma c_D D_1'], 0, v['holds']))
            if any(sp.sympify(x) != 0 for row in eval(v['D_1']) for x in row):          # NEG only where D_1 != 0 (discriminating)
                gates.append(gate('G-tw2 NEG V_%s: target -sigma c_D D_1 fails' % N, v['NEG residual vs -sigma c_D D_1'], 'nonzero', not v['NEG holds']))
    d1, qb = _load('S5_tw2_d1w.json'), _load('S5_tw2_qbar.json')
    if d1 is not None:
        for N, v in sorted(d1.items()):
            if '[D,Q] holds' in v:
                gates.append(gate('G-tw2 D_1 on the mixed family W_%s: [D_1,Q_0] = 0 and [D_1,S_0] = 0 (spectrum %s)' % (N, v['eigenvalues']),
                                  [v['D1W Q0 - Q0 D1V'], v['D1V S0 - S0 D1W']], 0, v['[D,Q] holds'] and v['[D,S] holds']))
    if qb is not None and 'relation' in qb:
        for N, v in sorted(qb['relation'].items()):
            gates.append(gate('G-tw2 {Q,Qbar} = P at order hbar on V_%s: Qbar_0 Q_1 + Qbar_1 Q_0 = 0 (P_1 = 0), th^xi + th^xibar = 77/12 + 2L' % N,
                              v['Qbar_0 Q_1 + Qbar_1 Q_0'], 0, v['holds (= P_1 = 0)']))
            gates.append(gate('G-tw2 NEG V_%s: one-body terms dropped, {Q,Qbar}_1 != 0' % N, v['NEG: one-body terms dropped'], 'nonzero',
                              not v['NEG holds']))
    return {'tree': t, 'rel': r, 'd1w': d1, 'qbar': qb}, gates


def task_TW26():
    """(d) (eta_+, eta_+') arity two (S4_EE_PP_solve.json, producer w2s4_EE.py solve EE_PP, engine w2s4_run.py EE_PP (7,2,1))"""
    import w2_tasks4 as T4
    sol = _load('S4_EE_PP_solve.json')
    gates = []
    if sol is not None:
        gates.append(gate('G-EEPP psi block saturated (generic even psi, position degree 2)', sol['ok']['rank psi block'], 1600,
                          sol['ok']['rank psi block'] == 1600))
        gates += T4._pair_gates('EEPP', sol, '(eta+,eta+\')')
    return {'solve': sol}, gates
